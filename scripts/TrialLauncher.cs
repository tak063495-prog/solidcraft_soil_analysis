// Windows x64, .NET Framework. The catalog is embedded by trial_pack.py.
using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.Diagnostics;
using System.Drawing;
using System.IO;
using System.Reflection;
using System.Security.Cryptography;
using System.Text;
using System.Text.RegularExpressions;
using System.Windows.Forms;

internal sealed class TrialLauncher : Form
{
    const string Solver = "bin/soil-fem-3d.exe";
    static readonly string Root = AppDomain.CurrentDomain.BaseDirectory;
    static readonly Dictionary<string, string> Files = new Dictionary<string, string>();
    static readonly List<Sample> Samples = new List<Sample>();

    sealed class Sample
    {
        public string Id, Title, Expected, Pressure, Settlement, Report;
        public byte[] Deck;
        public readonly List<Sample> Variants = new List<Sample>();
        public override string ToString() { return Title + "   /   " + Id; }
    }

    static void LoadCatalog()
    {
        using (var reader = new StreamReader(Assembly.GetExecutingAssembly().GetManifestResourceStream("trial.tsv")))
        {
            string line;
            while ((line = reader.ReadLine()) != null)
            {
                string[] parts = line.Split('\t');
                if (parts[0] == "sample")
                    Samples.Add(new Sample { Id = parts[1], Title = parts[2], Expected = parts[3], Report = parts[1] + "/report.html" });
                else if (parts[0] == "pressure") {
                    Sample original = Samples.Find(s => s.Id == parts[1]);
                    original.Variants.Add(new Sample {
                        Id = original.Id, Title = original.Title + "   " + parts[2] + " kPa",
                        Pressure = parts[2], Expected = parts[3], Deck = Convert.FromBase64String(parts[4]),
                        Report = parts[7],
                        Settlement = "平均沈下量　載荷時 " + parts[5] + " mm　除荷後 " + parts[6] + " mm"
                    });
                }
                else
                    Files.Add(parts[1], parts[2]);
            }
        }
    }

    static string Digest(Stream stream)
    {
        using (var sha = SHA256.Create())
            return BitConverter.ToString(sha.ComputeHash(stream)).Replace("-", "").ToLowerInvariant();
    }

    static string CheckedPath(string name)
    {
        string path = Path.Combine(Root, name);
        using (var stream = File.OpenRead(path))
            if (Digest(stream) != Files[name])
                throw new InvalidDataException("同梱ファイルが異なります。ZIP を新しい場所に展開してください。\n" + name);
        return path;
    }

    // Match only the numeric value on solver timing lines. Do not round the solution.
    static string Fingerprint(string result)
    {
        string text = File.ReadAllText(result, new UTF8Encoding(false, true));
        string normalized = Regex.Replace(text, "(?m)^( +\"elapsed_seconds\": )[0-9eE.+-]+(?=,?\\r?$)",
                                           m => m.Groups[1].Value + "0");
        using (var stream = new MemoryStream(Encoding.UTF8.GetBytes(normalized)))
            return Digest(stream);
    }

    static Sample ByPressure(string id, string pressure)
    {
        Sample original = Samples.Find(s => s.Id == id);
        if (original == null || !Regex.IsMatch(pressure, @"\A[0-5](?:\.[0-9]{1,2})?\z")) return null;
        string key = pressure.Contains(".") ? pressure.PadRight(4, '0') : pressure + ".00";
        return original.Variants.Find(s => s.Pressure == key);
    }

    static void Run(Sample sample, string output)
    {
        if (sample == null || Directory.Exists(output) || File.Exists(output))
            throw new ArgumentException("施工例と新しい出力先を指定してください。");
        string folder = Path.Combine(Root, sample.Id);
        foreach (string name in new[] { "mesh.json", "ground.json", "stages.json", "report.html" })
            CheckedPath(sample.Id + "/" + name);
        string executable = CheckedPath(Solver);
        if (sample.Deck != null) {
            CheckedPath("pressure.html");
            CheckedPath(sample.Report);
        }
        Directory.CreateDirectory(output);
        string result = Path.Combine(output, "stage-results.json");
        string stages = "stages.json";
        if (sample.Deck != null) {
            stages = Path.Combine(output, "stages.json");
            using (var stream = new FileStream(stages, FileMode.CreateNew, FileAccess.Write))
                stream.Write(sample.Deck, 0, sample.Deck.Length);
        }
        var info = new ProcessStartInfo {
            FileName = executable, WorkingDirectory = folder, UseShellExecute = false,
            CreateNoWindow = true, RedirectStandardOutput = true, RedirectStandardError = true,
            Arguments = "solve-stages mesh.json ground.json \"" + stages + "\" \"" + result + "\""
        };
        string logFile = Path.Combine(output, "run.txt");
        using (var process = Process.Start(info))
        {
            var errors = process.StandardError.ReadToEndAsync();
            string log = process.StandardOutput.ReadToEnd();
            process.WaitForExit();
            File.WriteAllText(logFile, log + errors.Result, Encoding.UTF8);
            if (process.ExitCode != 0)
                throw new InvalidOperationException("計算を完了できませんでした。保存先の run.txt を確認してください。");
        }
        string actual = Fingerprint(result);
        bool matched = actual == sample.Expected;
        File.AppendAllText(logFile, "\r\n" + sample.Id + (matched ? "  MATCH" : "  DIFFERENT") +
            (sample.Pressure == null ? "" : "\r\nPressure  " + sample.Pressure + " kPa") +
            "\r\nSHA-256 (elapsed_seconds normalized)\r\nExpected  " + sample.Expected +
            "\r\nActual    " + actual + "\r\n", Encoding.UTF8);
        if (!matched)
            throw new InvalidDataException("計算は完了しましたが、同梱の基準結果と差があります。保存先の run.txt を確認してください。");
        if (sample.Settlement != null)
            File.AppendAllText(logFile, sample.Settlement + "\r\n", Encoding.UTF8);
    }

    readonly ComboBox selection = new ComboBox();
    readonly ComboBox pressure = new ComboBox();
    readonly Button report = new Button();
    readonly Label status = new Label();
    readonly Button run = new Button();
    readonly Button saved = new Button();
    readonly BackgroundWorker worker = new BackgroundWorker();
    readonly Timer timer = new Timer();
    readonly Stopwatch watch = new Stopwatch();
    string lastOutput;

    Sample Current { get { return (Sample)selection.SelectedItem; } }
    Sample SelectedRun { get { return Current.Variants.Count == 0 ? Current : Current.Variants[pressure.SelectedIndex]; } }

    void UpdatePressure()
    {
        pressure.Items.Clear();
        foreach (Sample s in Current.Variants) pressure.Items.Add(s.Pressure + " kPa");
        pressure.Enabled = pressure.Items.Count > 0;
        if (!pressure.Enabled) pressure.Items.Add("同梱の条件");
        pressure.SelectedIndex = pressure.Enabled ? Current.Variants.FindIndex(s => s.Pressure == "1.00") : 0;
        report.Text = pressure.Enabled ? "選択した圧力のレポート" : "同梱レポートを開く";
    }

    static void Open(string path)
    {
        Process.Start(new ProcessStartInfo { FileName = path, UseShellExecute = true });
    }

    static string CheckedReports(string section)
    {
        foreach (string name in Files.Keys)
            if (name.StartsWith(section + "/", StringComparison.Ordinal)) CheckedPath(name);
        return CheckedPath(section + "/index.html");
    }

    Button AddButton(Button button, string caption, int x, int y, int width, Action click)
    {
        button.SetBounds(x, y, width, 42);
        button.Text = caption;
        button.FlatStyle = FlatStyle.Flat;
        button.FlatAppearance.BorderColor = Color.FromArgb(183, 203, 203);
        button.BackColor = Color.White;
        button.Click += delegate {
            try { click(); }
            catch (Exception ex) { MessageBox.Show(this, ex.Message, Text, MessageBoxButtons.OK, MessageBoxIcon.Warning); }
        };
        Controls.Add(button);
        return button;
    }

    TrialLauncher()
    {
        Text = "SolidCraft   /   地盤解析  ·  試用版 1.9.1";
        StartPosition = FormStartPosition.CenterScreen;
        AutoScaleDimensions = new SizeF(96F, 96F);
        AutoScaleMode = AutoScaleMode.Dpi;
        Font = new Font("Yu Gothic UI", 10F);
        BackColor = Color.FromArgb(242, 247, 246);
        ForeColor = Color.FromArgb(23, 53, 63);
        ClientSize = new Size(576, 402);
        FormBorderStyle = FormBorderStyle.FixedDialog;
        MaximizeBox = false;
        Controls.Add(new Label { Text = "施工例を選択", Font = new Font(Font.FontFamily, 14F, FontStyle.Bold),
                                 Bounds = new Rectangle(24, 25, 126, 38) });
        AddButton(new Button(), "接触の検証を見る", 152, 18, 128, () => Open(CheckedReports("contact")));
        AddButton(new Button(), "斜面の検証を見る", 288, 18, 128, () => Open(CheckedReports("slope")));
        AddButton(new Button(), "全例の一覧を開く", 424, 18, 128, () => Open(CheckedPath("index.html")));
        selection.DropDownStyle = ComboBoxStyle.DropDownList;
        selection.SetBounds(24, 78, 528, 35);
        foreach (Sample s in Samples) selection.Items.Add(s);
        selection.SelectedIndex = 0;
        Controls.Add(selection);
        Controls.Add(new Label { Text = "載荷圧", Bounds = new Rectangle(24, 135, 66, 30) });
        pressure.DropDownStyle = ComboBoxStyle.DropDownList;
        pressure.SetBounds(98, 131, 158, 35);
        Controls.Add(pressure);
        AddButton(new Button(), "01・02 の圧力と沈下を見る", 268, 126, 284,
                  () => Open(CheckedPath("pressure.html")));
        selection.SelectedIndexChanged += delegate { UpdatePressure(); };
        UpdatePressure();
        AddButton(report, report.Text, 24, 186, 232,
                  () => Open(CheckedPath(SelectedRun.Report)));
        AddButton(run, "再計算して照合", 268, 186, 284, StartRun);
        run.BackColor = Color.FromArgb(0, 104, 99);
        run.ForeColor = Color.White;
        status.SetBounds(24, 248, 528, 75);
        status.Text = "再計算すると、計算時間を除く結果全体を同梱版と照合します。\n結果は毎回、新しいフォルダーに保存されます。";
        Controls.Add(status);
        AddButton(saved, "直近の保存先を開く", 24, 334, 210, () => Open(lastOutput));
        saved.Enabled = false;
        Controls.Add(new Label { Text = "動作確認用です。設計判断には使えません。",
                                 Bounds = new Rectangle(246, 345, 320, 32) });
        timer.Interval = 1000;
        timer.Tick += delegate { status.Text = "計算・照合中   " + watch.Elapsed.ToString(@"hh\:mm\:ss") +
                                    "\n細かい刻みの例は数分かかることがあります。"; };
        worker.DoWork += (sender, args) => Run((Sample)args.Argument, lastOutput);
        worker.RunWorkerCompleted += (sender, args) => {
            timer.Stop();
            watch.Stop();
            status.Text = args.Error == null ? "照合一致   /   " + SelectedRun.Title +
                "\n" + (SelectedRun.Settlement ?? "保存先に計算結果 stage-results.json と照合記録 run.txt があります。")
                : args.Error.Message;
            status.ForeColor = args.Error == null ? Color.FromArgb(0, 104, 99) : Color.Maroon;
            selection.Enabled = run.Enabled = true;
            pressure.Enabled = Current.Variants.Count > 0;
            saved.Enabled = Directory.Exists(lastOutput);
        };
        FormClosing += (sender, args) => {
            if (worker.IsBusy) {
                args.Cancel = true;
                MessageBox.Show(this, "計算が終わってから閉じてください。", Text);
            }
        };
        FormClosed += delegate { timer.Dispose(); worker.Dispose(); };
    }

    void StartRun()
    {
        lastOutput = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "SolidCraft", "Trial", Current.Id + "-" + DateTime.Now.ToString("yyyyMMdd-HHmmss") + "-" +
            Guid.NewGuid().ToString("N").Substring(0, 8));
        Sample requested = SelectedRun;
        selection.Enabled = pressure.Enabled = run.Enabled = saved.Enabled = false;
        status.ForeColor = ForeColor;
        status.Text = "同梱ファイルを確認中…";
        watch.Restart();
        timer.Start();
        worker.RunWorkerAsync(requested);
    }

    [STAThread]
    static int Main(string[] args)
    {
        try
        {
            LoadCatalog();
            Application.EnableVisualStyles();
            if (args.Length == 0) Application.Run(new TrialLauncher());
            else if (args.Length == 1 && args[0] == "--check")
            {
                foreach (string name in Files.Keys) CheckedPath(name);
                using (var form = new TrialLauncher()) {
                    form.PerformLayout();
                    for (int i = 0; i < Samples.Count; i++) {
                        form.selection.SelectedIndex = i;
                        bool column = i < 2;
                        if (form.pressure.Enabled != column || form.SelectedRun.Expected != Samples[i].Expected ||
                            form.pressure.Items.Count != (column ? 20 : 1)) return 1;
                        if (form.SelectedRun.Report != Samples[i].Report) return 1;
                        if (column) for (int j = 0; j < 20; ++j) {
                            form.pressure.SelectedIndex = j;
                            var item = form.SelectedRun;
                            string expected = j == 3 ? "report.html" : "load-" + item.Pressure + ".html";
                            if (item.Report != Samples[i].Id + "/" + expected || !Files.ContainsKey(item.Report)) return 1;
                        }
                    }
                }
            }
            else if (args.Length == 3 && args[0] == "--verify")
                Run(Samples.Find(s => s.Id == args[1]), Path.GetFullPath(args[2]));
            else if (args.Length == 4 && args[0] == "--verify-pressure")
                Run(ByPressure(args[1], args[2]), Path.GetFullPath(args[3]));
            else return 2;
            return 0;
        }
        catch (Exception ex)
        {
            if (args.Length == 0) MessageBox.Show(ex.Message, "SolidCraft");
            else Console.Error.WriteLine(ex.Message);
            return 1;
        }
    }
}
