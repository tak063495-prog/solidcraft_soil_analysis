// Windows x64, .NET Framework. The catalog is embedded by trial_pack.py.
using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.Diagnostics;
using System.Drawing;
using System.IO;
using System.Net;
using System.Reflection;
using System.Security.Cryptography;
using System.Text;
using System.Text.RegularExpressions;
using System.Windows.Forms;

internal sealed partial class TrialLauncher : Form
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

    sealed class ResultMismatch : Exception
    {
        public ResultMismatch() : base("計算は完了しましたが、同梱の基準結果と差があります。保存先の run.txt を確認してください。") {}
    }

    static void Solve(string executable, string folder, string stages, string result, string logFile)
    {
        var info = new ProcessStartInfo {
            FileName = executable, WorkingDirectory = folder, UseShellExecute = false,
            CreateNoWindow = true, RedirectStandardOutput = true, RedirectStandardError = true,
            Arguments = "solve-stages mesh.json ground.json \"" + stages + "\" \"" + result + "\""
        };
        using (var process = Process.Start(info))
        {
            var errors = process.StandardError.ReadToEndAsync();
            string log = process.StandardOutput.ReadToEnd();
            process.WaitForExit();
            File.WriteAllText(logFile, log + errors.Result, Encoding.UTF8);
            if (process.ExitCode != 0)
                throw new InvalidOperationException("計算を完了できませんでした。保存先の run.txt を確認してください。");
        }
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
        string logFile = Path.Combine(output, "run.txt");
        Solve(executable, folder, stages, result, logFile);
        string actual = Fingerprint(result);
        bool matched = actual == sample.Expected;
        File.AppendAllText(logFile, "\r\n" + sample.Id + (matched ? "  MATCH" : "  DIFFERENT") +
            (sample.Pressure == null ? "" : "\r\nPressure  " + sample.Pressure + " kPa") +
            "\r\nSHA-256 (elapsed_seconds normalized)\r\nExpected  " + sample.Expected +
            "\r\nActual    " + actual + "\r\n", Encoding.UTF8);
        if (!matched) throw new ResultMismatch();
        if (sample.Settlement != null)
            File.AppendAllText(logFile, sample.Settlement + "\r\n", Encoding.UTF8);
    }

    // Run the five original decks, independently of the single-run pressure picker.
    static void RunAll(string output, Action<string> progress)
    {
        if (File.Exists(output) || Directory.Exists(output))
            throw new ArgumentException("一括照合には新しい出力先を指定してください。");
        Directory.CreateDirectory(output);
        int matched = 0;
        var rows = new StringBuilder();
        foreach (Sample sample in Samples) {
            int number = Samples.IndexOf(sample) + 1;
            if (progress != null) progress(number + " / " + Samples.Count + "　" + sample.Title);
            string folder = Path.Combine(output, sample.Id);
            string outcome = "一致", detail = "";
            try {
                Run(sample, folder);
                matched++;
            }
            catch (Exception ex) {
                outcome = ex is ResultMismatch ? "差あり" : "未完了";
                detail = WebUtility.HtmlEncode(ex.Message);
            }
            rows.Append("<article><h2>").Append(number.ToString("00")).Append("　")
                .Append(WebUtility.HtmlEncode(sample.Title)).Append("</h2><strong")
                .Append(detail.Length == 0 ? "" : " class='warn'").Append(">")
                .Append(outcome).Append("</strong><div>");
            if (File.Exists(Path.Combine(folder, "run.txt")))
                rows.Append("<a href='").Append(sample.Id).Append("/run.txt'>照合記録</a>");
            if (File.Exists(Path.Combine(folder, "stage-results.json")))
                rows.Append("<a href='").Append(sample.Id).Append("/stage-results.json'>解析結果 JSON</a>");
            rows.Append("</div>");
            if (detail.Length > 0) rows.Append("<p>").Append(detail).Append("</p>");
            rows.AppendLine("</article>");
        }
        string total = matched + " / " + Samples.Count + " 例が一致";
        using (var file = new FileStream(Path.Combine(output, "summary.html"), FileMode.CreateNew, FileAccess.Write))
        using (var writer = new StreamWriter(file, Encoding.UTF8)) {
            writer.WriteLine(@"<!doctype html><html lang='ja'><meta charset='utf-8'>
<meta name='viewport' content='width=device-width,initial-scale=1'>
<title>標準 5 例の照合結果 | SolidCraft</title>
<style>
body{font:16px/1.65 'Yu Gothic UI',sans-serif;color:#14363c;background:#f3f7f6;margin:4vh auto;padding:0 16px;max-width:780px}
article{display:flex;align-items:center;flex-wrap:wrap;gap:8px 16px;background:white;border:1px solid #cbdcda;padding:15px 18px;border-radius:10px;margin:10px 0;break-inside:avoid}
h1,h2,p{margin:0}h1{font-size:26px}h2{font-size:17px}div{margin-left:auto;display:flex;gap:18px}
strong,a{color:#006863}.warn,article p{color:#92390e}article p{width:100%;overflow-wrap:anywhere}
footer{font-size:14px;color:#445e63;margin-top:1.2em}
</style><body><strong>SolidCraft　地盤解析　1.0.1</strong>");
            writer.WriteLine("<h1>標準 5 例の照合結果</h1><p>" + total + "　（01・02 は 1 kPa）</p>");
            writer.Write(rows.ToString());
            writer.WriteLine("<footer>計算時間を除いた結果全体を同梱の基準値と比較しました。差がある場合は照合記録を確認してください。<br>一致は再現性の確認です。設計や施工判断には使えません。</footer></body></html>");
        }
        if (matched != Samples.Count) throw new InvalidOperationException(total + "。保存先の summary.html を確認してください。");
    }

    readonly ComboBox selection = new ComboBox();
    readonly ComboBox pressure = new ComboBox();
    readonly Button report = new Button();
    readonly Label status = new Label();
    readonly Button run = new Button();
    readonly Button batch = new Button();
    readonly Button saved = new Button();
    readonly Button resultButton = new Button();
    readonly Button project = new Button();
    readonly Button copy = new Button();
    readonly Button custom = new Button();
    readonly NumericUpDown load = new NumericUpDown();
    readonly BackgroundWorker worker = new BackgroundWorker();
    readonly Timer timer = new Timer();
    readonly Stopwatch watch = new Stopwatch();
    string lastOutput;
    volatile string progressText;
    enum Mode { Standard, All, Project, Pressure }
    Mode mode;
    string lastReport;

    Sample Current { get { return (Sample)selection.SelectedItem; } }
    Sample SelectedRun { get { return Current.Variants.Count == 0 ? Current : Current.Variants[pressure.SelectedIndex]; } }

    void UpdatePressure()
    {
        pressure.Items.Clear();
        foreach (Sample s in Current.Variants) pressure.Items.Add(s.Pressure + " kPa");
        pressure.Enabled = pressure.Items.Count > 0;
        load.Enabled = custom.Enabled = pressure.Enabled;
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
        Text = "SolidCraft   /   地盤解析  ·  1.0.1   /   検証ベータ 2.13";
        StartPosition = FormStartPosition.CenterScreen;
        AutoScaleDimensions = new SizeF(96F, 96F);
        AutoScaleMode = AutoScaleMode.Dpi;
        Font = new Font("Yu Gothic UI", 10F);
        BackColor = Color.FromArgb(242, 247, 246);
        ForeColor = Color.FromArgb(23, 53, 63);
        ClientSize = new Size(576, 631);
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
        AddButton(run, "再計算して照合", 268, 186, 284, () => StartRun(Mode.Standard, null));
        AddButton(batch, "標準 5 例をまとめて照合　（01・02 は 1 kPa）", 24, 240, 528, () => StartRun(Mode.All, null));
        Controls.Add(new Label { Text = "条件を変えて解析", Font = new Font(Font.FontFamily, 12F, FontStyle.Bold),
                                 Bounds = new Rectangle(24, 300, 190, 32) });
        Controls.Add(new Label { Text = "指定圧は 01・02 のみ　0.25～5.00 kPa",
                                 Bounds = new Rectangle(276, 304, 300, 28) });
        Controls.Add(new Label { Text = "指定圧", Bounds = new Rectangle(24, 348, 65, 28) });
        load.SetBounds(98, 345, 105, 30);
        load.DecimalPlaces = 2;
        load.Minimum = 0.25m;
        load.Maximum = 5m;
        load.Increment = 0.01m;
        load.Value = 1.50m;
        Controls.Add(load);
        Controls.Add(new Label { Text = "kPa", Bounds = new Rectangle(213, 348, 50, 28) });
        AddButton(custom, "指定圧で解析", 268, 337, 284,
                  () => StartRun(Mode.Pressure, load.Value.ToString("0.00", Inv)));
        AddButton(copy, "選択例の入力をコピー", 24, 390, 232, CopyInputs);
        AddButton(project, "手元の stages.json から解析", 268, 390, 284, PickProject);
        project.BackColor = Color.FromArgb(0, 104, 99);
        project.ForeColor = Color.White;
        status.SetBounds(24, 445, 528, 52);
        status.Text = "入力のコピーを編集し、同じ場所にある stages.json を選んでください。\n独自条件の結果は同梱例との照合対象外です。";
        Controls.Add(status);
        AddButton(saved, "直近の保存先を開く", 24, 500, 232, () => Open(lastOutput));
        AddButton(resultButton, "結果を開く", 268, 500, 284, () => Open(lastReport));
        saved.Enabled = resultButton.Enabled = false;
        AddButton(new Button(), "斜面と C-02 の判定を見る", 24, 550, 528,
                  () => Open(CheckedPath("validation.html")));
        Controls.Add(new Label { Text = "動作確認用です。設計判断には使えません。",
                                 Bounds = new Rectangle(24, 600, 528, 28) });
        timer.Interval = 1000;
        timer.Tick += delegate { status.Text = "計算中   " + watch.Elapsed.ToString(@"hh\:mm\:ss") + "　" + progressText +
                                    "\n細かい刻みの例は数分かかることがあります。"; };
        worker.DoWork += (sender, args) => ((Action)args.Argument)();
        worker.RunWorkerCompleted += (sender, args) => {
            timer.Stop();
            watch.Stop();
            if (args.Error != null) status.Text = args.Error.Message;
            else if (mode == Mode.All) status.Text = "標準 5 例すべて一致しました。\n「結果を開く」で照合結果を一覧できます。";
            else if (mode != Mode.Standard) status.Text = "解析完了　／　独自条件（基準結果との照合なし）\n「結果を開く」で工程のグラフと CSV を確認できます。";
            else status.Text = "照合一致   /   " + SelectedRun.Title +
                "\n" + (SelectedRun.Settlement ?? "保存先に計算結果 stage-results.json と照合記録 run.txt があります。");
            status.ForeColor = args.Error == null ? Color.FromArgb(0, 104, 99) : Color.Maroon;
            selection.Enabled = run.Enabled = batch.Enabled = project.Enabled = copy.Enabled = true;
            pressure.Enabled = load.Enabled = custom.Enabled = Current.Variants.Count > 0;
            saved.Enabled = Directory.Exists(lastOutput);
            resultButton.Enabled = (mode == Mode.All || args.Error == null) && File.Exists(lastReport);
        };
        FormClosing += (sender, args) => {
            if (worker.IsBusy) {
                args.Cancel = true;
                MessageBox.Show(this, "計算が終わってから閉じてください。", Text);
            }
        };
        FormClosed += delegate { timer.Dispose(); worker.Dispose(); };
    }

    static string NewOutput(string name)
    {
        return Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "SolidCraft", "1.0.1", name + "-" + DateTime.Now.ToString("yyyyMMdd-HHmmss") + "-" +
            Guid.NewGuid().ToString("N").Substring(0, 8));
    }

    void CopyInputs()
    {
        string folder = NewOutput("Inputs-" + Current.Id);
        ExportInputs(SelectedRun, folder);
        status.Text = "上段の選択例の入力をコピーしました。編集後に stages.json を選ぶと解析できます。";
        status.ForeColor = ForeColor;
        Open(folder);
    }

    void PickProject()
    {
        using (var dialog = new OpenFileDialog {
            Title = "mesh.json、ground.json と同じフォルダーの stages.json を選択",
            Filter = "施工工程 (stages.json)|stages.json", RestoreDirectory = true }) {
            if (dialog.ShowDialog(this) != DialogResult.OK) return;
            if (!string.Equals(Path.GetFileName(dialog.FileName), "stages.json", StringComparison.OrdinalIgnoreCase))
                throw new ArgumentException("stages.json を選択してください。");
            StartRun(Mode.Project, Path.GetDirectoryName(dialog.FileName));
        }
    }

    void StartRun(Mode task, string input)
    {
        Sample requested = SelectedRun;
        mode = task;
        progressText = task == Mode.All ? "標準 5 例" : task == Mode.Project ? "手元の入力" :
            task == Mode.Pressure ? Current.Title + "　" + input + " kPa" : requested.Title;
        lastOutput = NewOutput(task == Mode.All ? "All" : task == Mode.Project ? "Project" : Current.Id);
        lastReport = task == Mode.Standard ? CheckedPath(requested.Report) :
            Path.Combine(lastOutput, task == Mode.All ? "summary.html" : "result.html");
        Action work = delegate {
            if (task == Mode.All) RunAll(lastOutput, message => progressText = message);
            else if (task == Mode.Project) SolveFolder(input, lastOutput);
            else if (task == Mode.Pressure) SolvePressure(requested.Id, input, lastOutput);
            else Run(requested, lastOutput);
        };
        selection.Enabled = pressure.Enabled = run.Enabled = batch.Enabled = saved.Enabled = false;
        project.Enabled = copy.Enabled = load.Enabled = custom.Enabled = resultButton.Enabled = false;
        status.ForeColor = ForeColor;
        status.Text = "同梱ファイルを確認中…";
        watch.Restart();
        timer.Start();
        worker.RunWorkerAsync(work);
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
            else if (args.Length == 2 && args[0] == "--run-all")
                RunAll(Path.GetFullPath(args[1]), null);
            else if (args.Length == 3 && args[0] == "--solve")
                SolveFolder(Path.GetFullPath(args[1]), Path.GetFullPath(args[2]));
            else if (args.Length == 3 && args[0] == "--export-input")
                ExportInputs(Samples.Find(s => s.Id == args[1]), Path.GetFullPath(args[2]));
            else if (args.Length == 4 && args[0] == "--solve-pressure")
                SolvePressure(args[1], args[2], Path.GetFullPath(args[3]));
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
