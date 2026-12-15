// Read only the fields needed for a compact, offline stage report.
using System;
using System.Globalization;
using System.IO;
using System.Net;
using System.Reflection;
using System.Runtime.Serialization;
using System.Runtime.Serialization.Json;
using System.Text;
using System.Text.RegularExpressions;

internal sealed partial class TrialLauncher
{
    static readonly string[] Inputs = { "mesh.json", "ground.json", "stages.json" };
    static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    static void FreshFolder(string output)
    {
        if (File.Exists(output) || Directory.Exists(output))
            throw new IOException("既存の出力先は使えません。新しい場所を指定してください。");
        Directory.CreateDirectory(output);
    }

    static void ExportInputs(Sample sample, string output)
    {
        if (sample == null) throw new ArgumentException("施工例を選択してください。");
        FreshFolder(output);
        foreach (string name in Inputs) {
            string source = CheckedPath(sample.Id + "/" + name);
            string dest = Path.Combine(output, name);
            if (name == "stages.json" && sample.Deck != null) {
                using (var file = new FileStream(dest, FileMode.CreateNew))
                    file.Write(sample.Deck, 0, sample.Deck.Length);
            } else File.Copy(source, dest);
        }
    }

    static void SolveFolder(string input, string output)
    {
        foreach (string name in Inputs)
            if (!File.Exists(Path.Combine(input, name)))
                throw new FileNotFoundException("入力フォルダーに " + name + " がありません。");
        FreshFolder(output);
        foreach (string name in Inputs)
            File.Copy(Path.Combine(input, name), Path.Combine(output, name));
        SolveProject(output);
    }

    static void SolvePressure(string id, string pressure, string output)
    {
        decimal value;
        Sample sample = Samples.Find(s => s.Id == id && s.Variants.Count != 0);
        if (sample == null || !Regex.IsMatch(pressure, @"\A[0-5](?:\.[0-9]{1,2})?\z") ||
            !decimal.TryParse(pressure, NumberStyles.AllowDecimalPoint, Inv, out value)
            || value < 0.25m || value > 5m)
            throw new ArgumentException("01・02 の載荷圧は 0.25〜5.00 kPa の範囲で小数 2 桁まで指定できます。");
        ExportInputs(sample, output);
        string path = Path.Combine(output, "stages.json");
        string source = File.ReadAllText(path);
        const string marker = "\"target_pressure_kpa\": 1.0";
        if (source.IndexOf(marker, StringComparison.Ordinal) < 0 ||
            source.IndexOf(marker, StringComparison.Ordinal) != source.LastIndexOf(marker, StringComparison.Ordinal))
            throw new InvalidDataException("載荷工程を特定できません。");
        File.WriteAllText(path, source.Replace(marker, "\"target_pressure_kpa\": " +
            value.ToString("0.0#", Inv)), new UTF8Encoding(false));
        SolveProject(output);
    }

    static void SolveProject(string output)
    {
        string result = Path.Combine(output, "stage-results.json");
        Solve(CheckedPath(Solver), output, "stages.json", result, Path.Combine(output, "run.txt"));
        var reader = new DataContractJsonSerializer(typeof(ProjectResult),
            new DataContractJsonSerializerSettings { MaxItemsInObjectGraph = int.MaxValue });
        ProjectResult data;
        using (var stream = File.OpenRead(result))
            data = (ProjectResult)reader.ReadObject(stream);
        if (!data.Complete || data.Schema != "soil-fem-stage-result/4" || data.Frames.Length == 0)
            throw new InvalidDataException("解析が完了していないか、結果の形式が異なります。");
        WriteReport(data.Frames, output);
    }

    [DataContract] sealed class ProjectResult
    {
        [DataMember(Name="schema", IsRequired=true)] public string Schema { get; set; }
        [DataMember(Name="complete", IsRequired=true)] public bool Complete { get; set; }
        [DataMember(Name="frames", IsRequired=true)] public Frame[] Frames { get; set; }
    }

    [DataContract] sealed class Frame
    {
        [DataMember(Name="name", IsRequired=true)] public string Name { get; set; }
        [DataMember(Name="state", IsRequired=true)] public FrameState State { get; set; }
        [DataMember(Name="relative_force_residual", IsRequired=true)] public double Residual { get; set; }
    }

    [DataContract] sealed class FrameState
    {
        [DataMember(Name="displacement_m", IsRequired=true)] public double[][] U { get; set; }
        [DataMember(Name="surface_pressure_kpa", IsRequired=true)] public double Pressure { get; set; }
    }

    static string Number(double value)
    {
        if (double.IsInfinity(value) || double.IsNaN(value))
            throw new InvalidDataException("結果に有限値以外が含まれます。");
        return value.ToString("R", Inv);
    }

    static void WriteReport(Frame[] frames, string output)
    {
        double[][] start = frames[0].State.U;
        var rows = new StringBuilder();
        var csv = new StringBuilder("index,stage,pressure_kpa,max_total_mm,node_index,max_change_from_first_mm,min_z_mm,relative_force_residual\r\n");
        for (int i = 0; i < frames.Length; i++) {
            Frame frame = frames[i];
            double[][] u = frame.State.U;
            if (start.Length == 0 || u.Length != start.Length)
                throw new InvalidDataException("工程間で節点数が異なる結果はこの表に表示できません。");
            double max = -1, change = 0, minZ = double.PositiveInfinity;
            int node = 0;
            for (int n = 0; n < u.Length; n++) {
                if (u[n].Length != 3) throw new InvalidDataException("3 成分の節点変位が必要です。");
                double a = 0, b = 0;
                for (int k = 0; k < 3; k++) {
                    double v = u[n][k], d = v - start[n][k];
                    a += v * v;
                    b += d * d;
                }
                if (a > max) { max = a; node = n; }
                change = Math.Max(change, b);
                minZ = Math.Min(minZ, u[n][2]);
            }
            double[] values = { frame.State.Pressure, 1000 * Math.Sqrt(max), node,
                                1000 * Math.Sqrt(change), 1000 * minZ, frame.Residual };
            string name = frame.Name;
            // Keep untrusted labels as text in both the page and spreadsheets.
            string safe = Regex.IsMatch(name, @"^\s*[=+@\-＝＋＠－]") ? "'" + name : name;
            csv.Append(i).Append(",\"").Append(safe.Replace("\"", "\"\"")).Append("\"");
            rows.Append("<tr><th scope='row'>").Append(i.ToString("00", Inv)).Append("　")
                .Append(WebUtility.HtmlEncode(name)).Append("</th>");
            for (int j = 0; j < values.Length; j++) {
                string value = Number(values[j]);
                csv.Append(",").Append(value);
                rows.Append("<td title='").Append(value).Append("'>")
                    .Append(values[j].ToString(j == 2 ? "0" : "G7", Inv)).Append("</td>");
            }
            rows.AppendLine("</tr>");
            csv.AppendLine();
        }
        string template;
        using (var reader = new StreamReader(Assembly.GetExecutingAssembly().GetManifestResourceStream("project.html")))
            template = reader.ReadToEnd();
        File.WriteAllText(Path.Combine(output, "stages.csv"), csv.ToString(), Encoding.UTF8);
        File.WriteAllText(Path.Combine(output, "result.html"), template.Replace("__ROWS__", rows.ToString()), Encoding.UTF8);
    }
}
