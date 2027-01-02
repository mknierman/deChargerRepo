using MassSpectrometry;
using Newtonsoft.Json;
using Science.Blast;
using Science.Proteomics;
using SignalProcessing;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;

namespace DeCharger.Cli
{
    static class Program
    {
        static int Main(string[] args)
        {
            if (args == null || args.Length == 0 || IsHelp(args[0]))
            {
                PrintUsage();
                return args == null || args.Length == 0 ? 1 : 0;
            }

            try
            {
                var command = args[0].ToLowerInvariant();
                var options = ParseOptions(args.Skip(1).ToArray());
                switch (command)
                {
                    case "detect":
                        return Detect(options);
                    case "tags":
                        return Tags(options);
                    case "search":
                        return Search(options);
                    case "run":
                        return Run(options);
                    default:
                        Console.Error.WriteLine("Unknown command: " + args[0]);
                        PrintUsage();
                        return 1;
                }
            }
            catch (Exception ex)
            {
                Console.Error.WriteLine(ex.Message);
                if (ex.StackTrace != null)
                    Console.Error.WriteLine(ex.StackTrace);
                return 1;
            }
        }

        static int Detect(Dictionary<string, string> options)
        {
            var input = Require(options, "input");
            var ppm = GetDouble(options, "ppm", 5);
            var minCharge = GetInt(options, "min-charge", 1);
            var maxCharge = GetInt(options, "max-charge", 40);
            int? scan = GetOptionalInt(options, "scan");

            using (var run = MsRun.Open(input, ppm))
            {
                var ions = new List<DetectedIon>();
                if (scan.HasValue)
                {
                    ions.AddRange(run.Detect(scan.Value, minCharge, maxCharge));
                }
                else
                {
                    throw new ArgumentException("detect requires --scan <n>.");
                }

                WriteJson(options, ions);
                return 0;
            }
        }

        static int Tags(Dictionary<string, string> options)
        {
            var ppm = GetDouble(options, "ppm", 5);
            var minCharge = GetInt(options, "min-charge", 1);
            var maxCharge = GetInt(options, "max-charge", 40);
            var includeDipeptides = GetBool(options, "dipeptides", false);
            var activation = ActivationParser.Parse(GetString(options, "activation", null));
            var matchListPath = GetString(options, "match-list", null);
            var matchListText = matchListPath != null ? File.ReadAllText(matchListPath) : null;
            var massLookup = ResidueMassTable.ParseMatchList(matchListText, includeDipeptides);

            List<Cluster> clusters;
            double parentMass = GetDouble(options, "parent-mass", double.NaN);

            if (options.ContainsKey("ions"))
            {
                var json = File.ReadAllText(options["ions"]);
                var detected = JsonConvert.DeserializeObject<List<DetectedIon>>(json) ?? new List<DetectedIon>();
                clusters = detected.Select(d => d.ToCluster()).ToList();
            }
            else
            {
                var input = Require(options, "input");
                var scan = GetInt(options, "scan", 0);
                if (scan <= 0)
                    throw new ArgumentException("tags requires --scan <n> when reading a spectrum file.");

                using (var run = MsRun.Open(input, ppm))
                {
                    if (activation == Activation.Unknown)
                        activation = ActivationParser.Parse(run.GetActivationType(scan));
                    clusters = run.DetectIons(scan, minCharge, maxCharge);
                }
            }

            var result = SequenceTagger.FindDetailed(clusters, new TagOptions
            {
                MatchTolerancePpm = ppm,
                ParentMass = parentMass,
                MassLookup = massLookup,
                IncludeDipeptides = includeDipeptides,
                Activation = activation
            });

            var payload = result.Tags.Select(t => new
            {
                sequence = t.Sequence,
                reverseSequence = t.ReverseSequence,
                rawSequence = t.RawSequence,
                start = t.Start,
                end = t.End,
                score = t.Score,
                numberOfAA = t.IndividualAAs != null ? t.IndividualAAs.Count : t.NumberofAA
            }).ToList();

            WriteJson(options, payload);
            return 0;
        }

        static int Search(Dictionary<string, string> options)
        {
            var fastaPath = Require(options, "fasta");
            var fasta = FastaReader.Read(fastaPath);
            var tags = ReadTagSequences(options);
            var minLength = GetInt(options, "min-tag-length", 4);
            var useBlast = GetBool(options, "blast", false);
            var client = useBlast ? new BlastClient(BlastFromCli(options)) : null;

            var hits = ProteinSearch.Search(tags, fasta, useBlast, client, minLength);
            WriteJson(options, hits);
            return 0;
        }

        static int Run(Dictionary<string, string> options)
        {
            var input = Require(options, "input");
            var fastaPath = Require(options, "fasta");
            var fasta = FastaReader.Read(fastaPath);
            var ppm = GetDouble(options, "ppm", 5);
            var activation = ParseActivation(options, "activation");
            var activationFilter = ParseActivation(options, "activation-filter");
            var useBlast = GetBool(options, "no-blast", false) ? false : GetBool(options, "blast", true);
            var matchListPath = GetString(options, "match-list", null);
            var matchListText = matchListPath != null ? File.ReadAllText(matchListPath) : null;
            var includeDipeptides = GetBool(options, "dipeptides", false);

            using (var run = MsRun.Open(input, ppm))
            {
                var hits = AutoScanJob.Run(run, fasta, new AutoScanOptions
                {
                    Ppm = ppm,
                    MinCharge = GetInt(options, "min-charge", 1),
                    MaxCharge = GetInt(options, "max-charge", 40),
                    MinTagLength = GetInt(options, "min-tag-length", 4),
                    IncludeDipeptides = includeDipeptides,
                    UseBlast = useBlast,
                    Activation = activation,
                    ActivationFilter = activationFilter,
                    MassLookup = ResidueMassTable.ParseMatchList(matchListText, includeDipeptides),
                    Blast = useBlast ? BlastFromCli(options) : null,
                    ScanNumbers = ParseScanNumbers(options),
                    PrecursorFromProduct = GetBool(options, "no-precursor-from-product", false)
                        ? false
                        : GetBool(options, "precursor-from-product", true),
                    AutoMergingEnabled = GetBool(options, "auto-merge", false),
                    AutoMergePrecursorToleranceDa = GetDouble(options, "merge-mass", 0.5),
                    AutoMergeRetentionTimeWindowMin = GetDouble(options, "merge-rt", 5),
                    MaxThreads = GetInt(options, "threads", 0),
                    MinPrecursorMass = GetDouble(options, "min-precursor-mass", PrecursorCutoff.DefaultMinPrecursorMassDa),
                    SkipCharge1 = GetBool(options, "no-skip-charge1", false)
                        ? false
                        : GetBool(options, "skip-charge1", true),
                    Log = msg => Console.Error.WriteLine(msg)
                });
                if (hits.Count == 0)
                    Console.Error.WriteLine("No scans searched.");
                var searched = 0;
                var skipped = 0;
                foreach (var hit in hits)
                {
                    if (hit == null)
                        continue;
                    if (PrecursorCutoff.IsSkipped(hit.Status))
                        skipped++;
                    else if (hit.Status != AutoScanStatus.Unsearched)
                        searched++;
                    var line = (string.IsNullOrEmpty(hit.ScanNumbers) ? hit.Scan.ToString(CultureInfo.InvariantCulture) : hit.ScanNumbers)
                        + "\t" + (hit.Status ?? string.Empty);
                    if (!string.IsNullOrEmpty(hit.ErrorDetail))
                        line += "\t" + hit.ErrorDetail;
                    Console.Error.WriteLine(line);
                }
                Console.Error.WriteLine("Searched " + searched + "; skipped " + skipped + ".");
                WriteResults(options, hits, DefaultResultsPath(input, ".json"));
                return 0;
            }
        }

        static Activation ParseActivation(Dictionary<string, string> options, string key)
        {
            var text = GetString(options, key, null);
            if (text == null)
                return Activation.Unknown;
            Activation activation;
            if (!ActivationParser.TryParse(text, out activation))
                throw new ArgumentException("Unknown --" + key + " value '" + text + "'. Use CID, HCD, ETD, ECD, or UVPD.");
            return activation;
        }

        static BlastOptions BlastFromCli(Dictionary<string, string> options)
        {
            var blast = new BlastOptions
            {
                ToolsDirectory = GetString(options, "blast-dir", null),
                WorkingDirectory = GetString(options, "work-dir", null)
            };
            BlastOptions.Current = blast;
            return blast;
        }

        static List<string> ReadTagSequences(Dictionary<string, string> options)
        {
            var query = GetString(options, "query", null);
            if (!string.IsNullOrWhiteSpace(query))
                return new List<string> { query };

            var tagsPath = Require(options, "tags");
            var json = File.ReadAllText(tagsPath);

            List<TagFileEntry> objects = null;
            try
            {
                objects = JsonConvert.DeserializeObject<List<TagFileEntry>>(json);
            }
            catch (JsonException)
            {
            }

            if (objects != null && objects.Count > 0 && objects.Exists(t => t != null && !string.IsNullOrWhiteSpace(t.Sequence)))
            {
                var sequences = new List<string>();
                foreach (var entry in objects)
                {
                    if (entry != null && !string.IsNullOrWhiteSpace(entry.Sequence))
                        sequences.Add(entry.Sequence);
                }
                return sequences;
            }

            List<string> strings = null;
            try
            {
                strings = JsonConvert.DeserializeObject<List<string>>(json);
            }
            catch (JsonException)
            {
            }

            if (strings != null && strings.Count > 0)
                return strings;

            throw new ArgumentException("tags file did not contain sequences.");
        }

        sealed class TagFileEntry
        {
            public string Sequence { get; set; }
        }

        static string DefaultResultsPath(string input, string extension = ".json")
        {
            if (string.IsNullOrWhiteSpace(input))
                throw new ArgumentException("A data file or folder path is required.", "input");

            var full = Path.GetFullPath(input.TrimEnd(Path.DirectorySeparatorChar, Path.AltDirectorySeparatorChar));
            var directory = Path.GetDirectoryName(full);
            var name = Path.GetFileNameWithoutExtension(full);
            if (string.IsNullOrEmpty(name))
                name = "decharger";
            if (string.IsNullOrEmpty(directory))
                directory = Directory.GetCurrentDirectory();
            if (string.IsNullOrEmpty(extension))
                extension = ".json";
            if (extension[0] != '.')
                extension = "." + extension;
            return Path.Combine(directory, name + "_decharger_results" + extension);
        }

        static string ResolveOutputFormat(Dictionary<string, string> options, string output)
        {
            if (GetBool(options, "tsv", false))
                return "tsv";
            var format = GetString(options, "format", null);
            if (!string.IsNullOrWhiteSpace(format))
                return format.Trim().ToLowerInvariant();
            if (!string.IsNullOrWhiteSpace(output))
            {
                var ext = Path.GetExtension(output);
                if (string.Equals(ext, ".tsv", StringComparison.OrdinalIgnoreCase)
                    || string.Equals(ext, ".txt", StringComparison.OrdinalIgnoreCase))
                    return "tsv";
            }
            return "json";
        }

        static void WriteResults(Dictionary<string, string> options, object payload, string defaultPath = null)
        {
            var output = GetString(options, "out", null);
            var format = ResolveOutputFormat(options, output);
            if (string.IsNullOrWhiteSpace(output))
            {
                if (string.Equals(format, "tsv", StringComparison.OrdinalIgnoreCase) && !string.IsNullOrWhiteSpace(defaultPath))
                    output = Path.ChangeExtension(defaultPath, ".tsv");
                else
                    output = defaultPath;
            }

            string text;
            if (string.Equals(format, "tsv", StringComparison.OrdinalIgnoreCase))
            {
                var hits = payload as IEnumerable<AutoScanHit>;
                if (hits == null)
                    throw new ArgumentException("--format tsv is only supported for decharger run results.");
                text = FormatHitsTsv(hits);
            }
            else
            {
                var settings = new JsonSerializerSettings { ReferenceLoopHandling = ReferenceLoopHandling.Ignore };
                settings.Converters.Add(new ClusterJsonConverter());
                text = JsonConvert.SerializeObject(payload, Formatting.Indented, settings);
            }

            if (string.IsNullOrWhiteSpace(output))
            {
                Console.WriteLine(text);
                return;
            }

            File.WriteAllText(output, text);
            Console.Error.WriteLine("Wrote " + Path.GetFullPath(output));
        }

        /// <summary>
        /// Writes detected ions as DetectedIon records. Raw Cluster objects have
        /// parent back-references and getters that throw when serialized.
        /// </summary>
        sealed class ClusterJsonConverter : JsonConverter
        {
            public override bool CanRead { get { return false; } }

            public override bool CanConvert(Type objectType)
            {
                return typeof(Cluster).IsAssignableFrom(objectType);
            }

            public override void WriteJson(JsonWriter writer, object value, JsonSerializer serializer)
            {
                var ion = DetectedIon.FromCluster((Cluster)value, 0);
                serializer.Serialize(writer, new { ion.MonoMass, ion.MonoMZ, ion.Z, ion.Score, ion.Intensity });
            }

            public override object ReadJson(JsonReader reader, Type objectType, object existingValue, JsonSerializer serializer)
            {
                throw new NotSupportedException();
            }
        }

        static string FormatHitsTsv(IEnumerable<AutoScanHit> hits)
        {
            var sb = new StringBuilder();
            sb.AppendLine("Scan\tScanNumbers\tStatus\tErrorDetail\tParentMass\tParentZ\tRetentionTime\tActivation\tTag\tAccession\tDescription\tSequence\tExpectValue\tAlignmentLength\tSubjectStart\tSubjectEnd\tCoveredSequence\tPeptideStart\tPeptideEnd\tDeltaMass\tNTermDeltaMass\tCTermDeltaMass");
            if (hits == null)
                return sb.ToString();

            foreach (var hit in hits)
            {
                if (hit == null)
                    continue;
                sb.Append(hit.Scan.ToString(CultureInfo.InvariantCulture));
                sb.Append('\t');
                sb.Append(TsvField(hit.ScanNumbers));
                sb.Append('\t');
                sb.Append(TsvField(hit.Status));
                sb.Append('\t');
                sb.Append(TsvField(hit.ErrorDetail));
                sb.Append('\t');
                sb.Append(FormatOptional(hit.ParentMass));
                sb.Append('\t');
                sb.Append(FormatOptional(hit.ParentZ));
                sb.Append('\t');
                sb.Append(FormatOptional(hit.RetentionTime));
                sb.Append('\t');
                sb.Append(TsvField(hit.Activation));
                sb.Append('\t');
                sb.Append(TsvField(hit.Tag));
                sb.Append('\t');
                sb.Append(TsvField(hit.Accession));
                sb.Append('\t');
                sb.Append(TsvField(hit.Description));
                sb.Append('\t');
                sb.Append(TsvField(hit.Sequence));
                sb.Append('\t');
                sb.Append(hit.ExpectValue.ToString("G", CultureInfo.InvariantCulture));
                sb.Append('\t');
                sb.Append(hit.AlignmentLength.ToString(CultureInfo.InvariantCulture));
                sb.Append('\t');
                sb.Append(hit.SubjectStart.ToString(CultureInfo.InvariantCulture));
                sb.Append('\t');
                sb.Append(hit.SubjectEnd.ToString(CultureInfo.InvariantCulture));
                sb.Append('\t');
                sb.Append(TsvField(hit.CoveredSequence));
                sb.Append('\t');
                sb.Append(hit.PeptideStart.ToString(CultureInfo.InvariantCulture));
                sb.Append('\t');
                sb.Append(hit.PeptideEnd.ToString(CultureInfo.InvariantCulture));
                sb.Append('\t');
                sb.Append(FormatOptional(hit.DeltaMass));
                sb.Append('\t');
                sb.Append(FormatOptional(hit.NTermDeltaMass));
                sb.Append('\t');
                sb.Append(FormatOptional(hit.CTermDeltaMass));
                sb.AppendLine();
            }
            return sb.ToString();
        }

        static string FormatOptional(double? value)
        {
            if (!value.HasValue)
                return string.Empty;
            return value.Value.ToString("G", CultureInfo.InvariantCulture);
        }

        static string FormatOptional(int? value)
        {
            if (!value.HasValue)
                return string.Empty;
            return value.Value.ToString(CultureInfo.InvariantCulture);
        }

        static string TsvField(string value)
        {
            if (string.IsNullOrEmpty(value))
                return string.Empty;
            return value.Replace('\t', ' ').Replace('\r', ' ').Replace('\n', ' ');
        }

        static void WriteJson(Dictionary<string, string> options, object payload, string defaultPath = null)
        {
            WriteResults(options, payload, defaultPath);
        }

        static Dictionary<string, string> ParseOptions(string[] args)
        {
            var options = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
            for (int i = 0; i < args.Length; i++)
            {
                var arg = args[i];
                if (!arg.StartsWith("--", StringComparison.Ordinal))
                    throw new ArgumentException("Unexpected argument: " + arg);

                var key = arg.Substring(2);
                string value = "true";
                if (i + 1 < args.Length && !args[i + 1].StartsWith("--", StringComparison.Ordinal))
                {
                    i++;
                    value = args[i];
                }
                options[key] = value;
            }
            return options;
        }

        static string Require(Dictionary<string, string> options, string key)
        {
            string value;
            if (!options.TryGetValue(key, out value) || string.IsNullOrWhiteSpace(value))
                throw new ArgumentException("Missing required --" + key + ".");
            return value;
        }

        static string GetString(Dictionary<string, string> options, string key, string fallback)
        {
            string value;
            if (options.TryGetValue(key, out value) && !string.IsNullOrWhiteSpace(value) && !string.Equals(value, "true", StringComparison.OrdinalIgnoreCase))
                return value;
            return fallback;
        }

        static int GetInt(Dictionary<string, string> options, string key, int fallback)
        {
            var text = GetString(options, key, null);
            if (text == null)
                return fallback;
            return int.Parse(text, CultureInfo.InvariantCulture);
        }

        static List<int> ParseScanNumbers(Dictionary<string, string> options)
        {
            var text = GetString(options, "scan", null);
            if (string.IsNullOrWhiteSpace(text))
                return null;

            var scans = new List<int>();
            foreach (var part in text.Split(new[] { ',', ' ', ';' }, StringSplitOptions.RemoveEmptyEntries))
                scans.Add(int.Parse(part, CultureInfo.InvariantCulture));
            return scans;
        }

        static int? GetOptionalInt(Dictionary<string, string> options, string key)
        {
            var text = GetString(options, key, null);
            if (text == null)
                return null;
            return int.Parse(text, CultureInfo.InvariantCulture);
        }

        static double GetDouble(Dictionary<string, string> options, string key, double fallback)
        {
            var text = GetString(options, key, null);
            if (text == null)
                return fallback;
            return double.Parse(text, CultureInfo.InvariantCulture);
        }

        static bool GetBool(Dictionary<string, string> options, string key, bool fallback)
        {
            string value;
            if (!options.TryGetValue(key, out value))
                return fallback;
            if (string.Equals(value, "true", StringComparison.OrdinalIgnoreCase) || string.Equals(value, "1", StringComparison.OrdinalIgnoreCase))
                return true;
            if (string.Equals(value, "false", StringComparison.OrdinalIgnoreCase) || string.Equals(value, "0", StringComparison.OrdinalIgnoreCase))
                return false;
            return fallback;
        }

        static bool IsHelp(string value)
        {
            return value == "-h" || value == "--help" || string.Equals(value, "help", StringComparison.OrdinalIgnoreCase);
        }

        static void PrintUsage()
        {
            Console.WriteLine("decharger detect --input <file> --scan <n> [--ppm 5] [--min-charge 1] [--max-charge 40] [--out ions.json]");
            Console.WriteLine("decharger tags   --input <file> --scan <n> [--ppm 5] [--activation hcd] [--parent-mass m] [--out tags.json]");
            Console.WriteLine("decharger tags   --ions ions.json [--ppm 5] [--activation etd] [--out tags.json]");
            Console.WriteLine("decharger search --tags tags.json --fasta db.fa [--blast] [--blast-dir dir] [--work-dir dir] [--out hits.json]");
            Console.WriteLine("decharger run    --input run.mzML --fasta db.fa [--activation ecd] [--activation-filter cid] [--scan 171,173] [--blast] [--format json|tsv] [--tsv] [--precursor-from-product] [--auto-merge] [--merge-mass 0.5] [--merge-rt 5] [--threads n] [--min-precursor-mass 600] [--skip-charge1] [--no-skip-charge1] [--out <input>_decharger_results.json]");
            Console.WriteLine("  --activation replaces each scan's recorded activation; --activation-filter keeps only scans recorded with that activation.");
        }
    }
}
