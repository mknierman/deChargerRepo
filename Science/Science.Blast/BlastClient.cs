//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
//
// you may obtain a copy of the License at
//
//    http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//-----------------------------------------------------------------------

using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Text;

namespace Science.Blast
{
    /// <summary>
    /// Runs NCBI BLAST+ against an injectable tools directory and working
    /// directory. Database files live in the working directory; the BLAST
    /// binaries stay in the tools directory so their DLLs load.
    /// </summary>
    public sealed class BlastClient
    {
        static readonly object Gate = new object();
        static readonly string[] IndexExtensions = { ".phr", ".pin", ".psq", ".pdb", ".pot", ".ptf", ".pto", ".psd", ".psi" };

        public BlastOptions Options { get; private set; }

        public BlastClient(BlastOptions options = null)
        {
            Options = options != null ? options.Clone() : BlastOptions.Resolve();
            Options.FillDefaults();
        }

        public bool CreateDatabase(StringBuilder fasta)
        {
            if (fasta == null)
                throw new ArgumentNullException("fasta");

            lock (Gate)
            {
                Options.FillDefaults();
                Options.ThrowIfToolsMissing();
                Options.EnsureWorkingDirectory();

                DeleteIndexFiles(Options.DatabasePath);

                var fastaText = fasta.ToString();
                if (string.IsNullOrWhiteSpace(fastaText) || fastaText.IndexOf('>') < 0)
                    throw new InvalidOperationException("No FASTA sequences were provided for BLAST indexing.");

                var fastaPath = Path.Combine(Options.WorkingDirectory, "AllTxtFiles.txt");
                File.WriteAllText(fastaPath, fastaText);

                var arguments = "-dbtype prot -in " + Quote(fastaPath) + " -out " + Quote(Options.DatabasePath) + " -title proteins";
                var result = Run(Options.MakeBlastDbPath, arguments, Options.ToolsDirectory);
                var created = File.Exists(Options.DatabasePath + ".phr");
                if (!created)
                    throw new InvalidOperationException("Failed to create BLAST index from " + fastaPath + "." + FormatProcessOutput(result));
                return true;
            }
        }

        public List<clsBlastpResults> Query(StringBuilder query)
        {
            if (query == null)
                throw new ArgumentNullException("query");

            lock (Gate)
            {
                Options.FillDefaults();
                Options.ThrowIfToolsMissing();
                Options.EnsureWorkingDirectory();

                if (!File.Exists(Options.DatabasePath + ".phr"))
                    throw new FileNotFoundException("BLAST database has not been created.", Options.DatabasePath + ".phr");

                var queryPath = Path.Combine(Options.WorkingDirectory, Path.GetRandomFileName().Replace(".", "") + ".txt");
                try
                {
                    File.WriteAllText(queryPath, query.ToString());

                    var arguments = "-query " + Quote(queryPath)
                        + " -evalue " + Options.EValue.ToString(CultureInfo.InvariantCulture)
                        + " -ungapped -max_target_seqs " + Options.MaxTargetSeqs.ToString(CultureInfo.InvariantCulture)
                        + " -comp_based_stats 0"
                        + " -db " + Quote(Options.DatabasePath)
                        + " -task " + Options.Task
                        + " -num_threads " + Options.NumThreads.ToString(CultureInfo.InvariantCulture)
                        + " -outfmt 10";

                    var result = Run(Options.BlastpPath, arguments, Options.ToolsDirectory);
                    return ParseTabular(result.StandardOutput);
                }
                finally
                {
                    try
                    {
                        if (File.Exists(queryPath))
                            File.Delete(queryPath);
                    }
                    catch
                    {
                    }
                }
            }
        }

        static ProcessResult Run(string fileName, string arguments, string workingDirectory)
        {
            var startInfo = new ProcessStartInfo(fileName, arguments)
            {
                UseShellExecute = false,
                RedirectStandardOutput = true,
                RedirectStandardError = true,
                WorkingDirectory = workingDirectory,
                CreateNoWindow = true,
                LoadUserProfile = true
            };

            using (var proc = Process.Start(startInfo))
            {
                var stderrTask = proc.StandardError.ReadToEndAsync();
                var stdout = proc.StandardOutput.ReadToEnd();
                var stderr = stderrTask.Result;
                proc.WaitForExit();
                return new ProcessResult
                {
                    ExitCode = proc.ExitCode,
                    StandardOutput = stdout ?? string.Empty,
                    StandardError = stderr ?? string.Empty
                };
            }
        }

        static List<clsBlastpResults> ParseTabular(string output)
        {
            var results = new List<clsBlastpResults>();
            if (string.IsNullOrWhiteSpace(output))
                return results;

            var lines = output.Split(new[] { "\n" }, StringSplitOptions.RemoveEmptyEntries);
            var separators = new[] { ",", "\r" };
            foreach (var line in lines)
            {
                var parts = line.Split(separators, StringSplitOptions.RemoveEmptyEntries);
                if (parts.Length < 12)
                    continue;

                double identity;
                int alignmentLength, mismatches, gapOpen, queryStart, queryEnd, sequenceStart, sequenceEnd;
                double expect, bitScore;
                if (!double.TryParse(parts[2], NumberStyles.Float, CultureInfo.InvariantCulture, out identity)
                    || !int.TryParse(parts[3], NumberStyles.Integer, CultureInfo.InvariantCulture, out alignmentLength)
                    || !int.TryParse(parts[4], NumberStyles.Integer, CultureInfo.InvariantCulture, out mismatches)
                    || !int.TryParse(parts[5], NumberStyles.Integer, CultureInfo.InvariantCulture, out gapOpen)
                    || !int.TryParse(parts[6], NumberStyles.Integer, CultureInfo.InvariantCulture, out queryStart)
                    || !int.TryParse(parts[7], NumberStyles.Integer, CultureInfo.InvariantCulture, out queryEnd)
                    || !int.TryParse(parts[8], NumberStyles.Integer, CultureInfo.InvariantCulture, out sequenceStart)
                    || !int.TryParse(parts[9], NumberStyles.Integer, CultureInfo.InvariantCulture, out sequenceEnd)
                    || !double.TryParse(parts[10], NumberStyles.Float, CultureInfo.InvariantCulture, out expect)
                    || !double.TryParse(parts[11], NumberStyles.Float, CultureInfo.InvariantCulture, out bitScore))
                {
                    continue;
                }

                results.Add(new clsBlastpResults
                {
                    QuerySequenceID = parts[0],
                    SubjectSequenceID = parts[1],
                    PercentageIdenticalMatch = identity,
                    AlignmentLength = alignmentLength,
                    NumberofMismatches = mismatches,
                    GapOpen = gapOpen,
                    QueryStart = queryStart,
                    QueryEnd = queryEnd,
                    SequenceStart = sequenceStart,
                    SequenceEnd = sequenceEnd,
                    Expectvalue = expect,
                    BitScore = bitScore
                });
            }

            return results;
        }

        static void DeleteIndexFiles(string databasePath)
        {
            foreach (var extension in IndexExtensions)
            {
                var path = databasePath + extension;
                if (File.Exists(path))
                    File.Delete(path);
            }
        }

        static string Quote(string path)
        {
            if (string.IsNullOrEmpty(path))
                return path;
            if (path.IndexOfAny(new[] { ' ', '\t' }) < 0)
                return path;
            return "\"" + path + "\"";
        }

        static string FormatProcessOutput(ProcessResult result)
        {
            var text = (result.StandardError ?? string.Empty).Trim();
            if (string.IsNullOrEmpty(text))
                text = (result.StandardOutput ?? string.Empty).Trim();
            if (string.IsNullOrEmpty(text))
                return string.Empty;
            return " " + text;
        }

        sealed class ProcessResult
        {
            public int ExitCode { get; set; }
            public string StandardOutput { get; set; }
            public string StandardError { get; set; }
        }
    }
}
