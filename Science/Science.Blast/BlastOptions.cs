//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
//
// you may not use this file except in compliance with the License.
//
// You may obtain a copy of the License at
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
using System.IO;
using System.Reflection;

namespace Science.Blast
{
    /// <summary>
    /// Locations and BLAST+ knobs. Tools stay where they shipped; the working
    /// directory holds only the indexed database and query files. Nothing here
    /// deletes %AppData%\DeCharger.
    /// </summary>
    public sealed class BlastOptions
    {
        public const string ToolsDirectoryVariable = "DECHARGER_BLAST_DIR";
        public const string WorkingDirectoryVariable = "DECHARGER_BLAST_WORK";

        static BlastOptions _current;

        public string ToolsDirectory { get; set; }

        public string WorkingDirectory { get; set; }

        public string DatabaseName { get; set; }

        public string BlastpFileName { get; set; }

        public string MakeBlastDbFileName { get; set; }

        public double EValue { get; set; }

        public int MaxTargetSeqs { get; set; }

        public int NumThreads { get; set; }

        public string Task { get; set; }

        public BlastOptions()
        {
            DatabaseName = "indexeddatabase";
            EValue = 2500;
            MaxTargetSeqs = 100;
            NumThreads = 4;
            Task = "blastp-short";
        }

        /// <summary>
        /// Optional override used by the CLI and tests. WPF leaves this null
        /// so <see cref="Resolve"/> finds Executables next to the viewer.
        /// </summary>
        public static BlastOptions Current
        {
            get { return _current; }
            set { _current = value; }
        }

        public static BlastOptions Resolve()
        {
            var options = Current != null ? Current.Clone() : new BlastOptions();
            options.FillDefaults();
            return options;
        }

        public BlastOptions Clone()
        {
            return new BlastOptions
            {
                ToolsDirectory = ToolsDirectory,
                WorkingDirectory = WorkingDirectory,
                DatabaseName = DatabaseName,
                BlastpFileName = BlastpFileName,
                MakeBlastDbFileName = MakeBlastDbFileName,
                EValue = EValue,
                MaxTargetSeqs = MaxTargetSeqs,
                NumThreads = NumThreads,
                Task = Task
            };
        }

        public void FillDefaults()
        {
            if (string.IsNullOrWhiteSpace(DatabaseName))
                DatabaseName = "indexeddatabase";
            if (EValue <= 0)
                EValue = 2500;
            if (MaxTargetSeqs <= 0)
                MaxTargetSeqs = 100;
            if (NumThreads <= 0)
                NumThreads = 4;
            if (string.IsNullOrWhiteSpace(Task))
                Task = "blastp-short";

            if (string.IsNullOrWhiteSpace(ToolsDirectory))
                ToolsDirectory = Environment.GetEnvironmentVariable(ToolsDirectoryVariable);
            if (string.IsNullOrWhiteSpace(ToolsDirectory))
                ToolsDirectory = FindToolsDirectory();

            if (string.IsNullOrWhiteSpace(WorkingDirectory))
                WorkingDirectory = Environment.GetEnvironmentVariable(WorkingDirectoryVariable);
            if (string.IsNullOrWhiteSpace(WorkingDirectory))
                WorkingDirectory = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.ApplicationData), "DeCharger");

            if (string.IsNullOrWhiteSpace(BlastpFileName))
                BlastpFileName = FindFileName(ToolsDirectory, BlastpCandidates());
            if (string.IsNullOrWhiteSpace(MakeBlastDbFileName))
                MakeBlastDbFileName = FindFileName(ToolsDirectory, MakeBlastDbCandidates());
        }

        public string BlastpPath
        {
            get { return CombineTool(BlastpFileName); }
        }

        public string MakeBlastDbPath
        {
            get { return CombineTool(MakeBlastDbFileName); }
        }

        public string DatabasePath
        {
            get { return Path.Combine(WorkingDirectory ?? string.Empty, DatabaseName ?? "indexeddatabase"); }
        }

        public bool ToolsExist()
        {
            return File.Exists(BlastpPath) && File.Exists(MakeBlastDbPath);
        }

        public void EnsureWorkingDirectory()
        {
            if (string.IsNullOrWhiteSpace(WorkingDirectory))
                throw new InvalidOperationException("BLAST working directory is not set.");
            Directory.CreateDirectory(WorkingDirectory);
        }

        public void ThrowIfToolsMissing()
        {
            if (!File.Exists(MakeBlastDbPath))
                throw new FileNotFoundException("makeblastdb was not found. Set DECHARGER_BLAST_DIR or --blast-dir to the BLAST Executables folder.", MakeBlastDbPath);
            if (!File.Exists(BlastpPath))
                throw new FileNotFoundException("blastp was not found. Set DECHARGER_BLAST_DIR or --blast-dir to the BLAST Executables folder.", BlastpPath);
        }

        string CombineTool(string fileName)
        {
            if (string.IsNullOrWhiteSpace(fileName))
                return null;
            if (Path.IsPathRooted(fileName))
                return fileName;
            if (string.IsNullOrWhiteSpace(ToolsDirectory))
                return fileName;
            return Path.Combine(ToolsDirectory, fileName);
        }

        static string[] BlastpCandidates()
        {
            return Environment.Is64BitProcess
                ? new[] { "blastp.exe", "blastp32.exe" }
                : new[] { "blastp32.exe", "blastp.exe" };
        }

        static string[] MakeBlastDbCandidates()
        {
            return Environment.Is64BitProcess
                ? new[] { "makeblastdb.exe", "makeblastdb32.exe" }
                : new[] { "makeblastdb32.exe", "makeblastdb.exe" };
        }

        static string FindFileName(string directory, string[] names)
        {
            if (!string.IsNullOrWhiteSpace(directory) && Directory.Exists(directory))
            {
                for (int i = 0; i < names.Length; i++)
                {
                    if (File.Exists(Path.Combine(directory, names[i])))
                        return names[i];
                }
            }
            return names[0];
        }

        static string FindToolsDirectory()
        {
            var assembly = Assembly.GetExecutingAssembly();
            var candidates = new[]
            {
                Path.Combine(AppDomain.CurrentDomain.BaseDirectory ?? string.Empty, "Executables"),
                PathBeside(assembly.Location, "Executables"),
                PathBesideCodeBase(assembly, "Executables"),
                Path.GetDirectoryName(assembly.Location),
                AppDomain.CurrentDomain.BaseDirectory
            };

            foreach (var candidate in candidates)
            {
                if (DirectoryHasTools(candidate))
                    return candidate;
            }

            return candidates[0];
        }

        static bool DirectoryHasTools(string directory)
        {
            if (string.IsNullOrWhiteSpace(directory) || !Directory.Exists(directory))
                return false;
            return File.Exists(Path.Combine(directory, "blastp32.exe"))
                || File.Exists(Path.Combine(directory, "blastp.exe"))
                || File.Exists(Path.Combine(directory, "makeblastdb32.exe"))
                || File.Exists(Path.Combine(directory, "makeblastdb.exe"));
        }

        static string PathBeside(string file, string folder)
        {
            if (string.IsNullOrWhiteSpace(file))
                return null;
            var dir = Path.GetDirectoryName(file);
            return string.IsNullOrWhiteSpace(dir) ? null : Path.Combine(dir, folder);
        }

        static string PathBesideCodeBase(Assembly assembly, string folder)
        {
            try
            {
                if (assembly == null || string.IsNullOrWhiteSpace(assembly.CodeBase))
                    return null;
                var uri = new Uri(assembly.CodeBase);
                return PathBeside(uri.LocalPath, folder);
            }
            catch
            {
                return null;
            }
        }
    }
}
