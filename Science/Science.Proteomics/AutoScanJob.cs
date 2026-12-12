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

using MassSpectrometry;
using Science.Blast;
using SignalProcessing;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading;

namespace Science.Proteomics
{
    public sealed class AutoScanOptions
    {
        public double Ppm { get; set; }

        public int MinCharge { get; set; }

        public int MaxCharge { get; set; }

        public int MinTagLength { get; set; }

        public bool IncludeDipeptides { get; set; }

        public bool UseBlast { get; set; }

        public Activation Activation { get; set; }

        public IDictionary<double, string> MassLookup { get; set; }

        public BlastOptions Blast { get; set; }

        public IList<int> ScanNumbers { get; set; }

        public int StartScan { get; set; }

        public int EndScan { get; set; }

        public Action<string> Log { get; set; }

        public Action<int, int, string> Progress { get; set; }

        public Action<AutoScanHit> OnHit { get; set; }

        public CancellationToken CancellationToken { get; set; }

        /// <summary>
        /// Same flag as Detect Parent Charge Now (PrecursorFromProductEnabled).
        /// Agilent uses residual parent in the product scan; Thermo ignores it.
        /// </summary>
        public bool PrecursorFromProduct { get; set; }

        public AutoScanOptions()
        {
            Ppm = 5;
            MinCharge = 1;
            MaxCharge = 40;
            MinTagLength = 4;
            UseBlast = true;
            Activation = Activation.Unknown;
            StartScan = -1;
            EndScan = -1;
            PrecursorFromProduct = true;
            CancellationToken = default(CancellationToken);
        }
    }

    public sealed class AutoScanHit
    {
        public int Scan { get; set; }

        public double? ParentMass { get; set; }

        public int? ParentZ { get; set; }

        public double? RetentionTime { get; set; }

        public string Activation { get; set; }

        public string Tag { get; set; }

        public string Accession { get; set; }

        public string Description { get; set; }

        public string Sequence { get; set; }

        public double ExpectValue { get; set; }

        public int AlignmentLength { get; set; }

        public int SubjectStart { get; set; }

        public int SubjectEnd { get; set; }

        public int QueryStart { get; set; }

        public int QueryEnd { get; set; }

        public bool IsBlast { get; set; }

        public bool IsReverse { get; set; }

        public List<FindSequenceTags.SequenceTag> Tags { get; set; }

        public List<Cluster> Ions { get; set; }

        public string CoveredSequence { get; set; }

        public int PeptideStart { get; set; }

        public int PeptideEnd { get; set; }

        public double? DeltaMass { get; set; }
    }

    /// <summary>
    /// Sequential MS2 walk: detect, tag, search, keep one top hit per scan.
    /// No Parallel.ForEach and no 0.5 Da cluster merge.
    /// </summary>
    public static class AutoScanJob
    {
        public static List<AutoScanHit> Run(MsRun run, IList<FastaRecord> fasta, AutoScanOptions options = null)
        {
            if (run == null)
                throw new ArgumentNullException("run");
            if (fasta == null)
                throw new ArgumentNullException("fasta");

            options = options ?? new AutoScanOptions();
            var token = options.CancellationToken;
            BlastClient client = null;
            if (options.UseBlast)
            {
                client = new BlastClient(options.Blast);
                ProteinSearch.Index(fasta, client);
            }

            var hits = new List<AutoScanHit>();
            Log(options, "Detecting parent ions...");
            ReportProgress(options, 0, 0, "Detecting parent ions...");
            var parents = LoadParents(run, options, token);
            if (parents == null || parents.Count == 0)
            {
                Log(options, "No spectra loaded.");
                return hits;
            }
            Log(options, "Loaded " + parents.Count + " spectra.");

            var restrictToListedScans = options.ScanNumbers != null && options.ScanNumbers.Count > 0;
            var worklist = new List<SpectrumInfo>();
            foreach (var parent in parents)
            {
                token.ThrowIfCancellationRequested();
                if (parent == null)
                    continue;
                if (!restrictToListedScans && parent.MsLevel == SpecMsLevel.MS
                    && (!parent.ParentMass.HasValue || parent.ParentMass.Value <= 0))
                    continue;

                if (string.IsNullOrWhiteSpace(parent.Activation))
                {
                    try
                    {
                        parent.Activation = run.GetActivationType(parent.ScanNumber);
                    }
                    catch
                    {
                    }
                }

                var scanActivation = ActivationParser.Parse(parent.Activation);
                if (!restrictToListedScans && options.Activation != Activation.Unknown && scanActivation != options.Activation)
                    continue;
                worklist.Add(parent);
            }

            if (worklist.Count == 0 && !restrictToListedScans && options.Activation != Activation.Unknown)
            {
                foreach (var parent in parents)
                {
                    if (parent == null || (parent.MsLevel == SpecMsLevel.MS
                        && (!parent.ParentMass.HasValue || parent.ParentMass.Value <= 0)))
                        continue;
                    worklist.Add(parent);
                }
            }

            Log(options, "Searching " + worklist.Count + " spectra.");
            ReportProgress(options, 0, worklist.Count, "Searching " + worklist.Count + " spectra.");
            var index = 0;
            foreach (var parent in worklist)
            {
                token.ThrowIfCancellationRequested();
                index++;
                if (index == 1 || index % 25 == 0 || index == worklist.Count)
                    Log(options, "Scan " + parent.ScanNumber + " (" + index + "/" + worklist.Count + ").");
                ReportProgress(options, index, worklist.Count, "Scan " + parent.ScanNumber + " (" + index + "/" + worklist.Count + ").");
                var scanActivation = ActivationParser.Parse(parent.Activation);

                List<Cluster> ions;
                try
                {
                    ions = run.DetectIons(parent.ScanNumber, options.MinCharge, options.MaxCharge);
                }
                catch
                {
                    continue;
                }

                if (ions == null || ions.Count == 0)
                    continue;

                var tags = SequenceTagger.Find(ions, new TagOptions
                {
                    MatchTolerancePpm = options.Ppm,
                    ParentMass = parent.ParentMass.HasValue ? parent.ParentMass.Value : double.NaN,
                    MassLookup = options.MassLookup,
                    IncludeDipeptides = options.IncludeDipeptides,
                    Activation = scanActivation == Activation.Unknown ? options.Activation : scanActivation,
                    CancellationToken = token
                });

                var sequences = new List<string>();
                if (tags != null)
                {
                    foreach (var tag in tags)
                    {
                        if (tag != null && !string.IsNullOrEmpty(tag.Sequence) && tag.Sequence.Length >= options.MinTagLength)
                            sequences.Add(tag.Sequence);
                    }
                }

                if (sequences.Count == 0)
                    continue;

                List<ProteinHit> proteinHits = options.UseBlast
                    ? ProteinSearch.Blast(sequences, fasta, client, options.MinTagLength, token)
                    : ProteinSearch.Exact(sequences, fasta, options.MinTagLength, token);

                var top = ProteinSearch.TopHit(proteinHits);
                if (top == null)
                    continue;

                run.EnsureParent(parent, options.PrecursorFromProduct);
                var hit = new AutoScanHit
                {
                    Scan = parent.ScanNumber,
                    ParentMass = parent.ParentMass,
                    ParentZ = parent.ParentZ,
                    RetentionTime = parent.RetentionTime,
                    Activation = parent.Activation,
                    Tag = top.MatchedTag,
                    Accession = top.Accession,
                    Description = top.Description,
                    Sequence = top.Sequence,
                    ExpectValue = top.ExpectValue,
                    AlignmentLength = top.AlignmentLength,
                    SubjectStart = top.SubjectStart,
                    SubjectEnd = top.SubjectEnd,
                    QueryStart = top.QueryStart,
                    QueryEnd = top.QueryEnd,
                    IsBlast = options.UseBlast,
                    IsReverse = top.IsReverse,
                    Tags = tags,
                    Ions = ions
                };
                ParentMassMapper.Apply(hit, options.Ppm > 0 ? options.Ppm : 10);
                hits.Add(hit);
                if (options.OnHit != null)
                    options.OnHit(hit);
            }

            Log(options, "Finished with " + hits.Count + " protein hits.");
            ReportProgress(options, worklist.Count, worklist.Count, "Finished with " + hits.Count + " protein hits.");
            return hits;
        }

        static void Log(AutoScanOptions options, string message)
        {
            if (options != null && options.Log != null)
                options.Log(message);
        }

        static void ReportProgress(AutoScanOptions options, int current, int total, string message)
        {
            if (options != null && options.Progress != null)
                options.Progress(current, total, message);
        }

        static List<SpectrumInfo> LoadParents(MsRun run, AutoScanOptions options, CancellationToken token)
        {
            return run.DetectParentMasses(
                token,
                options.StartScan,
                options.EndScan,
                options.ScanNumbers,
                options.PrecursorFromProduct,
                (current, total, message) => ReportProgress(options, current, total, message));
        }
    }
}
