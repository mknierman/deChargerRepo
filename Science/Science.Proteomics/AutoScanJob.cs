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

        /// <summary>
        /// Activation override. When set, it replaces every scan's recorded activation.
        /// Unknown keeps each scan's recorded activation.
        /// </summary>
        public Activation Activation { get; set; }

        /// <summary>
        /// Optional filter on the recorded activation, applied before the override.
        /// </summary>
        public Activation ActivationFilter { get; set; }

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
        /// Worker count for scan/group search. Values below 1 use
        /// Environment.ProcessorCount - 1 (minimum 1).
        /// </summary>
        public int MaxThreads { get; set; }

        /// <summary>
        /// Same flag as Detect Parent Charge Now (PrecursorFromProductEnabled).
        /// Agilent uses residual parent in the product scan; Thermo ignores it.
        /// </summary>
        public bool PrecursorFromProduct { get; set; }

        public bool AutoMergingEnabled { get; set; }

        public double AutoMergePrecursorToleranceDa { get; set; }

        public double AutoMergeRetentionTimeWindowMin { get; set; }

        /// <summary>
        /// Skip Auto Scan when the precursor neutral mass is known and below this
        /// cutoff in daltons. Default 600. Zero or negative turns the mass cutoff off.
        /// </summary>
        public double MinPrecursorMass { get; set; }

        /// <summary>
        /// Skip Auto Scan when the precursor charge is known and equal to 1,
        /// regardless of mass. Default true. Unknown charge is still searched.
        /// </summary>
        public bool SkipCharge1 { get; set; }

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
            AutoMergingEnabled = false;
            AutoMergePrecursorToleranceDa = ScanAutoMerger.DefaultPrecursorToleranceDa;
            AutoMergeRetentionTimeWindowMin = ScanAutoMerger.DefaultRetentionTimeWindowMin;
            CancellationToken = default(CancellationToken);
            MaxThreads = 0;
            MinPrecursorMass = PrecursorCutoff.DefaultMinPrecursorMassDa;
            SkipCharge1 = true;
        }
    }

    public sealed class AutoScanHit
    {
        public int Scan { get; set; }

        public string ScanNumbers { get; set; }

        public double? ParentMass { get; set; }

        public int? ParentZ { get; set; }

        public double? RetentionTime { get; set; }

        /// <summary>Effective activation: the override when set, otherwise the recorded value.</summary>
        public string Activation { get; set; }

        public string Status { get; set; }

        public string ErrorDetail { get; set; }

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

        public int MismatchCount { get; set; }

        public List<FindSequenceTags.SequenceTag> Tags { get; set; }

        public List<Cluster> Ions { get; set; }

        public string CoveredSequence { get; set; }

        public int PeptideStart { get; set; }

        public int PeptideEnd { get; set; }

        public double? DeltaMass { get; set; }

        public double? NTermDeltaMass { get; set; }

        public double? CTermDeltaMass { get; set; }

        public double MatchTolerancePpm { get; set; }

        public bool ParentFitFailed { get; set; }
    }

    /// <summary>
    /// Sequential MS2 walk: optionally filter by activation, optionally merge by precursor
    /// and retention time, tag, match exactly, and BLAST only scans with no exact hit.
    /// Every searched scan or merge group is returned with a status.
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

                try
                {
                    if (string.IsNullOrWhiteSpace(parent.Activation))
                        parent.Activation = run.GetActivationType(parent.ScanNumber);
                }
                catch (Exception ex)
                {
                    if (options.ActivationFilter != Activation.Unknown)
                    {
                        var failed = BaseHit(parent, null, options);
                        failed.Status = AutoScanStatus.Error;
                        failed.ErrorDetail = "Activation lookup failed: " + ex.Message;
                        hits.Add(failed);
                        Emit(options, failed);
                        continue;
                    }
                    Log(options, "Activation lookup failed for scan " + parent.ScanNumber + ": " + ex.Message);
                }

                worklist.Add(parent);
            }

            var filtered = ActivationScanFilter.Apply(worklist, options.ActivationFilter);
            if (filtered.Count == 0 && options.ActivationFilter != Activation.Unknown)
                Log(options, "Activation filter matched 0 scans.");

            var groups = ScanAutoMerger.Group(
                filtered,
                options.AutoMergingEnabled,
                options.AutoMergePrecursorToleranceDa,
                options.AutoMergeRetentionTimeWindowMin,
                options.Activation != Activation.Unknown || options.ActivationFilter != Activation.Unknown);

            Log(options, "Searching " + groups.Count + " scan groups from " + filtered.Count + " spectra.");
            var searchStarted = DateTime.UtcNow;
            ReportProgress(options, 0, groups.Count, AutoScanConcurrency.FormatProgress(0, groups.Count, searchStarted, "scan groups"));

            var maxThreads = AutoScanConcurrency.ClampMaxThreads(options.MaxThreads);
            var mapped = AutoScanConcurrency.Map(
                groups,
                maxThreads,
                token,
                (group, index) =>
                {
                    var label = ScanLabel(group);
                    if (index == 0 || (index + 1) % 25 == 0 || index + 1 == groups.Count)
                        Log(options, "Scan " + label + " (" + (index + 1) + "/" + groups.Count + ").");
                    return SearchGroup(run, fasta, client, options, group, token);
                },
                (index, row) =>
                {
                    hits.Add(row);
                    Emit(options, row);
                },
                (done, total) => ReportProgress(
                    options,
                    done,
                    total,
                    AutoScanConcurrency.FormatProgress(done, total, searchStarted, "scan groups")),
                (group, index) => UnsearchedHit(group, options),
                (group, index, ex) =>
                {
                    var row = BaseHit(RepresentativeParent(group), group, options);
                    row.Status = AutoScanStatus.Error;
                    row.ErrorDetail = ex.Message;
                    Log(options, "ERR scan " + ScanLabel(group) + ": " + ex.Message);
                    return row;
                });

            if (hits.Count == 0 && mapped != null)
            {
                foreach (var row in mapped)
                {
                    if (row != null)
                        hits.Add(row);
                }
            }

            if (token.IsCancellationRequested)
            {
                Log(options, "Auto Scan cancelled after " + CountSearched(hits) + " searched scan groups.");
                ReportProgress(options, CountSearched(hits), groups.Count, "Auto Scan cancelled. " + CountSearched(hits) + "/" + groups.Count + " scan groups kept.");
                return hits;
            }

            var skipped = CountSkipped(hits);
            var searched = CountSearched(hits) - skipped;
            Log(options, "Finished with " + searched + " searched scan groups and " + skipped + " skipped.");
            ReportProgress(options, groups.Count, groups.Count, "Finished with " + searched + " searched scan groups and " + skipped + " skipped.");
            return hits;
        }

        static AutoScanHit SearchGroup(
            MsRun run,
            IList<FastaRecord> fasta,
            BlastClient client,
            AutoScanOptions options,
            List<SpectrumInfo> group,
            CancellationToken token)
        {
            var parent = group[0];
            AssignParents(run, options, group);
            parent = RepresentativeParent(group);
            var row = BaseHit(parent, group, options);
            row.MatchTolerancePpm = options.Ppm > 0 ? options.Ppm : 10;

            var skipStatus = PrecursorCutoff.SkipStatus(
                parent.ParentMass,
                ChargeForSkip(run, group, parent),
                options.MinPrecursorMass,
                options.SkipCharge1);
            if (skipStatus != null)
            {
                row.Status = skipStatus;
                return row;
            }

            var ions = new List<Cluster>();
            var detectErrors = new List<string>();
            foreach (var member in group)
            {
                token.ThrowIfCancellationRequested();
                try
                {
                    var detected = run.DetectIons(member.ScanNumber, options.MinCharge, options.MaxCharge);
                    if (detected != null)
                        ions.AddRange(detected);
                }
                catch (Exception ex)
                {
                    detectErrors.Add("scan " + member.ScanNumber + ": " + ex.Message);
                }
            }

            if (detectErrors.Count == group.Count)
            {
                row.Status = AutoScanStatus.Error;
                row.ErrorDetail = string.Join("; ", detectErrors);
                return row;
            }

            if (detectErrors.Count > 0)
                row.ErrorDetail = string.Join("; ", detectErrors);

            ions = ScanAutoMerger.CombineIons(ions, options.Ppm);
            row.Ions = ions;
            if (ions.Count == 0)
            {
                row.Status = AutoScanStatus.NoTags;
                return row;
            }

            var scanActivation = ActivationParser.Effective(options.Activation, parent.Activation);
            List<FindSequenceTags.SequenceTag> tags;
            try
            {
                tags = SequenceTagger.Find(ions, new TagOptions
                {
                    MatchTolerancePpm = options.Ppm,
                    ParentMass = parent.ParentMass.HasValue ? parent.ParentMass.Value : double.NaN,
                    MassLookup = options.MassLookup,
                    IncludeDipeptides = options.IncludeDipeptides,
                    Activation = scanActivation,
                    CancellationToken = token
                });
            }
            catch (OperationCanceledException)
            {
                throw;
            }
            catch (Exception ex)
            {
                row.Status = AutoScanStatus.Error;
                row.ErrorDetail = AppendError(row.ErrorDetail, "Tag finding failed: " + ex.Message);
                return row;
            }

            var selected = TagSelector.Select(tags, options.MinTagLength);
            row.Tags = selected;
            if (selected.Count == 0)
            {
                row.Status = AutoScanStatus.NoTags;
                return row;
            }

            var sequences = selected.Select(tag => tag.Sequence).ToList();
            ProteinHit top;
            try
            {
                top = ProteinSearch.MatchScan(sequences, fasta, options.UseBlast, client, options.MinTagLength, token);
            }
            catch (OperationCanceledException)
            {
                throw;
            }
            catch (Exception ex)
            {
                row.Status = AutoScanStatus.Error;
                row.ErrorDetail = AppendError(row.ErrorDetail, "Protein search failed: " + ex.Message);
                return row;
            }

            if (top == null)
            {
                row.Status = AutoScanStatus.NoHit;
                return row;
            }

            row.ParentMass = parent.ParentMass;
            row.ParentZ = parent.ParentZ;
            row.Tag = top.MatchedTag;
            row.Accession = top.Accession;
            row.Description = top.Description;
            row.Sequence = top.Sequence;
            row.ExpectValue = top.ExpectValue;
            row.AlignmentLength = top.AlignmentLength;
            row.SubjectStart = top.SubjectStart;
            row.SubjectEnd = top.SubjectEnd;
            row.QueryStart = top.QueryStart;
            row.QueryEnd = top.QueryEnd;
            row.IsBlast = top.IsBlast;
            row.IsReverse = top.IsReverse;
            row.MismatchCount = top.MismatchCount;
            row.Status = AutoScanStatus.ForHit(top);
            ParentMassMapper.Apply(row, row.MatchTolerancePpm);
            if (row.PeptideStart <= 0 || row.PeptideEnd < row.PeptideStart)
            {
                row.ParentFitFailed = true;
                row.ErrorDetail = AppendError(row.ErrorDetail, "Parent mass fit failed.");
            }
            return row;
        }

        static void AssignParents(MsRun run, AutoScanOptions options, List<SpectrumInfo> group)
        {
            if (group == null)
                return;
            foreach (var member in group)
            {
                if (member == null)
                    continue;
                run.EnsureParent(member, options.PrecursorFromProduct);
            }
        }

        /// <summary>
        /// Charge used for the +1 skip. Header or detected charge counts.
        /// Assumed Charge State filling Z=1 with no precursor mass is treated as unknown
        /// so those scans are still searched.
        /// </summary>
        static int? ChargeForSkip(MsRun run, List<SpectrumInfo> group, SpectrumInfo parent)
        {
            if (parent == null)
                return null;
            if (PrecursorCutoff.HasKnownCharge(parent.ParentZ) && PrecursorCutoff.HasKnownMass(parent.ParentMass))
                return parent.ParentZ;
            if (group != null)
            {
                foreach (var member in group)
                {
                    if (member == null)
                        continue;
                    var headerZ = run.ParentCharge(member.ScanNumber);
                    if (PrecursorCutoff.HasKnownCharge(headerZ))
                        return headerZ;
                }
            }
            if (PrecursorCutoff.HasKnownMass(parent.ParentMass))
                return parent.ParentZ;
            return null;
        }

        static SpectrumInfo RepresentativeParent(List<SpectrumInfo> group)
        {
            if (group == null || group.Count == 0)
                return new SpectrumInfo();
            foreach (var member in group)
            {
                if (member != null && member.ParentMass.HasValue && member.ParentMass.Value > 0
                    && member.ParentZ.HasValue && member.ParentZ.Value > 0)
                    return member;
            }
            foreach (var member in group)
            {
                if (member != null && member.ParentMass.HasValue && member.ParentMass.Value > 0)
                    return member;
            }
            return group[0];
        }

        static AutoScanHit UnsearchedHit(List<SpectrumInfo> group, AutoScanOptions options)
        {
            var parent = RepresentativeParent(group);
            var row = BaseHit(parent, group, options);
            row.Status = AutoScanStatus.Unsearched;
            row.ErrorDetail = "Not searched because Auto Scan was cancelled.";
            return row;
        }

        static int CountSearched(List<AutoScanHit> hits)
        {
            var count = 0;
            foreach (var hit in hits)
            {
                if (hit != null && hit.Status != AutoScanStatus.Unsearched)
                    count++;
            }
            return count;
        }

        static int CountSkipped(List<AutoScanHit> hits)
        {
            var count = 0;
            foreach (var hit in hits)
            {
                if (hit != null && PrecursorCutoff.IsSkipped(hit.Status))
                    count++;
            }
            return count;
        }

        static AutoScanHit BaseHit(SpectrumInfo parent, List<SpectrumInfo> group, AutoScanOptions options)
        {
            return new AutoScanHit
            {
                Scan = parent.ScanNumber,
                ScanNumbers = group == null ? parent.ScanNumber.ToString() : ScanLabel(group),
                ParentMass = parent.ParentMass,
                ParentZ = parent.ParentZ,
                RetentionTime = parent.RetentionTime,
                Activation = options.Activation != Activation.Unknown
                    ? ActivationParser.ToDisplayName(options.Activation)
                    : parent.Activation,
                Status = AutoScanStatus.NoHit
            };
        }

        static string ScanLabel(IEnumerable<SpectrumInfo> group)
        {
            return string.Join(",", group.Where(s => s != null).Select(s => s.ScanNumber));
        }

        static string AppendError(string existing, string next)
        {
            if (string.IsNullOrEmpty(existing))
                return next;
            return existing + "; " + next;
        }

        static void Emit(AutoScanOptions options, AutoScanHit hit)
        {
            if (options != null && options.OnHit != null)
                options.OnHit(hit);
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
            var started = DateTime.UtcNow;
            return run.DetectParentMasses(
                token,
                options.StartScan,
                options.EndScan,
                options.ScanNumbers,
                options.PrecursorFromProduct,
                (current, total, message) => ReportProgress(
                    options,
                    current,
                    total,
                    AutoScanConcurrency.FormatProgress(current, total, started, "scans")));
        }
    }
}
