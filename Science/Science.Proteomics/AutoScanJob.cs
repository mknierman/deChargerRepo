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

        public bool AutoMergingEnabled { get; set; }

        public double AutoMergePrecursorToleranceDa { get; set; }

        public double AutoMergeRetentionTimeWindowMin { get; set; }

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
        }
    }

    public sealed class AutoScanHit
    {
        public int Scan { get; set; }

        public string ScanNumbers { get; set; }

        public double? ParentMass { get; set; }

        public int? ParentZ { get; set; }

        public double? RetentionTime { get; set; }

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
    }

    /// <summary>
    /// Sequential MS2 walk: filter by activation, optionally merge by precursor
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
                    if (options.Activation != Activation.Unknown)
                    {
                        var failed = BaseHit(parent, null);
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

            var filtered = ActivationScanFilter.Apply(worklist, options.Activation);
            if (filtered.Count == 0 && options.Activation != Activation.Unknown)
                Log(options, "Activation filter matched 0 scans.");

            var groups = ScanAutoMerger.Group(
                filtered,
                options.AutoMergingEnabled,
                options.AutoMergePrecursorToleranceDa,
                options.AutoMergeRetentionTimeWindowMin,
                options.Activation != Activation.Unknown);

            Log(options, "Searching " + groups.Count + " scan groups from " + filtered.Count + " spectra.");
            ReportProgress(options, 0, groups.Count, "Searching " + groups.Count + " scan groups.");
            var index = 0;
            foreach (var group in groups)
            {
                token.ThrowIfCancellationRequested();
                index++;
                var label = ScanLabel(group);
                if (index == 1 || index % 25 == 0 || index == groups.Count)
                    Log(options, "Scan " + label + " (" + index + "/" + groups.Count + ").");
                ReportProgress(options, index, groups.Count, "Scan " + label + " (" + index + "/" + groups.Count + ").");

                AutoScanHit row;
                try
                {
                    row = SearchGroup(run, fasta, client, options, group, token);
                }
                catch (OperationCanceledException)
                {
                    throw;
                }
                catch (Exception ex)
                {
                    row = BaseHit(group[0], group);
                    row.Status = AutoScanStatus.Error;
                    row.ErrorDetail = ex.Message;
                    Log(options, "ERR scan " + label + ": " + ex.Message);
                }

                hits.Add(row);
                Emit(options, row);
            }

            Log(options, "Finished with " + hits.Count + " searched scan groups.");
            ReportProgress(options, groups.Count, groups.Count, "Finished with " + hits.Count + " searched scan groups.");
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
            var row = BaseHit(parent, group);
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

            var scanActivation = ActivationParser.Parse(parent.Activation);
            List<FindSequenceTags.SequenceTag> tags;
            try
            {
                tags = SequenceTagger.Find(ions, new TagOptions
                {
                    MatchTolerancePpm = options.Ppm,
                    ParentMass = parent.ParentMass.HasValue ? parent.ParentMass.Value : double.NaN,
                    MassLookup = options.MassLookup,
                    IncludeDipeptides = options.IncludeDipeptides,
                    Activation = scanActivation == Activation.Unknown ? options.Activation : scanActivation,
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

            run.EnsureParent(parent, options.PrecursorFromProduct);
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
            ParentMassMapper.Apply(row, options.Ppm > 0 ? options.Ppm : 10);
            return row;
        }

        static AutoScanHit BaseHit(SpectrumInfo parent, List<SpectrumInfo> group)
        {
            return new AutoScanHit
            {
                Scan = parent.ScanNumber,
                ScanNumbers = group == null ? parent.ScanNumber.ToString() : ScanLabel(group),
                ParentMass = parent.ParentMass,
                ParentZ = parent.ParentZ,
                RetentionTime = parent.RetentionTime,
                Activation = parent.Activation,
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
