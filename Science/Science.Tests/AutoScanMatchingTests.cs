using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using MassSpectrometry;
using NUnit.Framework;
using Science.Proteomics;

namespace Science.Tests
{
    [TestFixture]
    public class AutoScanMatchingTests
    {
        [Test]
        public void AutoMergeGroupsScansInsideMassAndRetentionWindows()
        {
            var scans = new List<SpectrumInfo>
            {
                Scan(10, 1000.0, 12.0, "HCD"),
                Scan(11, 1000.2, 12.4, "HCD"),
                Scan(12, 1002.0, 12.1, "HCD"),
                Scan(13, 1000.1, 20.0, "HCD")
            };

            var groups = ScanAutoMerger.Group(scans, true, 0.5, 5, false);

            Assert.That(groups.Count, Is.EqualTo(3));
            Assert.That(groups[0].Select(s => s.ScanNumber), Is.EqualTo(new[] { 10, 11 }));
            Assert.That(groups[1].Select(s => s.ScanNumber), Is.EqualTo(new[] { 12 }));
            Assert.That(groups[2].Select(s => s.ScanNumber), Is.EqualTo(new[] { 13 }));
        }

        [Test]
        public void AutoMergeDisabledKeepsEachScanSeparate()
        {
            var scans = new List<SpectrumInfo>
            {
                Scan(10, 1000.0, 12.0, "HCD"),
                Scan(11, 1000.1, 12.1, "HCD")
            };

            var groups = ScanAutoMerger.Group(scans, false, 0.5, 5, false);

            Assert.That(groups.Count, Is.EqualTo(2));
            Assert.That(groups.All(g => g.Count == 1), Is.True);
        }

        [Test]
        public void AutoMergeDoesNotJoinIncompatibleActivations()
        {
            var scans = new List<SpectrumInfo>
            {
                Scan(10, 1000.0, 12.0, "HCD"),
                Scan(11, 1000.1, 12.1, "ETD")
            };

            var groups = ScanAutoMerger.Group(scans, true, 0.5, 5, false);

            Assert.That(groups.Count, Is.EqualTo(2));
        }

        [Test]
        public void ActivationFilterStaysEmptyWhenNothingMatches()
        {
            var scans = new List<SpectrumInfo>
            {
                Scan(10, 1000.0, 12.0, "HCD"),
                Scan(11, 1100.0, 13.0, "CID")
            };

            var kept = ActivationScanFilter.Apply(scans, Activation.Etd);

            Assert.That(kept, Is.Empty);
        }

        [Test]
        public void ActivationFilterKeepsOnlyTheRequestedMethod()
        {
            var scans = new List<SpectrumInfo>
            {
                Scan(10, 1000.0, 12.0, "HCD"),
                Scan(11, 1100.0, 13.0, "ETD")
            };

            var kept = ActivationScanFilter.Apply(scans, Activation.Hcd);

            Assert.That(kept.Select(s => s.ScanNumber), Is.EqualTo(new[] { 10 }));
        }

        [Test]
        public void StatusLabelsCoverExactBlastNoTagsNoHitAndError()
        {
            Assert.That(AutoScanStatus.ForHit(new ProteinHit { IsBlast = false, PercentIdentity = 100, MismatchCount = 0 }), Is.EqualTo(AutoScanStatus.Exact));
            Assert.That(AutoScanStatus.ForHit(new ProteinHit { IsBlast = true, AlignmentLength = 8 }), Is.EqualTo(AutoScanStatus.Blast));
            Assert.That(AutoScanStatus.ForHit(null), Is.EqualTo(AutoScanStatus.NoHit));
            Assert.That(AutoScanStatus.NoTags, Is.EqualTo("No tags"));
            Assert.That(AutoScanStatus.Error, Is.EqualTo("ERR"));
            Assert.That(AutoScanStatus.Unsearched, Is.EqualTo("Unsearched"));
            Assert.That(AutoScanStatus.BelowCutoff, Is.EqualTo("Below cutoff"));
            Assert.That(AutoScanStatus.SkippedCharge1, Is.EqualTo("Skipped +1"));
            Assert.That(AutoScanStatus.IsIdentified(AutoScanStatus.Exact), Is.True);
            Assert.That(AutoScanStatus.IsIdentified(AutoScanStatus.Error), Is.False);
            Assert.That(AutoScanStatus.IsIdentified(AutoScanStatus.Unsearched), Is.False);
            Assert.That(AutoScanStatus.IsIdentified(AutoScanStatus.BelowCutoff), Is.False);
            Assert.That(AutoScanStatus.IsIdentified(AutoScanStatus.SkippedCharge1), Is.False);

            var error = new AutoScanHit
            {
                Scan = 42,
                Status = AutoScanStatus.Error,
                ErrorDetail = "ion detection failed"
            };
            Assert.That(error.Status, Is.EqualTo("ERR"));
            Assert.That(error.ErrorDetail, Does.Contain("ion detection failed"));
        }

        [Test]
        public void TagSelectorKeepsMinimumLengthAndSortsByScore()
        {
            var tags = new[]
            {
                new FindSequenceTags.SequenceTag { RawSequence = "PEP", Score = 0.01f },
                new FindSequenceTags.SequenceTag { RawSequence = "PEPTIDE", Score = 0.40f },
                new FindSequenceTags.SequenceTag { RawSequence = "PEPTIDER", Score = 0.10f }
            };

            var selected = TagSelector.Select(tags, 4);

            Assert.That(selected.Select(t => t.Sequence), Is.EqualTo(new[] { "PEPTIDER", "PEPTIDE" }));
        }

        [Test]
        public void ExactMatchWinsAndIsNotClassifiedAsBlast()
        {
            var fasta = FastaReader.Parse(new StringReader(">P1 Demo\nMPEPTIDEKAAA\n"));
            var hit = ProteinSearch.MatchScan(new[] { "PEPTIDE", "ZZZZZZ" }, fasta, true, null, 4, default(System.Threading.CancellationToken));

            Assert.That(hit, Is.Not.Null);
            Assert.That(hit.IsBlast, Is.False);
            Assert.That(AutoScanStatus.ForHit(hit), Is.EqualTo(AutoScanStatus.Exact));
            Assert.That(hit.MatchedTag, Is.EqualTo("PEPTIDE"));
        }

        [Test]
        public void ExactSearchFindsReverseTag()
        {
            var fasta = FastaReader.Parse(new StringReader(">P1 Demo\nMPEPTIDEK\n"));
            var hits = ProteinSearch.Exact(new[] { "EDITPEP" }, fasta, 4);
            Assert.That(hits.Any(h => h.IsReverse), Is.True);
        }

        [Test]
        public void BlastMismatchTableCapsErrorsByAlignedLength()
        {
            Assert.That(BlastMatchPolicy.MaxAllowedMismatches(5), Is.EqualTo(1));
            Assert.That(BlastMatchPolicy.MaxAllowedMismatches(6), Is.EqualTo(2));
            Assert.That(BlastMatchPolicy.MaxAllowedMismatches(11), Is.EqualTo(2));
            Assert.That(BlastMatchPolicy.MaxAllowedMismatches(12), Is.EqualTo(3));
            Assert.That(BlastMatchPolicy.MaxAllowedMismatches(23), Is.EqualTo(3));
            Assert.That(BlastMatchPolicy.MaxAllowedMismatches(24), Is.EqualTo(4));
            Assert.That(BlastMatchPolicy.MaxAllowedMismatches(48), Is.EqualTo(4));
            Assert.That(BlastMatchPolicy.MaxAllowedMismatches(80), Is.EqualTo(4));
        }

        [Test]
        public void BlastRejectsHitsOverTheMismatchTable()
        {
            var weak = BlastHit("PEPTIDEK", "PEPTAAAA", 1, 8, 0.001);
            Assert.That(BlastMatchPolicy.IsAllowed(weak), Is.False);

            var allowed = BlastHit("PEPTIDEK", "PEPTIAAK", 1, 8, 2.0);
            Assert.That(BlastMatchPolicy.IsAllowed(allowed), Is.True);
        }

        [Test]
        public void BlastPrefersAdjacentErrorsOverScatteredErrors()
        {
            var scattered = BlastHit("ACDEFGHIK", "ARDERGHIK", 1, 9, 0.0001);
            var adjacent = BlastHit("ACDEFGHIK", "ACQQFGHIK", 1, 9, 1.5);

            var best = BlastMatchPolicy.SelectBest(new[] { scattered, adjacent });

            Assert.That(best, Is.SameAs(adjacent));
            Assert.That(adjacent.MismatchRunCount, Is.EqualTo(1));
            Assert.That(scattered.MismatchRunCount, Is.EqualTo(2));
        }

        [Test]
        public void ExactParentFitExtendsKnownPeptideAroundTag()
        {
            const string protein = "XXPEPTIDEKXX";
            var tagStartMass = ResidueSum("PE");
            var tagEndMass = ResidueSum("PEPTIDE");
            var precursor = PeptideMass("PEPTIDEK");

            var region = TagProteinFitter.Fit(protein, 5, 9, precursor, tagStartMass, tagEndMass, false, 10);

            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo("PEPTIDEK"));
            Assert.That(region.Start, Is.EqualTo(3));
            Assert.That(region.End, Is.EqualTo(10));
            Assert.That(region.DeltaMass, Is.EqualTo(0).Within(0.05));
            Assert.That(region.NTermDeltaMass, Is.EqualTo(0).Within(0.05));
            Assert.That(region.CTermDeltaMass, Is.EqualTo(0).Within(0.05));
        }

        [Test]
        public void ParentFitRecordsNAndCTerminalDeltaWhenEndsDoNotMatchResidues()
        {
            const string protein = "PEPTIDEK";
            var observedN = ResidueSum("AA");
            var observedC = ResidueSum("AAPEPTIDEK");
            var precursor = observedC + ParentMassMapper.Water + 15.0;

            var region = TagProteinFitter.Fit(protein, 1, 8, precursor, observedN, observedC, false, 10);

            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo("PEPTIDEK"));
            Assert.That(region.NTermDeltaMass, Is.EqualTo(observedN).Within(0.05));
            Assert.That(region.CTermDeltaMass, Is.GreaterThan(1));
            Assert.That(Math.Abs(region.DeltaMass), Is.GreaterThan(1));
        }

        [Test]
        public void ForwardAndReverseTagsFitTheSamePeptideFromOppositeIonEnds()
        {
            const string protein = "XXPEPTIDEKXX";
            var precursor = PeptideMass("PEPTIDEK");
            var forward = TagProteinFitter.Fit(
                protein,
                5,
                9,
                precursor,
                ResidueSum("PE"),
                ResidueSum("PEPTIDE"),
                false,
                10);
            var reverse = TagProteinFitter.Fit(
                protein,
                5,
                9,
                precursor,
                ResidueSum("K"),
                ResidueSum("PTIDEK"),
                true,
                10);

            Assert.That(forward, Is.Not.Null);
            Assert.That(reverse, Is.Not.Null);
            Assert.That(forward.Sequence, Is.EqualTo("PEPTIDEK"));
            Assert.That(reverse.Sequence, Is.EqualTo("PEPTIDEK"));
            Assert.That(forward.Start, Is.EqualTo(3));
            Assert.That(reverse.Start, Is.EqualTo(3));
            Assert.That(forward.End, Is.EqualTo(10));
            Assert.That(reverse.End, Is.EqualTo(10));
        }

        [Test]
        public void TagFitKeepsObservedTagMassesAndRecordsEndDeltas()
        {
            const string protein = "AAPEPTIDEKGG";
            var tagStartMass = ResidueSum("AA");
            var tagEndMass = ResidueSum("AAPEPTIDEK");
            var precursor = PeptideMass("AAPEPTIDEKGG") + 42.0;

            var region = TagProteinFitter.Fit(protein, 3, 10, precursor, tagStartMass, tagEndMass, false, 10);

            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo("AAPEPTIDEKGG"));
            Assert.That(region.Start, Is.EqualTo(1));
            Assert.That(region.End, Is.EqualTo(12));
            Assert.That(region.NTermDeltaMass, Is.EqualTo(0).Within(0.05));
            Assert.That(region.CTermDeltaMass, Is.EqualTo(42.0).Within(0.05));
            Assert.That(region.DeltaMass, Is.EqualTo(42.0).Within(0.05));
        }

        [Test]
        public void TagFitAddsEndDeltaWhenProteinFlankCannotMatchObservedMass()
        {
            const string protein = "PEPTIDEK";
            var observedN = ResidueSum("AA");
            var observedC = ResidueSum("AAPEPTIDEK");
            var precursor = observedC + ParentMassMapper.Water + 15.0;

            var region = TagProteinFitter.Fit(protein, 1, 8, precursor, observedN, observedC, false, 10);

            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo("PEPTIDEK"));
            Assert.That(region.Start, Is.EqualTo(1));
            Assert.That(region.End, Is.EqualTo(8));
            Assert.That(region.NTermDeltaMass, Is.EqualTo(observedN).Within(0.05));
            Assert.That(region.CTermDeltaMass, Is.GreaterThan(1));
        }

        static ProteinHit BlastHit(string tag, string protein, int subjectStart, int subjectEnd, double expect)
        {
            var hit = new ProteinHit
            {
                MatchedTag = tag,
                Sequence = protein,
                SubjectStart = subjectStart,
                SubjectEnd = subjectEnd,
                QueryStart = 1,
                QueryEnd = tag.Length,
                AlignmentLength = tag.Length,
                ExpectValue = expect,
                IsBlast = true,
                Accession = protein
            };
            BlastMatchPolicy.Measure(hit);
            return hit;
        }

        static SpectrumInfo Scan(int scan, double mass, double rt, string activation)
        {
            var info = new SpectrumInfo
            {
                ScanNumber = scan,
                RetentionTime = rt,
                Activation = activation
            };
            info.ParentMass = mass;
            return info;
        }

        static double PeptideMass(string peptide)
        {
            return ResidueSum(peptide) + ParentMassMapper.Water;
        }

        static double ResidueSum(string peptide)
        {
            double mass = 0;
            foreach (var residue in peptide)
                mass += ResidueMass(residue.ToString());
            return mass;
        }

        static double ResidueMass(string residue)
        {
            foreach (var pair in ResidueMassTable.DefaultResidues)
            {
                if (pair.Key == residue)
                    return pair.Value;
            }
            Assert.Fail("Missing residue " + residue);
            return 0;
        }
    }
}
