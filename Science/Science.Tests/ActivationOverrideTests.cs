using System.Collections.Generic;
using System.IO;
using System.Linq;
using MassSpectrometry;
using NUnit.Framework;
using Science.Proteomics;

namespace Science.Tests
{
    [TestFixture]
    public class ActivationOverrideTests
    {
        const double Ammonia = 17.026549;
        const double Hydrogen = 1.007825;
        const double Acetyl = 42.010565;

        // Peptide GAPEPTIDEK; tag PTIDE at 5-9.
        const string Peptide = "GAPEPTIDEK";

        [Test]
        public void IonOffsetsMatchCAndZRadicalChemistry()
        {
            Assert.That(TagProteinFitter.CIonOffsetFromB, Is.EqualTo(17.0265).Within(0.0001));
            Assert.That(TagProteinFitter.ZRadicalOffsetFromY, Is.EqualTo(-16.019).Within(0.001));
        }

        [TestCase(Activation.Ecd)]
        [TestCase(Activation.Etd)]
        public void ForwardCIonTagFitsWithZeroEndDeltas(Activation activation)
        {
            var region = TagProteinFitter.Fit("XX" + Peptide + "XX", 7, 11, Mass(Peptide),
                CIon("GAPE"), CIon("GAPEPTIDE"), false, 10, activation);

            Assert.That(region.Sequence, Is.EqualTo(Peptide));
            Assert.That(region.NTermDeltaMass, Is.EqualTo(0).Within(0.001));
            Assert.That(region.CTermDeltaMass, Is.EqualTo(0).Within(0.001));
        }

        [TestCase(Activation.Ecd)]
        [TestCase(Activation.Etd)]
        public void ReverseZRadicalTagFitsWithZeroEndDeltas(Activation activation)
        {
            var region = TagProteinFitter.Fit("XX" + Peptide + "XX", 7, 11, Mass(Peptide),
                ZIon("K"), ZIon("PTIDEK"), true, 10, activation);

            Assert.That(region.Sequence, Is.EqualTo(Peptide));
            Assert.That(region.NTermDeltaMass, Is.EqualTo(0).Within(0.001));
            Assert.That(region.CTermDeltaMass, Is.EqualTo(0).Within(0.001));
        }

        [TestCase(false)]
        [TestCase(true)]
        public void UnexplainedNTerminalMassStaysOnTheNTerminus(bool reverse)
        {
            var start = reverse ? ZIon("K") : CIon("GAPE") + Acetyl;
            var end = reverse ? ZIon("PTIDEK") : CIon("GAPEPTIDE") + Acetyl;

            var region = TagProteinFitter.Fit(Peptide, 5, 9, Mass(Peptide) + Acetyl, start, end, reverse, 10, Activation.Ecd);

            Assert.That(region.Sequence, Is.EqualTo(Peptide));
            Assert.That(region.NTermDeltaMass, Is.EqualTo(Acetyl).Within(0.001));
            Assert.That(region.CTermDeltaMass, Is.EqualTo(0).Within(0.001));
        }

        [TestCase(Activation.Cid)]
        [TestCase(Activation.Hcd)]
        [TestCase(Activation.Unknown)]
        public void OtherActivationsKeepBIonFitting(Activation activation)
        {
            var region = TagProteinFitter.Fit(Peptide, 5, 9, Mass(Peptide),
                CIon("GAPE"), CIon("GAPEPTIDE"), false, 10, activation);

            Assert.That(region.NTermDeltaMass, Is.EqualTo(Ammonia).Within(0.001));
            Assert.That(region.CTermDeltaMass, Is.EqualTo(-Ammonia).Within(0.001));
        }

        [Test]
        public void MapperUsesTheHitActivation()
        {
            var hit = new AutoScanHit
            {
                Activation = "ECD",
                Sequence = Peptide,
                SubjectStart = 5,
                SubjectEnd = 9,
                ParentMass = Mass(Peptide),
                Tag = "PTIDE",
                Tags = new List<FindSequenceTags.SequenceTag>
                {
                    new FindSequenceTags.SequenceTag { RawSequence = "PTIDE", Start = CIon("GAPE"), End = CIon("GAPEPTIDE") }
                }
            };

            ParentMassMapper.Apply(hit);

            Assert.That(hit.CoveredSequence, Is.EqualTo(Peptide));
            Assert.That(hit.NTermDeltaMass.Value, Is.EqualTo(0).Within(0.001));
            Assert.That(hit.CTermDeltaMass.Value, Is.EqualTo(0).Within(0.001));
        }

        [Test]
        public void OverrideWinsOverRecordedActivation()
        {
            Assert.That(ActivationParser.Effective(Activation.Ecd, "CID"), Is.EqualTo(Activation.Ecd));
            Assert.That(ActivationParser.Effective(Activation.Cid, "ETD"), Is.EqualTo(Activation.Cid));
            Assert.That(ActivationParser.Effective(Activation.Unknown, "HCD"), Is.EqualTo(Activation.Hcd));
        }

        [Test]
        public void AutoScanOverrideSearchesMismatchedScansAndFitsWithTheOverride()
        {
            var recorded = Run(Activation.Unknown, Activation.Unknown).Single();
            Assert.That(ActivationParser.Parse(recorded.Activation), Is.EqualTo(Activation.Hcd));

            var overridden = Run(Activation.Ecd, Activation.Unknown).Single();
            Assert.That(overridden.Status, Is.EqualTo(AutoScanStatus.Exact));
            Assert.That(overridden.Activation, Is.EqualTo("ECD"));

            var expected = Run(Activation.Unknown, Activation.Unknown).Single();
            expected.Activation = "ECD";
            ParentMassMapper.Apply(expected, expected.MatchTolerancePpm);
            Assert.That(expected.CTermDeltaMass.Value, Is.Not.EqualTo(recorded.CTermDeltaMass.Value).Within(0.5));
            Assert.That(overridden.NTermDeltaMass.Value, Is.EqualTo(expected.NTermDeltaMass.Value).Within(1e-6));
            Assert.That(overridden.CTermDeltaMass.Value, Is.EqualTo(expected.CTermDeltaMass.Value).Within(1e-6));
        }

        [Test]
        public void ExplicitFilterUsesRecordedActivationIndependentlyOfOverride()
        {
            Assert.That(Run(Activation.Ecd, Activation.Ecd), Is.Empty);

            var hit = Run(Activation.Ecd, Activation.Hcd).Single();
            Assert.That(hit.Activation, Is.EqualTo("ECD"));
        }

        static List<AutoScanHit> Run(Activation activation, Activation filter)
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, "feqyak-ms2.mzML");
            var fasta = FastaReader.Parse(new StringReader(
                ">P1 PIGBOS1\nMFRRLTFAQLLFATVLGIAGGVYIFQPVFEQYAKDQKELKEKMQLVQESEEKKS\n"));
            using (var run = MsRun.Open(path, 5))
            {
                return AutoScanJob.Run(run, fasta, new AutoScanOptions
                {
                    UseBlast = false,
                    ScanNumbers = new[] { 2 },
                    PrecursorFromProduct = false,
                    MinTagLength = 4,
                    Ppm = 5,
                    MaxThreads = 1,
                    Activation = activation,
                    ActivationFilter = filter
                });
            }
        }

        static double CIon(string residues)
        {
            return Sum(residues) + Ammonia;
        }

        static double ZIon(string residues)
        {
            return Sum(residues) + ParentMassMapper.Water - Ammonia + Hydrogen;
        }

        static double Mass(string peptide)
        {
            return Sum(peptide) + ParentMassMapper.Water;
        }

        static double Sum(string residues)
        {
            return residues.Sum(r => ResidueMassTable.DefaultResidues.First(p => p.Key == r.ToString()).Value);
        }
    }
}
