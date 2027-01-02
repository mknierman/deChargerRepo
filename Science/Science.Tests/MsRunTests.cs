using System;
using System.IO;
using MassSpectrometry;
using NUnit.Framework;
using Science.Proteomics;

namespace Science.Tests
{
    [TestFixture]
    public class MsRunTests
    {
        [Test]
        public void OpenThrowsWhenPathIsMissing()
        {
            Assert.Throws<FileNotFoundException>(() => MsRun.Open(Path.Combine(Path.GetTempPath(), Guid.NewGuid().ToString("N") + ".mzML")));
        }

        [Test]
        public void OpenThrowsWhenPathIsEmpty()
        {
            Assert.Throws<ArgumentException>(() => MsRun.Open(" "));
        }

        [Test]
        public void WrapThrowsWhenProviderIsNull()
        {
            Assert.Throws<ArgumentNullException>(() => MsRun.Wrap(null));
        }

        [Test]
        public void NormalizeScanRangeTreatsMinusOneAsFullFile()
        {
            int start = -1;
            int end = -1;
            MsRun.NormalizeScanRange(ref start, ref end);
            Assert.That(start, Is.EqualTo(1));
            Assert.That(end, Is.EqualTo(int.MaxValue));
        }

        [Test]
        public void AutoScanOptionsDefaultToMergeTabParentDetection()
        {
            var options = new AutoScanOptions();
            Assert.That(options.PrecursorFromProduct, Is.True);
            Assert.That(options.StartScan, Is.EqualTo(-1));
            Assert.That(options.EndScan, Is.EqualTo(-1));
            Assert.That(options.MinPrecursorMass, Is.EqualTo(600));
            Assert.That(options.SkipCharge1, Is.True);
        }

        [Test]
        public void SpectrumInfoParentSettersAcceptNull()
        {
            var info = new SpectrumInfo();
            Assert.DoesNotThrow(() =>
            {
                info.ParentMass = null;
                info.ParentZ = null;
            });
            Assert.That(info.ParentMass, Is.Null);
            Assert.That(info.ParentZ, Is.Null);
        }

        [Test]
        public void TryMassFromMzAndChargeComputesNeutralMass()
        {
            double mass;
            Assert.That(MsRun.TryMassFromMzAndCharge(500.0, 3, out mass), Is.True);
            Assert.That(mass, Is.EqualTo(MassSpecExtensions.ToMass(500.0, 3)).Within(1e-6));
            Assert.That(MsRun.TryMassFromMzAndCharge(null, 3, out mass), Is.False);
            Assert.That(MsRun.TryMassFromMzAndCharge(500.0, null, out mass), Is.False);
            Assert.That(MsRun.TryMassFromMzAndCharge(0, 3, out mass), Is.False);
        }

        [Test]
        public void DetectParentMassesPopulatesPrecursorFromHeader()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, "precursor-header.mzML");
            Assert.That(File.Exists(path), Is.True, "Fixture precursor-header.mzML was not copied to the test output.");

            using (var run = MsRun.Open(path, 5))
            {
                var parents = run.DetectParentMasses(default(System.Threading.CancellationToken), -1, -1, new[] { 2 }, false);
                Assert.That(parents.Count, Is.EqualTo(1));
                Assert.That(parents[0].ParentZ, Is.EqualTo(2));
                Assert.That(parents[0].ParentMass.HasValue, Is.True);
                Assert.That(parents[0].ParentMass.Value, Is.EqualTo(400.0.ToMass(2)).Within(0.05));
            }
        }

        [Test]
        public void AutoScanNoTagsRowStillHasPrecursorMassAndCharge()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, "precursor-header.mzML");
            using (var run = MsRun.Open(path, 5))
            {
                var hits = AutoScanJob.Run(run, new FastaRecord[0], new AutoScanOptions
                {
                    UseBlast = false,
                    ScanNumbers = new[] { 2 },
                    PrecursorFromProduct = false,
                    MinTagLength = 4
                });
                Assert.That(hits.Count, Is.EqualTo(1));
                Assert.That(hits[0].ParentZ, Is.EqualTo(2));
                Assert.That(hits[0].ParentMass.HasValue, Is.True);
                Assert.That(hits[0].ParentMass.Value, Is.GreaterThan(0));
            }
        }

        [Test]
        public void AutoScanExactHitFitsParentPeptideAroundTag()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, "feqyak-ms2.mzML");
            Assert.That(File.Exists(path), Is.True, "Fixture feqyak-ms2.mzML was not copied to the test output.");

            var fasta = FastaReader.Parse(new StringReader(
                ">P1 PIGBOS1\nMFRRLTFAQLLFATVLGIAGGVYIFQPVFEQYAKDQKELKEKMQLVQESEEKKS\n"));
            using (var run = MsRun.Open(path, 5))
            {
                var hits = AutoScanJob.Run(run, fasta, new AutoScanOptions
                {
                    UseBlast = false,
                    ScanNumbers = new[] { 2 },
                    PrecursorFromProduct = false,
                    MinTagLength = 4,
                    Ppm = 5
                });
                Assert.That(hits.Count, Is.EqualTo(1));
                Assert.That(hits[0].Status, Is.EqualTo(AutoScanStatus.Exact));
                Assert.That(hits[0].ParentZ, Is.EqualTo(2));
                Assert.That(hits[0].ParentMass.HasValue, Is.True);
                Assert.That(hits[0].ParentMass.Value, Is.EqualTo(784.375).Within(0.05));
                Assert.That(hits[0].CoveredSequence, Is.EqualTo("FEQYAK"));
                Assert.That(hits[0].PeptideStart, Is.EqualTo(29));
                Assert.That(hits[0].PeptideEnd, Is.EqualTo(34));
                Assert.That(hits[0].SubjectStart, Is.EqualTo(30));
                Assert.That(hits[0].SubjectEnd, Is.EqualTo(33));
                Assert.That(hits[0].IsReverse, Is.True);
                Assert.That(hits[0].DeltaMass.HasValue, Is.True);
                Assert.That(Math.Abs(hits[0].DeltaMass.Value), Is.LessThan(0.05));
            }
        }

        [Test]
        public void OpenThrowsForUnsupportedExtension()
        {
            var path = Path.Combine(Path.GetTempPath(), Guid.NewGuid().ToString("N") + ".txt");
            File.WriteAllText(path, "not a spectrum");
            try
            {
                Assert.Throws<NotSupportedException>(() => MsRun.Open(path));
            }
            finally
            {
                File.Delete(path);
            }
        }
    }
}
