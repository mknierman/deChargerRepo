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
