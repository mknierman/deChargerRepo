using System.IO;
using System.Linq;
using MassSpectrometry;
using NUnit.Framework;
using Science.Chemistry;
using SignalProcessing;

namespace Science.Tests
{
    [TestFixture]
    public class IsotopeCalcGoldenValueTests
    {
        [Test]
        public void NegativeIonMatchesPublishedEnvelope()
        {
            var ion = new Ion("C(80) H(112) N(16) O(16)", -1);
            PointSet result = ion.CalcIsotopePeaks();

            Assert.That(result, Is.Not.Empty);
            Assert.That(result.First().Key, Is.EqualTo(1552.84356602573).Within(1e-4));
            Assert.That(result.First().Value, Is.EqualTo(100f).Within(0.05f));

            // Intensities from Science.Chemistry/IsotopeCalcTests.txt for the first four peaks.
            double[] expectedMz = { 1552.84356602573, 1553.84657708013, 1554.84946185662, 1555.85226036895 };
            float[] expectedIntensity = { 100f, 94.92129f, 47.85474f, 16.91836f };

            var peaks = result.Take(expectedMz.Length).ToList();
            Assert.That(peaks.Count, Is.EqualTo(expectedMz.Length));

            for (int i = 0; i < expectedMz.Length; i++)
            {
                Assert.That(peaks[i].Key, Is.EqualTo(expectedMz[i]).Within(1e-4), "m/z mismatch at peak " + i);
                Assert.That(peaks[i].Value, Is.EqualTo(expectedIntensity[i]).Within(0.05f), "intensity mismatch at peak " + i);
            }
        }

        [Test]
        public void GoldenValueFileIsPresentForReference()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, "IsotopeCalcTests.txt");
            Assert.That(File.Exists(path), Is.True, "Copy IsotopeCalcTests.txt to the test output directory.");
            Assert.That(File.ReadAllText(path), Does.Contain("1552.84356602573"));
        }
    }
}
