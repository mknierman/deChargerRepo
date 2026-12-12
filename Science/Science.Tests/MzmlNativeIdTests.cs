using MassSpectrometry;
using NUnit.Framework;

namespace Science.Tests
{
    [TestFixture]
    public class MzmlNativeIdTests
    {
        [Test]
        public void ThermoScanTokenWins()
        {
            Assert.That(MzmlNativeId.ResolveScanNumber("controllerType=0 controllerNumber=1 scan=171", 10), Is.EqualTo(171));
        }

        [Test]
        public void AgilentScanIdFallsBackToOneBasedIndex()
        {
            Assert.That(MzmlNativeId.ResolveScanNumber("scanId=179694", 170), Is.EqualTo(171));
            Assert.That(MzmlNativeId.ResolveScanNumber("scanId=183493", 172), Is.EqualTo(173));
        }

        [Test]
        public void MissingIdUsesOneBasedIndex()
        {
            Assert.That(MzmlNativeId.ResolveScanNumber(null, 0), Is.EqualTo(1));
        }
    }
}
