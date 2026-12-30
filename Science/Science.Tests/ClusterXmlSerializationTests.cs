using System.IO;
using System.Xml.Serialization;
using MassSpectrometry;
using NUnit.Framework;
using SignalProcessing;

namespace Science.Tests
{
    [TestFixture]
    public class ClusterXmlSerializationTests
    {
        static readonly XmlSerializer Serializer = new XmlSerializer(typeof(Cluster));

        [Test]
        public void NullIsoPatternSerializesAsEmpty()
        {
            var cluster = Ion();
            cluster.IsoPattern = null;

            Assert.That(cluster.GetBytes(null), Is.Empty);
            Assert.That(cluster.XMLisoPattern, Is.Empty);

            var restored = RoundTrip(cluster);
            Assert.That(restored.IsoPattern, Is.Empty);
            Assert.That(restored.MonoMass, Is.EqualTo(cluster.MonoMass).Within(1e-9));
        }

        [Test]
        public void EmptyIsoPatternRoundTrips()
        {
            var cluster = Ion();
            cluster.IsoPattern = new double[0];

            var restored = RoundTrip(cluster);
            Assert.That(restored.IsoPattern, Is.Empty);
            Assert.That(RoundTrip(restored).IsoPattern, Is.Empty);
        }

        [TestCase("<Cluster><Z>1</Z><XMLisoPattern /></Cluster>")]
        [TestCase("<Cluster><Z>1</Z></Cluster>")]
        public void EmptyOrMissingXmlIsoPatternReadsAsEmpty(string xml)
        {
            var restored = Deserialize(xml);
            Assert.That(restored.IsoPattern, Is.Empty);
            Assert.That(restored.XMLisoPattern, Is.Empty);
        }

        [Test]
        public void NullXmlIsoPatternIsTreatedAsEmpty()
        {
            var cluster = Ion();
            cluster.XMLisoPattern = null;
            Assert.That(cluster.IsoPattern, Is.Empty);
            Assert.That(cluster.XMLisoPattern, Is.Empty);
        }

        [Test]
        public void FittedIsoPatternRoundTrips()
        {
            var cluster = Ion();
            cluster.IsoPattern = new[] { 1.0, 0.5, 0.125 };

            Assert.That(RoundTrip(cluster).IsoPattern, Is.EqualTo(cluster.IsoPattern));
        }

        [Test]
        public void SynthesizedClusterHasEmptyIsoPattern()
        {
            var cluster = new DetectedIon { MonoMass = 500.25, MonoMZ = 501.257276, Z = 1 }.ToCluster();
            Assert.That(cluster.IsoPattern, Is.Empty);
            Assert.That(RoundTrip(cluster).IsoPattern, Is.Empty);
        }

        static Cluster Ion()
        {
            var cluster = new Cluster { Z = 1, MonoMZ = 501.257276, Score = 301, Peaks = new ListOfClusterPeak() };
            cluster.Peaks.Add(new ClusterPeak { MZ = 501.257276, Z = 1, Index = 0, IsCorePeak = true, Intensity = 1000 });
            return cluster;
        }

        static Cluster RoundTrip(Cluster cluster)
        {
            using (var writer = new StringWriter())
            {
                Serializer.Serialize(writer, cluster);
                return Deserialize(writer.ToString());
            }
        }

        static Cluster Deserialize(string xml)
        {
            using (var reader = new StringReader(xml))
                return (Cluster)Serializer.Deserialize(reader);
        }
    }
}
