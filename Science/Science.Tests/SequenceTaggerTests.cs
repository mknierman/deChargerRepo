using System.Collections.Generic;
using System.Linq;
using MassSpectrometry;
using NUnit.Framework;
using Science.Proteomics;
using SignalProcessing;

namespace Science.Tests
{
    [TestFixture]
    public class SequenceTaggerTests
    {
        [Test]
        public void FindsGlyAlaTagFromExactResidueDeltas()
        {
            var g = ResidueMassTable.DefaultResidues.First(r => r.Key == "G").Value;
            var a = ResidueMassTable.DefaultResidues.First(r => r.Key == "A").Value;
            const double start = 200.0;

            var ions = new List<Cluster>
            {
                Ion(start),
                Ion(start + g),
                Ion(start + g + a)
            };

            var tags = SequenceTagger.Find(ions, new TagOptions
            {
                MatchTolerancePpm = 5,
                MassLookup = ResidueMassTable.DefaultLookup
            });

            Assert.That(tags, Is.Not.Empty);
            Assert.That(tags.Any(t => t.Sequence == "GA" || t.Sequence == "AG"), Is.True);
        }

        [Test]
        public void InjectedMassTableIsUsedInsteadOfDefaults()
        {
            var lookup = new Dictionary<double, string> { { 50.0, "X" } };
            var ions = new List<Cluster>
            {
                Ion(100),
                Ion(150)
            };

            var tags = SequenceTagger.Find(ions, new TagOptions
            {
                MatchTolerancePpm = 10,
                MassLookup = lookup
            });

            Assert.That(tags.Any(t => t.Sequence.Contains("X")), Is.True);
            Assert.That(tags.Any(t => t.Sequence.Contains("G")), Is.False);
        }

        [Test]
        public void DetectedIonRoundTripsMassAndCharge()
        {
            var cluster = Ion(832.4123);
            cluster.Z = 7;
            cluster.Score = 12.5f;
            cluster.MonoMZ = 119.917;

            var dto = DetectedIon.FromCluster(cluster, 42, "HCD");
            var restored = dto.ToCluster();

            Assert.That(dto.Scan, Is.EqualTo(42));
            Assert.That(dto.Activation, Is.EqualTo("HCD"));
            Assert.That(restored.MonoMass, Is.EqualTo(cluster.MonoMass).Within(1e-6));
            Assert.That(restored.Z, Is.EqualTo(7));
            Assert.That(restored.Score, Is.EqualTo(12.5f));
        }

        static Cluster Ion(double monoMass)
        {
            return new Cluster
            {
                Z = 1,
                MonoMass = monoMass,
                MonoMZ = monoMass + 1.007276,
                Score = 20,
                Intensity = 1000
            };
        }
    }
}
