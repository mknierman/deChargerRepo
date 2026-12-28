using System;
using MassSpectrometry;
using NUnit.Framework;

namespace Science.Tests
{
    [TestFixture]
    public class ActivationTests
    {
        [TestCase("CID", Activation.Cid)]
        [TestCase("cad", Activation.Cid)]
        [TestCase("HCD", Activation.Hcd)]
        [TestCase("ETD", Activation.Etd)]
        [TestCase("ECD", Activation.Ecd)]
        [TestCase("UVPD", Activation.Uvpd)]
        [TestCase("uv-pd", Activation.Uvpd)]
        [TestCase("electron capture dissociation", Activation.Ecd)]
        [TestCase("electron transfer dissociation", Activation.Etd)]
        [TestCase("beam-type collision-induced dissociation", Activation.Hcd)]
        [TestCase("collision-induced dissociation", Activation.Cid)]
        public void ParsesKnownActivations(string text, Activation expected)
        {
            Activation parsed;
            Assert.That(ActivationParser.TryParse(text, out parsed), Is.True);
            Assert.That(parsed, Is.EqualTo(expected));
        }

        [Test]
        public void UnknownAndEmptyDoNotParse()
        {
            Activation parsed;
            Assert.That(ActivationParser.TryParse(" ", out parsed), Is.False);
            Assert.That(parsed, Is.EqualTo(Activation.Unknown));
            Assert.That(ActivationParser.Parse("PQD"), Is.EqualTo(Activation.Unknown));
        }

        [Test]
        public void CidAndHcdCanMerge()
        {
            Assert.That(ActivationParser.CanMerge(Activation.Cid, Activation.Hcd), Is.True);
            Assert.That("CID".CanMergeActivations("HCD"), Is.True);
            Assert.That("HCD".CanMergeActivations("CID"), Is.True);
            Assert.That("CID".CanMergeActivations("CID"), Is.True);
        }

        [Test]
        public void EtdDoesNotMergeWithHcd()
        {
            Assert.That("ETD".CanMergeActivations("HCD"), Is.False);
            Assert.That(ActivationParser.CanMerge(Activation.Etd, Activation.Ecd), Is.False);
            Assert.That(ActivationParser.CanMerge(Activation.Uvpd, Activation.Cid), Is.False);
        }

        [Test]
        public void MissingActivationDoesNotMerge()
        {
            Assert.That("".CanMergeActivations("CID"), Is.False);
            Assert.That("CID".CanMergeActivations("   "), Is.False);
        }

        [Test]
        public void MultiActivationThrows()
        {
            Assert.Throws<Exception>(() => "CID".CanMergeActivations("HCD,ETD"));
        }
    }
}
