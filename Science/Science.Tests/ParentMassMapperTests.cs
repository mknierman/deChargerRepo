using NUnit.Framework;
using Science.Proteomics;

namespace Science.Tests
{
    [TestFixture]
    public class ParentMassMapperTests
    {
        [Test]
        public void FindsSubsequenceContainingTagThatMatchesParentMass()
        {
            const string protein = "XXXGAKYYY";
            var g = ResidueMass( "G");
            var a = ResidueMass("A");
            var k = ResidueMass("K");
            var parentMass = g + a + k + ParentMassMapper.Water;

            var region = ParentMassMapper.Find(protein, 4, 5, parentMass);

            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo("GAK"));
            Assert.That(region.Start, Is.EqualTo(4));
            Assert.That(region.End, Is.EqualTo(6));
            Assert.That(region.DeltaMass, Is.EqualTo(0).Within(0.001));
        }

        [Test]
        public void ExpandsAroundTagToMatchLongerPeptide()
        {
            const string protein = "XXPEPTIDEKXX";
            var parentMass = PeptideMass("PEPTIDEK");

            var region = ParentMassMapper.Find(protein, 5, 7, parentMass);

            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo("PEPTIDEK"));
            Assert.That(region.Start, Is.EqualTo(3));
            Assert.That(region.End, Is.EqualTo(10));
            Assert.That(region.DeltaMass, Is.EqualTo(0).Within(0.001));
        }

        [Test]
        public void ApplyFillsHitCoveredSequence()
        {
            var hit = new AutoScanHit
            {
                Sequence = "XXGAKYY",
                SubjectStart = 3,
                SubjectEnd = 4,
                ParentMass = PeptideMass("GAK")
            };

            ParentMassMapper.Apply(hit);

            Assert.That(hit.CoveredSequence, Is.EqualTo("GAK"));
            Assert.That(hit.PeptideStart, Is.EqualTo(3));
            Assert.That(hit.PeptideEnd, Is.EqualTo(5));
        }

        [Test]
        public void ReturnsNullWhenParentMassIsMissing()
        {
            Assert.That(ParentMassMapper.Find("GAK", 1, 2, 0), Is.Null);
        }

        [Test]
        public void IonMassesKeepTagAtCTerminusWhenSeveralWindowsMatchParentMass()
        {
            const string protein = "AAAKAAA";
            var a = ResidueMass("A");
            var k = ResidueMass("K");
            var parentMass = 2 * a + k + ParentMassMapper.Water;
            var ionStart = 0.0;
            var ionEnd = k;

            var region = ParentMassMapper.Find(protein, 4, 4, parentMass, 10, ionStart, ionEnd, false);

            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo("KAA"));
            Assert.That(region.Start, Is.EqualTo(4));
            Assert.That(region.End, Is.EqualTo(6));
        }

        [Test]
        public void IonMassesKeepTagAtNTerminusWhenSeveralWindowsMatchParentMass()
        {
            const string protein = "AAAKAAA";
            var a = ResidueMass("A");
            var k = ResidueMass("K");
            var parentMass = 2 * a + k + ParentMassMapper.Water;
            var ionStart = 2 * a;
            var ionEnd = 2 * a + k;

            var region = ParentMassMapper.Find(protein, 4, 4, parentMass, 10, ionStart, ionEnd, false);

            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo("AAK"));
            Assert.That(region.Start, Is.EqualTo(2));
            Assert.That(region.End, Is.EqualTo(4));
        }

        [Test]
        public void ReverseTagUsesIonMassesFromTheCTerminus()
        {
            const string protein = "XXPEPTIDEKXX";
            var parentMass = PeptideMass("PEPTIDEK");
            var ionStart = ResidueSum("DEK");
            var ionEnd = ResidueSum("PTIDEK");

            var region = ParentMassMapper.Find(protein, 5, 7, parentMass, 10, ionStart, ionEnd, true);

            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo("PEPTIDEK"));
            Assert.That(region.Start, Is.EqualTo(3));
            Assert.That(region.End, Is.EqualTo(10));
        }

        [Test]
        public void FindMatchingTagUsesExperimentalSequenceNotLeucineNeutralQuery()
        {
            var experimental = new FindSequenceTags.SequenceTag { RawSequence = "ILAAA" };
            var found = ProteinSearch.FindMatchingTag(new[] { experimental }, "ILAAA".MakeLeucineNeutral());
            Assert.That(found, Is.Not.Null);
            Assert.That(found.Sequence, Is.EqualTo("ILAAA"));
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
