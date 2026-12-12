using System.Linq;
using NUnit.Framework;
using Science.Chemistry;

namespace Science.Tests
{
    [TestFixture]
    public class MoleculeFormulaTests
    {
        [Test]
        public void ParsesUnimodStyleFormula()
        {
            var molecule = new Molecule("C(80) H(112) N(16) O(16)");

            Assert.That(molecule[new Atom("C")], Is.EqualTo(80));
            Assert.That(molecule[new Atom("H")], Is.EqualTo(112));
            Assert.That(molecule[new Atom("N")], Is.EqualTo(16));
            Assert.That(molecule[new Atom("O")], Is.EqualTo(16));
            Assert.That(molecule.ElementalComposition.Count(), Is.EqualTo(4));
        }

        [Test]
        public void OmitsCountForSingleAtomsInFormula()
        {
            var molecule = new Molecule("C(3) H(2) O N");

            Assert.That(molecule.Formula, Does.Contain("C(3)"));
            Assert.That(molecule.Formula, Does.Contain("H(2)"));
            Assert.That(molecule[new Atom("O")], Is.EqualTo(1));
            Assert.That(molecule[new Atom("N")], Is.EqualTo(1));
        }

        [Test]
        public void CarbonHasIsotopesFromMassValues()
        {
            var carbon = new Atom("C");

            Assert.That(carbon.Isotopes, Is.Not.Empty);
            Assert.That(carbon.Isotopes[0].Mass, Is.EqualTo(12.0).Within(0.001));
            Assert.That(MassValuesModel.Instance.AtomIsotopes, Is.Not.Empty);
        }
    }
}
