using System.IO;
using System.Linq;
using NUnit.Framework;
using Science.Proteomics;

namespace Science.Tests
{
    [TestFixture]
    public class ProteinSearchTests
    {
        [Test]
        public void FastaReaderParsesAccessionDescriptionAndSequence()
        {
            var fasta = FastaReader.Parse(new StringReader(">sp|P12345|TEST_HUMAN Test protein OS=Homo sapiens\nMPEPTIDEK\n>tr|Q9|OTHER Other\nAAAILAAA\n"));

            Assert.That(fasta.Count, Is.EqualTo(2));
            Assert.That(fasta[0].Accession, Is.EqualTo("sp|P12345|TEST_HUMAN"));
            Assert.That(fasta[0].Description, Does.Contain("Test protein"));
            Assert.That(fasta[0].Sequence, Is.EqualTo("MPEPTIDEK"));
            Assert.That(fasta[0].SequenceId, Is.Not.Null.And.Not.Empty);
            Assert.That(fasta[1].Sequence, Is.EqualTo("AAAILAAA"));
        }

        [Test]
        public void ExactSearchFindsLeucineNeutralSubstringAndReverse()
        {
            var fasta = FastaReader.Parse(new StringReader(">P1 Demo\nMPEPTIDEKAAAILAAA\n"));

            var peptide = ProteinSearch.Exact(new[] { "PEPTIDE" }, fasta, 4);
            Assert.That(peptide.Any(h => h.Accession == "P1"), Is.True);
            Assert.That(peptide[0].MatchedTag, Is.EqualTo("PEPTIDE"));

            var isoleucine = ProteinSearch.Exact(new[] { "ILAAA" }, fasta, 4);
            Assert.That(isoleucine, Is.Not.Empty);
            Assert.That(isoleucine.Any(h => h.SubjectStart == 13), Is.True);
            Assert.That(isoleucine.Any(h => h.MatchedTag == "ILAAA" && !h.IsReverse), Is.True);

            var reverse = ProteinSearch.Exact(new[] { "EDITPEP" }, fasta, 4);
            Assert.That(reverse, Is.Not.Empty);
        }

        [Test]
        public void ExactSearchIgnoresShortTags()
        {
            var fasta = FastaReader.Parse(new StringReader(">P1 Demo\nMPEPTIDEK\n"));
            var hits = ProteinSearch.Exact(new[] { "PE" }, fasta, 4);
            Assert.That(hits, Is.Empty);
        }

        [Test]
        public void ToBlastDatabaseUsesSequenceIds()
        {
            var fasta = FastaReader.Parse(new StringReader(">P1 Demo\nACDE\n"));
            var db = FastaReader.ToBlastDatabase(fasta).ToString();
            Assert.That(db, Does.Contain(">" + fasta[0].SequenceId));
            Assert.That(db, Does.Contain("ACDE"));
        }

        [Test]
        public void ToBlastDatabaseConvertsIsoleucineToLeucine()
        {
            var fasta = FastaReader.Parse(new StringReader(">P1 Demo\nAILK\n"));
            var db = FastaReader.ToBlastDatabase(fasta).ToString();
            Assert.That(db, Does.Contain("ALLK"));
            Assert.That(db, Does.Not.Contain("AILK"));
            Assert.That(db, Does.Not.Contain("J"));
        }

        [Test]
        public void TopHitPrefersLongerAlignmentThenLowerExpect()
        {
            var top = ProteinSearch.TopHit(new[]
            {
                new ProteinHit { Accession = "short", AlignmentLength = 4, ExpectValue = 0.1, MatchedTag = "AAAA" },
                new ProteinHit { Accession = "long", AlignmentLength = 8, ExpectValue = 2.0, MatchedTag = "AAAAAAAA" },
                new ProteinHit { Accession = "long-better", AlignmentLength = 8, ExpectValue = 0.01, MatchedTag = "AAAAAAAA" }
            });

            Assert.That(top.Accession, Is.EqualTo("long-better"));
        }
    }
}
