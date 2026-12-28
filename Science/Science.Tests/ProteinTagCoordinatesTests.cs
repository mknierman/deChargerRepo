using System.IO;
using System.Linq;
using NUnit.Framework;
using Science.Proteomics;

namespace Science.Tests
{
    [TestFixture]
    public class ProteinTagCoordinatesTests
    {
        const string Protein = "XXXGAKYYY";
        const string Tag = "GAK";
        const int OneBasedStart = 4;
        const int OneBasedEnd = 6;

        [Test]
        public void GuiLocalFastaBlastStoresSequenceStartAsOneBased()
        {
            // PerformLocalSearch copies BLAST+ SequenceStart/SequenceEnd unchanged.
            AssertMappedHit(
                ProteinTagCoordinates.StoreStart(OneBasedStart),
                ProteinTagCoordinates.StoreEnd(OneBasedEnd));
        }

        [Test]
        public void GuiProteinsTabFastaBlastStoresSequenceStartAsOneBased()
        {
            // SearchforSequenceUsingDatabase FASTA BLAST used to store SequenceStart - 1.
            AssertMappedHit(
                ProteinTagCoordinates.StoreStart(OneBasedStart),
                ProteinTagCoordinates.StoreEnd(OneBasedEnd));
        }

        [Test]
        public void GuiDatabaseServerBlastStoresSqlTagStartAsOneBased()
        {
            // SearchDatabaseServer copies SQL tagStart/tagEnd unchanged.
            AssertMappedHit(
                ProteinTagCoordinates.StoreStart(OneBasedStart),
                ProteinTagCoordinates.StoreEnd(OneBasedEnd));
        }

        [Test]
        public void GuiProteinsTabDatabaseBlastStoresSqlTagStartAsOneBased()
        {
            // SearchforSequenceUsingDatabase SQL BLAST used to store tagStart - 1.
            AssertMappedHit(
                ProteinTagCoordinates.StoreStart(OneBasedStart),
                ProteinTagCoordinates.StoreEnd(OneBasedEnd));
        }

        [Test]
        public void AutoScanBlastHitMapsSubjectCoordinates()
        {
            var hit = new ProteinHit
            {
                Sequence = Protein,
                MatchedTag = Tag,
                SubjectStart = OneBasedStart,
                SubjectEnd = OneBasedEnd,
                QueryStart = 1,
                QueryEnd = Tag.Length
            };

            AssertMappedHit(
                ProteinTagCoordinates.StoreStart(hit.SubjectStart),
                ProteinTagCoordinates.StoreEnd(hit.SubjectEnd));
        }

        [Test]
        public void AutoScanExactHitMapsOneBasedSubjectStart()
        {
            var fasta = FastaReader.Parse(new StringReader(">P1 Demo\n" + Protein + "\n"));
            var hits = ProteinSearch.Exact(new[] { Tag }, fasta, 3);

            Assert.That(hits, Is.Not.Empty);
            Assert.That(hits[0].SubjectStart, Is.EqualTo(OneBasedStart));
            Assert.That(hits[0].SubjectEnd, Is.EqualTo(OneBasedEnd));
            AssertMappedHit(
                ProteinTagCoordinates.StoreStart(hits[0].SubjectStart),
                ProteinTagCoordinates.StoreEnd(hits[0].SubjectEnd));
        }

        [Test]
        public void GuiExactMatchLeavesBlastWindowUnsetAndStillLocatesTag()
        {
            // Local and database exact-match GUI paths leave BlastTagStart at 0.
            Assert.That(ProteinTagCoordinates.IsSet(0, 0), Is.False);

            int zeroBasedStart;
            int exclusiveEnd;
            string slice;
            Assert.That(
                ProteinTagCoordinates.TryGetSlice(Protein, 0, 0, out zeroBasedStart, out exclusiveEnd, out slice),
                Is.False);

            var index = Protein.IndexOf(Tag);
            Assert.That(index + 1, Is.EqualTo(OneBasedStart));
            AssertMappedHit(index + 1, index + Tag.Length);
        }

        [Test]
        public void TagAtProteinStartIsSkippedWhenStartIsStoredZeroBased()
        {
            const string protein = "GAKYYY";
            int zeroBasedStart;
            int exclusiveEnd;
            string slice;

            Assert.That(
                ProteinTagCoordinates.TryGetSlice(protein, 0, 3, out zeroBasedStart, out exclusiveEnd, out slice),
                Is.False);
            Assert.That(ParentMassMapper.Find(protein, 0, 3, PeptideMass(Tag)), Is.Null);

            Assert.That(
                ProteinTagCoordinates.TryGetSlice(protein, 1, 3, out zeroBasedStart, out exclusiveEnd, out slice),
                Is.True);
            Assert.That(slice, Is.EqualTo(Tag));
            Assert.That(zeroBasedStart, Is.EqualTo(0));
            Assert.That(exclusiveEnd, Is.EqualTo(3));
        }

        [Test]
        public void ZeroBasedStartShiftsTheMappedTagOneResidueLeft()
        {
            int zeroBasedStart;
            int exclusiveEnd;
            string slice;

            Assert.That(
                ProteinTagCoordinates.TryGetSlice(Protein, OneBasedStart - 1, OneBasedEnd, out zeroBasedStart, out exclusiveEnd, out slice),
                Is.True);
            Assert.That(slice, Is.EqualTo("XGAK"));
            Assert.That(slice, Is.Not.EqualTo(Tag));

            AssertMappedHit(OneBasedStart, OneBasedEnd);
        }

        [Test]
        public void ParentMassMapperExpandsOneBasedTagToMatchingPeptide()
        {
            var region = ParentMassMapper.Find(Protein, OneBasedStart, OneBasedEnd, PeptideMass(Tag));

            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo(Tag));
            Assert.That(region.Start, Is.EqualTo(OneBasedStart));
            Assert.That(region.End, Is.EqualTo(OneBasedEnd));
        }

        static void AssertMappedHit(int blastTagStart, int blastTagEnd)
        {
            int zeroBasedStart;
            int exclusiveEnd;
            string slice;
            Assert.That(
                ProteinTagCoordinates.TryGetSlice(Protein, blastTagStart, blastTagEnd, out zeroBasedStart, out exclusiveEnd, out slice),
                Is.True);
            Assert.That(blastTagStart, Is.EqualTo(OneBasedStart));
            Assert.That(blastTagEnd, Is.EqualTo(OneBasedEnd));
            Assert.That(zeroBasedStart, Is.EqualTo(OneBasedStart - 1));
            Assert.That(exclusiveEnd, Is.EqualTo(OneBasedEnd));
            Assert.That(slice, Is.EqualTo(Tag));
            Assert.That(Protein.Substring(blastTagStart - 1, blastTagEnd - blastTagStart + 1), Is.EqualTo(Tag));

            var region = ParentMassMapper.Find(Protein, blastTagStart, blastTagEnd, PeptideMass(Tag));
            Assert.That(region, Is.Not.Null);
            Assert.That(region.Sequence, Is.EqualTo(Tag));
            Assert.That(region.Start, Is.EqualTo(OneBasedStart));
            Assert.That(region.End, Is.EqualTo(OneBasedEnd));
        }

        static double PeptideMass(string peptide)
        {
            double mass = ParentMassMapper.Water;
            foreach (var residue in peptide)
            {
                var found = ResidueMassTable.DefaultResidues.First(pair => pair.Key == residue.ToString());
                mass += found.Value;
            }
            return mass;
        }
    }
}
