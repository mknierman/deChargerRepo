//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
//
// you may not use this file except in compliance with the License.
//
// You may obtain a copy of the License at
//
//    http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//-----------------------------------------------------------------------

using Science.Blast;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading;

namespace Science.Proteomics
{
    public sealed class ProteinHit
    {
        public string Accession { get; set; }

        public string Description { get; set; }

        public string Sequence { get; set; }

        public string SequenceId { get; set; }

        public string MatchedTag { get; set; }

        public double ExpectValue { get; set; }

        public double BitScore { get; set; }

        public double PercentIdentity { get; set; }

        public int SubjectStart { get; set; }

        public int SubjectEnd { get; set; }

        public int QueryStart { get; set; }

        public int QueryEnd { get; set; }

        public int AlignmentLength { get; set; }

        public bool IsReverse { get; set; }

        public bool IsBlast { get; set; }

        public int MismatchCount { get; set; }

        public int MismatchRunCount { get; set; }
    }

    sealed class PreparedTag
    {
        public string Original { get; set; }

        public string ExactQuery { get; set; }

        public string BlastQuery { get; set; }

        public bool IsReverse { get; set; }
    }

    /// <summary>
    /// Headless protein lookup: exact I/L-neutral substring match, or BLAST
    /// against a previously indexed FASTA.
    /// </summary>
    public static class ProteinSearch
    {
        public static List<ProteinHit> Search(IEnumerable<string> tags, IList<FastaRecord> fasta, bool useBlast, BlastClient client = null, int minLength = 4, CancellationToken cancellationToken = default(CancellationToken))
        {
            var exact = Exact(tags, fasta, minLength, cancellationToken);
            if (exact.Count > 0 || !useBlast)
                return exact;

            if (client == null)
                client = new BlastClient();
            Index(fasta, client);
            return BlastMatchPolicy.KeepAllowed(Blast(tags, fasta, client, minLength, cancellationToken));
        }

        /// <summary>
        /// Exact protein match first. BLAST runs only when no tag has an exact hit.
        /// </summary>
        public static ProteinHit MatchScan(IEnumerable<string> tags, IList<FastaRecord> fasta, bool useBlast, BlastClient client, int minLength, CancellationToken cancellationToken)
        {
            var exact = Exact(tags, fasta, minLength, cancellationToken);
            var exactHit = TopHit(exact);
            if (exactHit != null)
                return exactHit;
            if (!useBlast)
                return null;
            if (client == null)
                throw new ArgumentNullException("client");
            return BlastMatchPolicy.SelectBest(Blast(tags, fasta, client, minLength, cancellationToken));
        }

        public static void Index(IList<FastaRecord> fasta, BlastClient client)
        {
            if (fasta == null)
                throw new ArgumentNullException("fasta");
            if (client == null)
                throw new ArgumentNullException("client");
            client.CreateDatabase(FastaReader.ToBlastDatabase(fasta));
        }

        public static List<ProteinHit> Exact(IEnumerable<string> tags, IList<FastaRecord> fasta, int minLength = 4, CancellationToken cancellationToken = default(CancellationToken))
        {
            if (fasta == null)
                throw new ArgumentNullException("fasta");

            var results = new List<ProteinHit>();
            foreach (var tag in PrepareTags(tags, minLength))
            {
                cancellationToken.ThrowIfCancellationRequested();
                foreach (var protein in fasta)
                {
                    if (protein == null || string.IsNullOrEmpty(protein.Sequence))
                        continue;
                    var start = protein.ModifiedSequenceforJ.IndexOf(tag.ExactQuery, StringComparison.Ordinal);
                    if (start < 0)
                        continue;
                    results.Add(new ProteinHit
                    {
                        Accession = protein.Accession,
                        Description = protein.Description,
                        Sequence = protein.Sequence,
                        SequenceId = protein.SequenceId,
                        MatchedTag = tag.Original,
                        SubjectStart = start + 1,
                        SubjectEnd = start + tag.ExactQuery.Length,
                        QueryStart = 1,
                        QueryEnd = tag.Original.Length,
                        AlignmentLength = tag.ExactQuery.Length,
                        PercentIdentity = 100,
                        ExpectValue = 0,
                        IsReverse = tag.IsReverse,
                        IsBlast = false,
                        MismatchCount = 0,
                        MismatchRunCount = 0
                    });
                }
            }
            return results;
        }

        public static List<ProteinHit> Blast(IEnumerable<string> tags, IList<FastaRecord> fasta, BlastClient client, int minLength = 4, CancellationToken cancellationToken = default(CancellationToken))
        {
            if (fasta == null)
                throw new ArgumentNullException("fasta");
            if (client == null)
                throw new ArgumentNullException("client");

            cancellationToken.ThrowIfCancellationRequested();

            var prepared = PrepareTags(tags, minLength).ToList();
            if (prepared.Count == 0)
                return new List<ProteinHit>();

            var queryIds = new Dictionary<string, PreparedTag>(StringComparer.OrdinalIgnoreCase);
            var query = new StringBuilder();
            foreach (var tag in prepared)
            {
                var id = Guid.NewGuid().ToString();
                queryIds[id] = tag;
                query.Append('>');
                query.Append(id);
                query.Append('\n');
                query.Append(tag.BlastQuery);
                query.Append('\n');
            }

            var blastHits = client.Query(query);
            var byId = fasta.Where(f => f != null && f.SequenceId != null)
                .GroupBy(f => f.SequenceId, StringComparer.OrdinalIgnoreCase)
                .ToDictionary(g => g.Key, g => g.First(), StringComparer.OrdinalIgnoreCase);

            var results = new List<ProteinHit>();
            foreach (var hit in blastHits)
            {
                cancellationToken.ThrowIfCancellationRequested();
                FastaRecord protein;
                PreparedTag tag;
                if (hit.SubjectSequenceID == null || !byId.TryGetValue(hit.SubjectSequenceID, out protein))
                    continue;
                if (hit.QuerySequenceID == null || !queryIds.TryGetValue(hit.QuerySequenceID, out tag))
                    continue;

                results.Add(new ProteinHit
                {
                    Accession = protein.Accession,
                    Description = protein.Description,
                    Sequence = protein.Sequence,
                    SequenceId = protein.SequenceId,
                    MatchedTag = tag.Original,
                    ExpectValue = hit.Expectvalue,
                    BitScore = hit.BitScore,
                    PercentIdentity = hit.PercentageIdenticalMatch,
                    SubjectStart = hit.SequenceStart,
                    SubjectEnd = hit.SequenceEnd,
                    QueryStart = hit.QueryStart,
                    QueryEnd = hit.QueryEnd,
                    AlignmentLength = hit.AlignmentLength,
                    IsReverse = tag.IsReverse,
                    IsBlast = true,
                    MismatchCount = hit.NumberofMismatches
                });
                BlastMatchPolicy.Measure(results[results.Count - 1]);
            }

            return results;
        }

        public static ProteinHit TopHit(IEnumerable<ProteinHit> hits)
        {
            if (hits == null)
                return null;
            return hits
                .OrderByDescending(h => h.AlignmentLength)
                .ThenBy(h => h.ExpectValue)
                .ThenBy(h => h.IsReverse)
                .ThenByDescending(h => h.MatchedTag != null ? h.MatchedTag.Length : 0)
                .FirstOrDefault();
        }

        public static FindSequenceTags.SequenceTag FindMatchingTag(IEnumerable<FindSequenceTags.SequenceTag> tags, string matched)
        {
            if (tags == null || string.IsNullOrEmpty(matched))
                return null;
            var j = matched.MakeLeucineNeutral();
            FindSequenceTags.SequenceTag found = null;
            foreach (var tag in tags)
            {
                if (tag == null || string.IsNullOrEmpty(tag.Sequence))
                    continue;
                var sequence = tag.Sequence.MakeLeucineNeutral();
                var reverse = tag.ReverseSequence != null ? tag.ReverseSequence.MakeLeucineNeutral() : null;
                if (sequence == j || reverse == j || sequence.Contains(j) || (reverse != null && reverse.Contains(j)))
                {
                    if (found == null || tag.Sequence.Length > found.Sequence.Length)
                        found = tag;
                }
            }
            return found;
        }

        static IEnumerable<PreparedTag> PrepareTags(IEnumerable<string> tags, int minLength)
        {
            if (tags == null)
                yield break;

            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var raw in tags)
            {
                if (string.IsNullOrWhiteSpace(raw))
                    continue;
                var original = raw.Trim();
                if (original.Length < minLength)
                    continue;
                var exact = original.MakeLeucineNeutral();
                var blast = original.MakeBlastNeutral();
                if (seen.Add(exact))
                    yield return new PreparedTag { Original = original, ExactQuery = exact, BlastQuery = blast, IsReverse = false };
                var reverseExact = new string(exact.Reverse().ToArray());
                var reverseBlast = new string(blast.Reverse().ToArray());
                if (reverseExact.Length >= minLength && seen.Add(reverseExact))
                    yield return new PreparedTag { Original = original, ExactQuery = reverseExact, BlastQuery = reverseBlast, IsReverse = true };
            }
        }
    }
}
