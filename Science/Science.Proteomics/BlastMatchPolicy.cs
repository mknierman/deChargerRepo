//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//-----------------------------------------------------------------------

using System;
using System.Collections.Generic;
using System.Linq;

namespace Science.Proteomics
{
    /// <summary>
    /// Conservative BLAST acceptance: mismatch count is capped by aligned
    /// length, and adjacent errors rank ahead of scattered errors.
    /// </summary>
    public static class BlastMatchPolicy
    {
        public static int MaxAllowedMismatches(int alignedLength)
        {
            if (alignedLength < 6)
                return 1;
            if (alignedLength < 12)
                return 2;
            if (alignedLength < 24)
                return 3;
            return 4;
        }

        public static void Measure(ProteinHit hit)
        {
            if (hit == null)
                return;

            var tag = hit.MatchedTag ?? string.Empty;
            if (hit.IsReverse && tag.Length > 0)
                tag = new string(tag.Reverse().ToArray());
            var query = Slice(tag, hit.QueryStart, hit.QueryEnd);
            if (string.IsNullOrEmpty(query))
                query = tag;
            var subject = Slice(hit.Sequence, hit.SubjectStart, hit.SubjectEnd);

            var positions = new List<int>();
            var compared = Math.Min(query.Length, subject.Length);
            for (var i = 0; i < compared; i++)
            {
                if (!SameResidue(query[i], subject[i]))
                    positions.Add(i);
            }

            var lengthGap = Math.Abs(query.Length - subject.Length);
            var measured = positions.Count + lengthGap;
            if (hit.MismatchCount < measured)
                hit.MismatchCount = measured;
            if (hit.AlignmentLength <= 0)
                hit.AlignmentLength = Math.Max(query.Length, subject.Length);

            hit.MismatchRunCount = CountRuns(positions);
            if (lengthGap > 0 && hit.MismatchRunCount == 0)
                hit.MismatchRunCount = 1;
            else if (lengthGap > 0)
                hit.MismatchRunCount++;
        }

        public static bool IsAllowed(ProteinHit hit)
        {
            if (hit == null)
                return false;
            Measure(hit);
            var length = hit.AlignmentLength > 0 ? hit.AlignmentLength : 0;
            return hit.MismatchCount <= MaxAllowedMismatches(length);
        }

        public static List<ProteinHit> KeepAllowed(IEnumerable<ProteinHit> hits)
        {
            var kept = new List<ProteinHit>();
            if (hits == null)
                return kept;
            foreach (var hit in hits)
            {
                if (IsAllowed(hit))
                    kept.Add(hit);
            }
            return kept;
        }

        public static ProteinHit SelectBest(IEnumerable<ProteinHit> hits)
        {
            var allowed = KeepAllowed(hits);
            if (allowed.Count == 0)
                return null;

            return allowed
                .OrderBy(h => h.MismatchRunCount)
                .ThenBy(h => h.MismatchCount)
                .ThenByDescending(h => h.AlignmentLength)
                .ThenBy(h => h.ExpectValue)
                .ThenBy(h => h.IsReverse)
                .First();
        }

        static int CountRuns(List<int> positions)
        {
            if (positions == null || positions.Count == 0)
                return 0;
            var runs = 1;
            for (var i = 1; i < positions.Count; i++)
            {
                if (positions[i] != positions[i - 1] + 1)
                    runs++;
            }
            return runs;
        }

        static string Slice(string sequence, int start, int end)
        {
            if (string.IsNullOrEmpty(sequence) || start < 1 || end < start)
                return sequence ?? string.Empty;
            var from = start - 1;
            if (from >= sequence.Length)
                return string.Empty;
            var length = Math.Min(sequence.Length, end) - from;
            if (length <= 0)
                return string.Empty;
            return sequence.Substring(from, length);
        }

        static bool SameResidue(char left, char right)
        {
            return Normalize(left) == Normalize(right);
        }

        static char Normalize(char residue)
        {
            var upper = char.ToUpperInvariant(residue);
            if (upper == 'I' || upper == 'J')
                return 'L';
            return upper;
        }
    }
}
