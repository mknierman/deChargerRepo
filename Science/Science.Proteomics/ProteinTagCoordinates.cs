//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//-----------------------------------------------------------------------

namespace Science.Proteomics
{
    /// <summary>
    /// BLAST+, SQL Blastp, and Auto Scan report subject coordinates as 1-based
    /// inclusive residue numbers. SearchResult.BlastTagStart / BlastTagEnd use
    /// that same convention. Zero means the hit has no BLAST tag window
    /// (typical of exact-match GUI searches).
    /// </summary>
    public static class ProteinTagCoordinates
    {
        public const int Unset = 0;

        public static bool IsSet(int start, int end)
        {
            return start >= 1 && end >= start;
        }

        /// <summary>
        /// Persist a BLAST or SQL subject start. The value is already 1-based.
        /// Negative values are treated as unset.
        /// </summary>
        public static int StoreStart(int oneBasedStart)
        {
            return oneBasedStart < 1 ? Unset : oneBasedStart;
        }

        /// <summary>
        /// Persist a BLAST or SQL subject end. The value is already 1-based inclusive.
        /// </summary>
        public static int StoreEnd(int oneBasedEnd)
        {
            return oneBasedEnd < 1 ? Unset : oneBasedEnd;
        }

        /// <summary>
        /// Convert a 1-based inclusive tag window into a 0-based start and
        /// exclusive end suitable for String.Substring. The end is clamped to
        /// the protein length, matching SearchResult.MapTagToProtein.
        /// </summary>
        public static bool TryGetSlice(
            string protein,
            int oneBasedStart,
            int oneBasedEnd,
            out int zeroBasedStart,
            out int exclusiveEnd,
            out string tagSequence)
        {
            zeroBasedStart = 0;
            exclusiveEnd = 0;
            tagSequence = null;

            if (string.IsNullOrEmpty(protein) || !IsSet(oneBasedStart, oneBasedEnd))
                return false;
            if (oneBasedStart > protein.Length)
                return false;

            zeroBasedStart = oneBasedStart - 1;
            exclusiveEnd = oneBasedEnd > protein.Length ? protein.Length : oneBasedEnd;
            if (exclusiveEnd <= zeroBasedStart)
                return false;

            tagSequence = protein.Substring(zeroBasedStart, exclusiveEnd - zeroBasedStart);
            return true;
        }
    }
}
