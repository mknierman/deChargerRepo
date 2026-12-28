//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//-----------------------------------------------------------------------

using System.Collections.Generic;
using System.Linq;

namespace Science.Proteomics
{
    /// <summary>
    /// Keeps tags at or above the minimum length and orders them by score.
    /// Lower Score is the better mass-delta fit.
    /// </summary>
    public static class TagSelector
    {
        public static List<FindSequenceTags.SequenceTag> Select(IEnumerable<FindSequenceTags.SequenceTag> tags, int minTagLength)
        {
            if (minTagLength < 1)
                minTagLength = 1;
            if (tags == null)
                return new List<FindSequenceTags.SequenceTag>();

            return tags
                .Where(tag => tag != null && !string.IsNullOrEmpty(tag.Sequence) && tag.Sequence.Length >= minTagLength)
                .OrderBy(tag => tag.Score)
                .ThenByDescending(tag => tag.Sequence.Length)
                .ToList();
        }

        public static List<string> SearchSequences(IEnumerable<FindSequenceTags.SequenceTag> tags, int minTagLength)
        {
            var sequences = new List<string>();
            var seen = new HashSet<string>();
            foreach (var tag in Select(tags, minTagLength))
            {
                if (seen.Add(tag.Sequence))
                    sequences.Add(tag.Sequence);
                if (!string.IsNullOrEmpty(tag.ReverseSequence) && seen.Add(tag.ReverseSequence))
                    sequences.Add(tag.ReverseSequence);
            }
            return sequences;
        }
    }
}
