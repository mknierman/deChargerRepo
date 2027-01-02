//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//-----------------------------------------------------------------------

using MassSpectrometry;
using System;
using System.Collections.Generic;

namespace Science.Proteomics
{
    public sealed class PeptideRegion
    {
        public int Start { get; set; }

        public int End { get; set; }

        public string Sequence { get; set; }

        public double TheoreticalMass { get; set; }

        public double DeltaMass { get; set; }

        public double NTermDeltaMass { get; set; }

        public double CTermDeltaMass { get; set; }
    }

    /// <summary>
    /// Map a parent mass onto a protein around an anchored sequence tag.
    /// When fragment-ion start/end masses from the tag are available, the tag
    /// stays at that mass position and only the N- and C-terminal gaps are filled.
    /// </summary>
    public static class ParentMassMapper
    {
        public const double Water = 18.01002;

        public static PeptideRegion Find(string protein, int tagStart, int tagEnd, double parentMass, double ppm = 10)
        {
            return Find(protein, tagStart, tagEnd, parentMass, ppm, 0, 0, false);
        }

        public static PeptideRegion Find(
            string protein,
            int tagStart,
            int tagEnd,
            double parentMass,
            double ppm,
            double ionStart,
            double ionEnd,
            bool reverse,
            Activation activation = Activation.Unknown)
        {
            if (string.IsNullOrEmpty(protein) || tagStart < 1 || tagEnd < tagStart || tagEnd > protein.Length || parentMass <= 0)
                return null;

            double[] prefix;
            int[] unknown;
            if (!TryPrefix(protein, out prefix, out unknown))
                return null;

            if (ionEnd > ionStart && ionStart >= 0)
            {
                var fitted = TagProteinFitter.Fit(protein, tagStart, tagEnd, parentMass, ionStart, ionEnd, reverse, ppm, activation);
                if (fitted != null)
                    return fitted;
                var shift = TagProteinFitter.IonShift(activation, reverse);
                return ExtendFromIons(protein, prefix, unknown, tagStart, tagEnd, parentMass, ppm, ionStart - shift, ionEnd - shift, reverse);
            }

            return SearchByParentMass(protein, prefix, unknown, tagStart, tagEnd, parentMass, ppm);
        }

        public static void Apply(AutoScanHit hit, double ppm = 10)
        {
            if (hit == null || string.IsNullOrEmpty(hit.Sequence) || !hit.ParentMass.HasValue || hit.ParentMass.Value <= 0)
                return;

            double ionStart;
            double ionEnd;
            var hasIons = TryGetIonRange(ProteinSearch.FindMatchingTag(hit.Tags, hit.Tag), out ionStart, out ionEnd);
            var activation = ActivationParser.Parse(hit.Activation);
            PeptideRegion region = null;
            if (hasIons)
                region = TagProteinFitter.Fit(hit.Sequence, hit.SubjectStart, hit.SubjectEnd, hit.ParentMass.Value, ionStart, ionEnd, hit.IsReverse, ppm, activation);
            if (region == null)
                region = Find(hit.Sequence, hit.SubjectStart, hit.SubjectEnd, hit.ParentMass.Value, ppm, ionStart, ionEnd, hit.IsReverse, activation);
            if (region == null)
                return;
            hit.CoveredSequence = region.Sequence;
            hit.PeptideStart = region.Start;
            hit.PeptideEnd = region.End;
            hit.DeltaMass = region.DeltaMass;
            hit.NTermDeltaMass = region.NTermDeltaMass;
            hit.CTermDeltaMass = region.CTermDeltaMass;
        }

        public static bool TryGetIonRange(FindSequenceTags.SequenceTag tag, out double ionStart, out double ionEnd)
        {
            ionStart = 0;
            ionEnd = 0;
            if (tag == null)
                return false;

            if (tag.IndividualAAs != null && tag.IndividualAAs.Count > 0)
            {
                ionStart = double.MaxValue;
                ionEnd = double.MinValue;
                foreach (var aa in tag.IndividualAAs)
                {
                    if (aa == null)
                        continue;
                    var lo = Math.Min(aa.Start, aa.End);
                    var hi = Math.Max(aa.Start, aa.End);
                    if (lo < ionStart)
                        ionStart = lo;
                    if (hi > ionEnd)
                        ionEnd = hi;
                }
                return ionEnd > ionStart && ionStart >= 0;
            }

            if (tag.Start > 0 && tag.End > tag.Start)
            {
                ionStart = tag.Start;
                ionEnd = tag.End;
                return true;
            }

            return false;
        }

        static PeptideRegion ExtendFromIons(
            string protein,
            double[] prefix,
            int[] unknown,
            int tagStart,
            int tagEnd,
            double parentMass,
            double ppm,
            double ionStart,
            double ionEnd,
            bool reverse)
        {
            if (ppm <= 0)
                ppm = 10;

            double nTarget;
            double cTarget;
            if (reverse)
            {
                nTarget = parentMass - ionEnd - Water;
                cTarget = ionStart;
            }
            else
            {
                nTarget = ionStart;
                cTarget = parentMass - ionEnd - Water;
            }

            var tagLeft = tagStart - 1;
            var tagRight = tagEnd - 1;
            var left = Extend(prefix, unknown, tagLeft, -1, nTarget);
            var right = Extend(prefix, unknown, tagRight, 1, cTarget);
            return Region(protein, prefix, left, right, parentMass);
        }

        static int Extend(double[] prefix, int[] unknown, int tagEdge, int direction, double target)
        {
            if (target < 0)
                target = 0;

            var n = prefix.Length - 1;
            var bestIndex = tagEdge;
            var bestAbs = Math.Abs(target);
            if (direction < 0)
            {
                for (var i = tagEdge - 1; i >= 0; i--)
                {
                    if (unknown[tagEdge] - unknown[i] > 0)
                        break;
                    var sum = prefix[tagEdge] - prefix[i];
                    var abs = Math.Abs(sum - target);
                    if (abs < bestAbs)
                    {
                        bestAbs = abs;
                        bestIndex = i;
                    }
                    if (sum > target && abs > bestAbs)
                        break;
                }
            }
            else
            {
                for (var i = tagEdge + 1; i < n; i++)
                {
                    if (unknown[i + 1] - unknown[tagEdge + 1] > 0)
                        break;
                    var sum = prefix[i + 1] - prefix[tagEdge + 1];
                    var abs = Math.Abs(sum - target);
                    if (abs < bestAbs)
                    {
                        bestAbs = abs;
                        bestIndex = i;
                    }
                    if (sum > target && abs > bestAbs)
                        break;
                }
            }

            return bestIndex;
        }

        static PeptideRegion SearchByParentMass(
            string protein,
            double[] prefix,
            int[] unknown,
            int tagStart,
            int tagEnd,
            double parentMass,
            double ppm)
        {
            var n = protein.Length;
            var tagLeft = tagStart - 1;
            var tagRight = tagEnd - 1;
            var maxLen = (int)Math.Ceiling((parentMass - Water) / 50.0) + 8;
            if (maxLen < tagEnd - tagStart + 1)
                maxLen = tagEnd - tagStart + 1;
            maxLen = Math.Min(n, maxLen);

            if (ppm <= 0)
                ppm = 10;

            PeptideRegion best = null;
            var bestAbs = double.MaxValue;
            var leftMin = Math.Max(0, tagRight + 1 - maxLen);
            var rightMax = Math.Min(n - 1, tagLeft + maxLen - 1);

            for (var left = leftMin; left <= tagLeft; left++)
            {
                for (var right = tagRight; right <= rightMax; right++)
                {
                    if (right - left + 1 > maxLen)
                        continue;
                    if (unknown[right + 1] - unknown[left] > 0)
                        continue;
                    var theoretical = prefix[right + 1] - prefix[left] + Water;
                    var abs = Math.Abs(theoretical - parentMass);
                    if (abs >= bestAbs)
                        continue;
                    bestAbs = abs;
                    best = Region(protein, prefix, left, right, parentMass);
                }
            }

            return best;
        }

        static PeptideRegion Region(string protein, double[] prefix, int left, int right, double parentMass)
        {
            if (left < 0 || right < left || right >= protein.Length)
                return null;
            var theoretical = prefix[right + 1] - prefix[left] + Water;
            return new PeptideRegion
            {
                Start = left + 1,
                End = right + 1,
                Sequence = protein.Substring(left, right - left + 1),
                TheoreticalMass = theoretical,
                DeltaMass = parentMass - theoretical
            };
        }

        static bool TryPrefix(string protein, out double[] prefix, out int[] unknown)
        {
            var masses = ResidueMasses();
            var n = protein.Length;
            prefix = new double[n + 1];
            unknown = new int[n + 1];
            for (var i = 0; i < n; i++)
            {
                double residue;
                if (TryResidueMass(masses, protein[i], out residue))
                {
                    prefix[i + 1] = prefix[i] + residue;
                    unknown[i + 1] = unknown[i];
                }
                else
                {
                    prefix[i + 1] = prefix[i];
                    unknown[i + 1] = unknown[i] + 1;
                }
            }
            return true;
        }

        static Dictionary<char, double> ResidueMasses()
        {
            var masses = new Dictionary<char, double>();
            foreach (var residue in ResidueMassTable.DefaultResidues)
            {
                if (residue.Key == null || residue.Key.Length != 1)
                    continue;
                masses[residue.Key[0]] = residue.Value;
            }
            return masses;
        }

        static bool TryResidueMass(Dictionary<char, double> masses, char aminoAcid, out double mass)
        {
            if (aminoAcid == 'I' || aminoAcid == 'J')
                aminoAcid = 'L';
            if (masses.TryGetValue(aminoAcid, out mass))
                return true;
            var upper = char.ToUpperInvariant(aminoAcid);
            if (upper == 'I' || upper == 'J')
                upper = 'L';
            return masses.TryGetValue(upper, out mass);
        }
    }
}
