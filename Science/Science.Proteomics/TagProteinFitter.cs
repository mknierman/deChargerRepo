//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//-----------------------------------------------------------------------

using System;

namespace Science.Proteomics
{
    /// <summary>
    /// Fits a protein-aligned tag without moving the tag off the observed
    /// fragment masses. Unmatched precursor or end mass is recorded as an
    /// N-terminal and/or C-terminal delta.
    /// </summary>
    public static class TagProteinFitter
    {
        public static PeptideRegion Fit(
            string protein,
            int tagStart,
            int tagEnd,
            double parentMass,
            double ionStart,
            double ionEnd,
            bool reverse,
            double ppm = 10)
        {
            if (string.IsNullOrEmpty(protein) || tagStart < 1 || tagEnd < tagStart || tagEnd > protein.Length)
                return null;
            if (ionEnd <= ionStart || ionStart < 0)
                return null;

            double[] prefix;
            if (!TryPrefix(protein, out prefix))
                return null;

            if (ppm <= 0)
                ppm = 10;

            double nTarget;
            double cTarget;
            if (reverse)
            {
                nTarget = parentMass > 0 ? parentMass - ionEnd - ParentMassMapper.Water : 0;
                cTarget = ionStart;
            }
            else
            {
                nTarget = ionStart;
                cTarget = parentMass > 0 ? parentMass - ionEnd - ParentMassMapper.Water : 0;
            }

            var tagLeft = tagStart - 1;
            var tagRight = tagEnd - 1;
            double nFlank;
            var left = Extend(prefix, tagLeft, -1, nTarget, ppm, out nFlank);
            double cFlank;
            var right = Extend(prefix, tagRight, 1, cTarget, ppm, out cFlank);

            var theoretical = prefix[right + 1] - prefix[left] + ParentMassMapper.Water;
            return new PeptideRegion
            {
                Start = left + 1,
                End = right + 1,
                Sequence = protein.Substring(left, right - left + 1),
                TheoreticalMass = theoretical,
                DeltaMass = parentMass > 0 ? parentMass - theoretical : 0,
                NTermDeltaMass = nTarget - nFlank,
                CTermDeltaMass = cTarget - cFlank
            };
        }

        static int Extend(double[] prefix, int tagEdge, int direction, double target, double ppm, out double flankMass)
        {
            flankMass = 0;
            if (target < 0)
                target = 0;

            var n = prefix.Length - 1;
            var best = tagEdge;
            var limit = target + Tolerance(target, ppm);
            if (direction < 0)
            {
                for (var i = tagEdge - 1; i >= 0; i--)
                {
                    var sum = prefix[tagEdge] - prefix[i];
                    if (sum > limit)
                        break;
                    best = i;
                    flankMass = sum;
                }
            }
            else
            {
                for (var i = tagEdge + 1; i < n; i++)
                {
                    var sum = prefix[i + 1] - prefix[tagEdge + 1];
                    if (sum > limit)
                        break;
                    best = i;
                    flankMass = sum;
                }
            }

            if (direction < 0)
                flankMass = prefix[tagEdge] - prefix[best];
            else
                flankMass = prefix[best + 1] - prefix[tagEdge + 1];
            return best;
        }

        static double Tolerance(double mass, double ppm)
        {
            var fromPpm = Math.Abs(mass) * ppm / 1e6;
            return Math.Max(fromPpm, 0.02);
        }

        static bool TryPrefix(string protein, out double[] prefix)
        {
            var masses = new System.Collections.Generic.Dictionary<char, double>();
            foreach (var residue in ResidueMassTable.DefaultResidues)
            {
                if (residue.Key == null || residue.Key.Length != 1)
                    continue;
                masses[residue.Key[0]] = residue.Value;
            }

            prefix = new double[protein.Length + 1];
            for (var i = 0; i < protein.Length; i++)
            {
                double residue;
                if (!TryResidueMass(masses, protein[i], out residue))
                    return false;
                prefix[i + 1] = prefix[i] + residue;
            }
            return true;
        }

        static bool TryResidueMass(System.Collections.Generic.Dictionary<char, double> masses, char aminoAcid, out double mass)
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
