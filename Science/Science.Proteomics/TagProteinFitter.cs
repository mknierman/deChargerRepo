//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//-----------------------------------------------------------------------

using MassSpectrometry;
using System;

namespace Science.Proteomics
{
    /// <summary>
    /// Fits a protein-aligned tag without moving the tag off the observed
    /// fragment masses. N- and C-terminal extension is chosen so the peptide
    /// neutral mass matches the precursor, with leftover mass recorded as
    /// N-terminal and/or C-terminal delta.
    /// </summary>
    public static class TagProteinFitter
    {
        const double Ammonia = 17.026549;
        const double Hydrogen = 1.007825;

        /// <summary>c ion = b ion + NH3.</summary>
        public const double CIonOffsetFromB = Ammonia;

        /// <summary>z radical ion = y ion - NH3 + H.</summary>
        public const double ZRadicalOffsetFromY = Hydrogen - Ammonia;

        /// <summary>
        /// Shift that converts observed tag masses into the residue-sum frame the fitter uses.
        /// A c ion is residues + NH3. A z radical ion is a true y ion (residues + water) shifted by
        /// <see cref="ZRadicalOffsetFromY"/>. Zero for b/y fitting.
        /// </summary>
        public static double IonShift(Activation activation, bool reverse)
        {
            if (!ActivationParser.UsesCzIons(activation))
                return 0;
            return reverse ? ParentMassMapper.Water + ZRadicalOffsetFromY : CIonOffsetFromB;
        }

        public static PeptideRegion Fit(
            string protein,
            int tagStart,
            int tagEnd,
            double parentMass,
            double ionStart,
            double ionEnd,
            bool reverse,
            double ppm = 10,
            Activation activation = Activation.Unknown)
        {
            if (string.IsNullOrEmpty(protein) || tagStart < 1 || tagEnd < tagStart || tagEnd > protein.Length)
                return null;
            if (ionEnd <= ionStart || ionStart < 0)
                return null;

            double[] prefix;
            int[] unknown;
            if (!TryPrefix(protein, out prefix, out unknown))
                return null;

            if (ppm <= 0)
                ppm = 10;

            var shift = IonShift(activation, reverse);
            ionStart -= shift;
            ionEnd -= shift;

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
            Candidate best = null;

            for (var left = 0; left <= tagLeft; left++)
            {
                if (unknown[tagLeft] - unknown[left] > 0)
                    continue;
                var nFlank = prefix[tagLeft] - prefix[left];
                for (var right = tagRight; right < protein.Length; right++)
                {
                    if (unknown[right + 1] - unknown[tagRight + 1] > 0)
                        break;
                    var cFlank = prefix[right + 1] - prefix[tagRight + 1];
                    var candidate = Score(protein, prefix, left, right, parentMass, nTarget, cTarget, nFlank, cFlank, ppm);
                    if (best == null || candidate.BetterThan(best))
                        best = candidate;
                }
            }

            if (best == null)
                return null;

            var theoretical = prefix[best.Right + 1] - prefix[best.Left] + ParentMassMapper.Water;
            return new PeptideRegion
            {
                Start = best.Left + 1,
                End = best.Right + 1,
                Sequence = protein.Substring(best.Left, best.Right - best.Left + 1),
                TheoreticalMass = theoretical,
                DeltaMass = parentMass > 0 ? parentMass - theoretical : 0,
                NTermDeltaMass = nTarget - best.NFlank,
                CTermDeltaMass = cTarget - best.CFlank
            };
        }

        static Candidate Score(
            string protein,
            double[] prefix,
            int left,
            int right,
            double parentMass,
            double nTarget,
            double cTarget,
            double nFlank,
            double cFlank,
            double ppm)
        {
            var theoretical = prefix[right + 1] - prefix[left] + ParentMassMapper.Water;
            var nDelta = Math.Abs(nTarget - nFlank);
            var cDelta = Math.Abs(cTarget - cFlank);
            var massDelta = parentMass > 0 ? Math.Abs(parentMass - theoretical) : 0;
            var nOk = nDelta <= Tolerance(nTarget, ppm);
            var cOk = cDelta <= Tolerance(cTarget, ppm);
            var pOk = parentMass <= 0 || massDelta <= Tolerance(parentMass, ppm);
            var unexplained = (nOk ? 0 : 1) + (cOk ? 0 : 1) + (pOk ? 0 : 1);
            return new Candidate
            {
                Left = left,
                Right = right,
                NFlank = nFlank,
                CFlank = cFlank,
                Exact = nOk && cOk && pOk,
                Unexplained = unexplained,
                AbsDelta = massDelta + nDelta + cDelta,
                TrypticRank = TrypticRank(protein, left + 1, right + 1)
            };
        }

        static int TrypticRank(string protein, int start, int end)
        {
            var nTryptic = start <= 1 || IsCleavage(protein[start - 2]);
            var cTryptic = end >= protein.Length || IsCleavage(protein[end - 1]);
            if (nTryptic && cTryptic)
                return 0;
            if (nTryptic || cTryptic)
                return 1;
            return 2;
        }

        static bool IsCleavage(char residue)
        {
            var aa = char.ToUpperInvariant(residue);
            return aa == 'K' || aa == 'R';
        }

        static double Tolerance(double mass, double ppm)
        {
            var fromPpm = Math.Abs(mass) * ppm / 1e6;
            return Math.Max(fromPpm, 0.02);
        }

        static bool TryPrefix(string protein, out double[] prefix, out int[] unknown)
        {
            var masses = new System.Collections.Generic.Dictionary<char, double>();
            foreach (var residue in ResidueMassTable.DefaultResidues)
            {
                if (residue.Key == null || residue.Key.Length != 1)
                    continue;
                masses[residue.Key[0]] = residue.Value;
            }

            prefix = new double[protein.Length + 1];
            unknown = new int[protein.Length + 1];
            var anyKnown = false;
            for (var i = 0; i < protein.Length; i++)
            {
                double residue;
                if (TryResidueMass(masses, protein[i], out residue))
                {
                    prefix[i + 1] = prefix[i] + residue;
                    unknown[i + 1] = unknown[i];
                    anyKnown = true;
                }
                else
                {
                    prefix[i + 1] = prefix[i];
                    unknown[i + 1] = unknown[i] + 1;
                }
            }
            return anyKnown;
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

        sealed class Candidate
        {
            public int Left;
            public int Right;
            public double NFlank;
            public double CFlank;
            public bool Exact;
            public int Unexplained;
            public double AbsDelta;
            public int TrypticRank;

            public bool BetterThan(Candidate other)
            {
                if (Exact != other.Exact)
                    return Exact;
                if (Unexplained != other.Unexplained)
                    return Unexplained < other.Unexplained;
                if (Math.Abs(AbsDelta - other.AbsDelta) > 1e-6)
                    return AbsDelta < other.AbsDelta;
                if (TrypticRank != other.TrypticRank)
                    return TrypticRank < other.TrypticRank;
                var length = Right - Left;
                var otherLength = other.Right - other.Left;
                return length < otherLength;
            }
        }
    }
}
