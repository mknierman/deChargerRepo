//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//-----------------------------------------------------------------------

using MassSpectrometry;
using SignalProcessing;
using System;
using System.Collections.Generic;

namespace Science.Proteomics
{
    /// <summary>
    /// Groups MS2 scans that share a precursor mass and retention-time window
    /// so Auto Scan searches one merged spectrum per group.
    /// </summary>
    public static class ScanAutoMerger
    {
        public const double DefaultPrecursorToleranceDa = 0.5;

        public const double DefaultRetentionTimeWindowMin = 5;

        public static List<List<SpectrumInfo>> Group(
            IList<SpectrumInfo> scans,
            bool enabled,
            double precursorToleranceDa,
            double retentionTimeWindowMin,
            bool ignoreActivationCompatibility)
        {
            var groups = new List<List<SpectrumInfo>>();
            if (scans == null || scans.Count == 0)
                return groups;

            if (precursorToleranceDa <= 0)
                precursorToleranceDa = DefaultPrecursorToleranceDa;
            if (retentionTimeWindowMin <= 0)
                retentionTimeWindowMin = DefaultRetentionTimeWindowMin;

            var assigned = new bool[scans.Count];
            for (var i = 0; i < scans.Count; i++)
            {
                if (assigned[i] || scans[i] == null)
                    continue;

                var group = new List<SpectrumInfo> { scans[i] };
                assigned[i] = true;
                if (!enabled || !scans[i].ParentMass.HasValue || !scans[i].RetentionTime.HasValue)
                {
                    groups.Add(group);
                    continue;
                }

                for (var j = i + 1; j < scans.Count; j++)
                {
                    var candidate = scans[j];
                    if (assigned[j] || candidate == null)
                        continue;
                    if (!candidate.ParentMass.HasValue || !candidate.RetentionTime.HasValue)
                        continue;
                    if (Math.Abs(candidate.ParentMass.Value - scans[i].ParentMass.Value) >= precursorToleranceDa)
                        continue;
                    if (Math.Abs(candidate.RetentionTime.Value - scans[i].RetentionTime.Value) >= retentionTimeWindowMin)
                        continue;
                    if (!ignoreActivationCompatibility
                        && !ActivationParser.CanMerge(scans[i].Activation, candidate.Activation))
                        continue;

                    group.Add(candidate);
                    assigned[j] = true;
                }

                groups.Add(group);
            }

            return groups;
        }

        public static List<Cluster> CombineIons(IList<Cluster> ions, double ppm)
        {
            var combined = new List<Cluster>();
            if (ions == null)
                return combined;

            if (ppm <= 0)
                ppm = 5;

            foreach (var ion in ions)
            {
                if (ion == null)
                    continue;

                var merged = false;
                for (var i = 0; i < combined.Count; i++)
                {
                    var existing = combined[i];
                    var tolerance = Math.Max(existing.MonoMass, ion.MonoMass) * ppm / 1e6;
                    if (Math.Abs(existing.MonoMass - ion.MonoMass) > tolerance)
                        continue;
                    if (ion.Score > existing.Score)
                        combined[i] = ion;
                    merged = true;
                    break;
                }

                if (!merged)
                    combined.Add(ion);
            }

            return combined;
        }
    }
}
