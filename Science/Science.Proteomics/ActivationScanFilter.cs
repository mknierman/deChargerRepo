//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//-----------------------------------------------------------------------

using MassSpectrometry;
using System.Collections.Generic;

namespace Science.Proteomics
{
    /// <summary>
    /// Keeps only scans whose recorded activation matches the requested method.
    /// Used only by the explicit AutoScanOptions.ActivationFilter, never by the override.
    /// A zero-match filter stays empty; unmatched scans are not restored.
    /// </summary>
    public static class ActivationScanFilter
    {
        public static List<SpectrumInfo> Apply(IList<SpectrumInfo> scans, Activation required)
        {
            var kept = new List<SpectrumInfo>();
            if (scans == null)
                return kept;

            foreach (var scan in scans)
            {
                if (scan == null)
                    continue;
                if (required == Activation.Unknown)
                {
                    kept.Add(scan);
                    continue;
                }

                if (ActivationParser.Parse(scan.Activation) == required)
                    kept.Add(scan);
            }

            return kept;
        }
    }
}
