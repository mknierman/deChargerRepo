//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//-----------------------------------------------------------------------

using MassSpectrometry;

namespace Science.Proteomics
{
    /// <summary>
    /// Auto Scan skip rules on precursor neutral mass and charge, applied
    /// after <see cref="MsRun.EnsureParent"/> and before tag finding.
    /// Unknown mass or charge is still searched.
    /// </summary>
    public static class PrecursorCutoff
    {
        public const double DefaultMinPrecursorMassDa = 600;

        public static bool HasKnownMass(double? mass)
        {
            return mass.HasValue && mass.Value > 0 && !double.IsNaN(mass.Value) && !double.IsInfinity(mass.Value);
        }

        public static bool HasKnownCharge(int? charge)
        {
            return charge.HasValue && charge.Value > 0;
        }

        /// <summary>
        /// Returns the skip status, or null when the scan or merge group should be searched.
        /// Charge 1 is skipped regardless of mass when skipCharge1 is on and charge is known.
        /// A known mass below minPrecursorMassDa is skipped. A cutoff of 0 or less is off.
        /// Unknown mass or charge is searched unless the other known value independently skips.
        /// </summary>
        public static string SkipStatus(double? parentMass, int? parentZ, double minPrecursorMassDa, bool skipCharge1)
        {
            if (skipCharge1 && HasKnownCharge(parentZ) && parentZ.Value == 1)
                return AutoScanStatus.SkippedCharge1;

            if (minPrecursorMassDa > 0 && HasKnownMass(parentMass) && parentMass.Value < minPrecursorMassDa)
                return AutoScanStatus.BelowCutoff;

            return null;
        }

        public static string SkipStatus(SpectrumInfo parent, AutoScanOptions options)
        {
            if (parent == null || options == null)
                return null;
            return SkipStatus(parent.ParentMass, parent.ParentZ, options.MinPrecursorMass, options.SkipCharge1);
        }

        public static bool IsSkipped(string status)
        {
            return status == AutoScanStatus.BelowCutoff || status == AutoScanStatus.SkippedCharge1;
        }
    }
}
