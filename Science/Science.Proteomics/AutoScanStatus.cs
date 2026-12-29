//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
//-----------------------------------------------------------------------

namespace Science.Proteomics
{
    /// <summary>
    /// Outcome labels for every searched Auto Scan scan or merge group.
    /// </summary>
    public static class AutoScanStatus
    {
        public const string Exact = "Exact";

        public const string Blast = "BLAST";

        public const string Ok = "OK";

        public const string NoTags = "No tags";

        public const string NoHit = "No hit";

        public const string Error = "ERR";

        public const string Unsearched = "Unsearched";

        public const string BelowCutoff = "Below cutoff";

        public const string SkippedCharge1 = "Skipped +1";

        public static string ForHit(ProteinHit hit)
        {
            if (hit == null)
                return NoHit;
            if (hit.IsBlast)
                return Blast;
            if (hit.PercentIdentity >= 100 && hit.MismatchCount == 0)
                return Exact;
            return Ok;
        }

        public static bool IsIdentified(string status)
        {
            return status == Exact || status == Blast || status == Ok;
        }
    }
}
