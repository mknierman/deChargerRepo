//-----------------------------------------------------------------------
// Copyright 2018 Eli Lilly and Company
//
// Licensed under the Apache License, Version 2.0 (the "License");
//
// you may not use this file except in compliance with the License.
//
// You may obtain a copy of the License at
//
//    http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//-----------------------------------------------------------------------

using System;

namespace MassSpectrometry
{
    /// <summary>
    /// Maps mzML spectrum id/index to the 1-based scan number deCharger uses.
    /// Thermo nativeIDs contain scan=N; Agilent uses scanId= which is not a scan index.
    /// </summary>
    public static class MzmlNativeId
    {
        public static int ResolveScanNumber(string spectrumId, int spectrumIndex)
        {
            int fallback = spectrumIndex + 1;
            if (string.IsNullOrWhiteSpace(spectrumId))
                return fallback;

            var parts = spectrumId.Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries);
            foreach (var part in parts)
            {
                if (part.StartsWith("scan=", StringComparison.OrdinalIgnoreCase)
                    && !part.StartsWith("scanId=", StringComparison.OrdinalIgnoreCase))
                {
                    int scanNumber;
                    if (int.TryParse(part.Substring(5), out scanNumber) && scanNumber > 0)
                        return scanNumber;
                }
            }

            return fallback;
        }
    }
}
