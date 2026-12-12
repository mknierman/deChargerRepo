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
using System.Collections.Generic;
using System.Globalization;
using System.Linq;

namespace Science.Proteomics
{
    /// <summary>
    /// Default residue masses (the WPF match list) and helpers to build the
    /// mass-to-name lookup the tagger expects.
    /// </summary>
    public static class ResidueMassTable
    {
        /// <summary>
        /// Unmodified residue monoisotopic masses used by deCharger when no custom match list is supplied.
        /// L, I, and J share the leucine mass, matching ApplyMatchList.
        /// </summary>
        public static readonly IList<KeyValuePair<string, double>> DefaultResidues = new KeyValuePair<string, double>[]
        {
            new KeyValuePair<string, double>("A", 71.03711),
            new KeyValuePair<string, double>("R", 156.10111),
            new KeyValuePair<string, double>("N", 114.04293),
            new KeyValuePair<string, double>("D", 115.02694),
            new KeyValuePair<string, double>("C", 103.00919),
            new KeyValuePair<string, double>("E", 129.04259),
            new KeyValuePair<string, double>("Q", 128.05858),
            new KeyValuePair<string, double>("G", 57.02146),
            new KeyValuePair<string, double>("H", 137.05891),
            new KeyValuePair<string, double>("L", 113.08406),
            new KeyValuePair<string, double>("I", 113.08406),
            new KeyValuePair<string, double>("J", 113.08406),
            new KeyValuePair<string, double>("K", 128.09496),
            new KeyValuePair<string, double>("M", 131.04049),
            new KeyValuePair<string, double>("Mo", 147.0354),
            new KeyValuePair<string, double>("F", 147.06841),
            new KeyValuePair<string, double>("P", 97.05276),
            new KeyValuePair<string, double>("S", 87.03203),
            new KeyValuePair<string, double>("T", 101.04768),
            new KeyValuePair<string, double>("W", 186.07931),
            new KeyValuePair<string, double>("Y", 163.06333),
            new KeyValuePair<string, double>("V", 99.06841)
        };

        public static Dictionary<double, string> DefaultLookup
        {
            get { return BuildLookup(DefaultResidues, false); }
        }

        public static Dictionary<double, string> BuildLookup(IEnumerable<KeyValuePair<string, double>> residues, bool includeDipeptides)
        {
            if (residues == null)
                throw new ArgumentNullException("residues");

            var massLookup = new Dictionary<double, string>();
            foreach (var residue in residues)
            {
                if (string.IsNullOrWhiteSpace(residue.Key) || residue.Key.StartsWith("//", StringComparison.Ordinal))
                    continue;
                if (!massLookup.ContainsKey(residue.Value))
                    massLookup.Add(residue.Value, residue.Key);
            }

            if (!includeDipeptides)
                return massLookup;

            massLookup[0] = string.Empty;
            var pairs = from m1 in massLookup
                        from m2 in massLookup
                        select new { Key = m1.Key + m2.Key, Value = m1.Value + ((string.IsNullOrWhiteSpace(m1.Value) || string.IsNullOrWhiteSpace(m2.Value)) ? string.Empty : " + ") + m2.Value };

            var combo = pairs.GroupBy(x => x.Key).Select(x => new { Key = x.Key, Value = x.First().Value });
            var result = combo.Where(x => x.Key > 0).ToDictionary(k => k.Key, v => v.Value);
            return result;
        }

        /// <summary>
        /// Parses a match-list text block: "G&lt;tab&gt;57.02146" per line, same format as the WPF box.
        /// </summary>
        public static Dictionary<double, string> ParseMatchList(string matchList, bool includeDipeptides)
        {
            var residues = new List<KeyValuePair<string, double>>();
            if (string.IsNullOrWhiteSpace(matchList))
                return BuildLookup(DefaultResidues, includeDipeptides);

            var lines = matchList.Split(new[] { '\r', '\n' }, StringSplitOptions.RemoveEmptyEntries);
            foreach (var line in lines)
            {
                var trimmed = line.Trim();
                if (trimmed.StartsWith("//", StringComparison.Ordinal))
                    continue;
                var parts = trimmed.Split(new[] { '\t', ' ' }, StringSplitOptions.RemoveEmptyEntries);
                if (parts.Length < 2)
                    continue;
                double mass;
                if (!double.TryParse(parts[1], NumberStyles.Float, CultureInfo.InvariantCulture, out mass))
                    continue;
                residues.Add(new KeyValuePair<string, double>(parts[0], mass));
            }

            if (residues.Count == 0)
                return BuildLookup(DefaultResidues, includeDipeptides);

            return BuildLookup(residues, includeDipeptides);
        }
    }
}
