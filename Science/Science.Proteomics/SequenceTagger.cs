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

using MassSpectrometry;
using SignalProcessing;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading;

namespace Science.Proteomics
{
    public sealed class TagOptions
    {
        public double MatchTolerancePpm { get; set; }

        public double ParentMass { get; set; }

        public IDictionary<double, string> MassLookup { get; set; }

        public bool IncludeDipeptides { get; set; }

        public Activation Activation { get; set; }

        public IList<double> ModificationMasses { get; set; }

        public bool Direction { get; set; }

        public CancellationToken CancellationToken { get; set; }

        public TagOptions()
        {
            MatchTolerancePpm = 5;
            ParentMass = double.NaN;
            Activation = Activation.Unknown;
            CancellationToken = default(CancellationToken);
        }
    }

    public sealed class TagSearchResult
    {
        public List<FindSequenceTags.SequenceTag> Tags { get; set; }

        public List<InitialAA> Residues { get; set; }

        public int ModificationCount { get; set; }

        public bool SequenceDirectionRightToLeft { get; set; }

        public TagSearchResult()
        {
            Tags = new List<FindSequenceTags.SequenceTag>();
            Residues = new List<InitialAA>();
        }
    }

    /// <summary>
    /// Headless ion-to-tag matching. The mass table is injected; nothing here
    /// touches WPF Dispatcher, checkboxes, or App settings.
    /// </summary>
    public static class SequenceTagger
    {
        public static List<FindSequenceTags.SequenceTag> Find(IEnumerable<Cluster> ions, TagOptions options = null)
        {
            return FindDetailed(ions, options).Tags;
        }

        public static TagSearchResult FindDetailed(IEnumerable<Cluster> ions, TagOptions options = null)
        {
            var result = new TagSearchResult();
            if (ions == null)
                return result;

            options = options ?? new TagOptions();
            var massLookup = options.MassLookup ?? ResidueMassTable.BuildLookup(ResidueMassTable.DefaultResidues, options.IncludeDipeptides);
            if (massLookup == null || massLookup.Count == 0)
                return result;

            var ionList = ions.ToList();
            if (options.ModificationMasses != null)
                ionList = StripModificationDeltas(ionList, options.ModificationMasses, options.MatchTolerancePpm, options.Direction, options.CancellationToken, result);

            result.Residues = MatchResidues(ionList, massLookup, options.MatchTolerancePpm, options.ParentMass, options.CancellationToken, result);
            AssignIndexes(result.Residues);
            result.Tags = FindSequenceTags.FindAllSequenceTags(result.Residues);
            return result;
        }

        public static List<InitialAA> MatchResidues(
            IEnumerable<Cluster> ions,
            IDictionary<double, string> massLookup,
            double matchTolerancePpm,
            double parentMass = double.NaN,
            CancellationToken cancellationToken = default(CancellationToken))
        {
            return MatchResidues(ions, massLookup, matchTolerancePpm, parentMass, cancellationToken, null);
        }

        static List<InitialAA> MatchResidues(
            IEnumerable<Cluster> ions,
            IDictionary<double, string> massLookup,
            double matchTolerancePpm,
            double parentMass,
            CancellationToken cancellationToken,
            TagSearchResult result)
        {
            var values = new List<InitialAA>();
            if (ions == null || massLookup == null || !ions.Any())
                return values;

            var ionList = ions.ToList();
            var monos = double.IsNaN(parentMass) ? ionList : ionList.Where(a => a.MonoMass <= parentMass).ToList();
            monos = monos.OrderBy(a => a.MonoMass).ToList();

            int i = 0;
            int j = 0;
            while (i < monos.Count)
            {
                if (cancellationToken != default(CancellationToken) && cancellationToken.IsCancellationRequested)
                    return values;

                var startMono = monos[i];
                while (j < monos.Count)
                {
                    var endMono = monos[j];
                    if (endMono.MonoMass <= startMono.MonoMass)
                    {
                        j++;
                        continue;
                    }

                    var offset = startMono.MonoMass - endMono.MonoMass;
                    var snappedXPosition = endMono.MonoMass;
                    var tolerance = PPMCalc.CurrentPPM(snappedXPosition, matchTolerancePpm);
                    var start = endMono.MonoMass - tolerance;
                    var end = endMono.MonoMass + tolerance;
                    var candidate = ionList.Where(p => p.MonoMass > start && p.MonoMass < end).FirstOrDefault();
                    if (candidate != null)
                    {
                        offset = startMono.MonoMass - candidate.MonoMass;
                        snappedXPosition = candidate.MonoMass;
                    }

                    double dif = PPMCalc.MaxPPM(Math.Min(snappedXPosition, startMono.MonoMass), Math.Max(snappedXPosition, startMono.MonoMass), matchTolerancePpm);
                    var matches = (from m in massLookup
                                   let difference = Math.Abs(m.Key - Math.Abs(offset))
                                   where difference <= dif
                                   orderby difference
                                   select new
                                   {
                                       Name = m.Value,
                                       Delta = difference,
                                       Start = Math.Min(snappedXPosition, startMono.MonoMass),
                                       End = Math.Max(snappedXPosition, startMono.MonoMass),
                                       StartScore = startMono.Score,
                                       EndScore = endMono.Score,
                                       AverageMonoMassIntensity = (startMono.Intensity + endMono.Intensity) / 2,
                                       SumofMonoMassIntensity = startMono.Intensity + endMono.Intensity
                                   }).FirstOrDefault();

                    if (result != null)
                        result.SequenceDirectionRightToLeft = snappedXPosition < startMono.MonoMass;

                    if (matches != null)
                    {
                        values.Add(new InitialAA
                        {
                            EndDelta = (float)matches.EndScore,
                            Delta = (float)matches.Delta,
                            End = matches.End,
                            Name = matches.Name,
                            Start = matches.Start,
                            StartDelta = (float)matches.StartScore,
                            AverageMonoMassIntensity = matches.AverageMonoMassIntensity,
                            SumofMonoMassIntensities = matches.SumofMonoMassIntensity
                        });
                    }

                    j++;
                }
                i++;
                j = 0;
            }

            return values.OrderBy(a => a.Start).ToList();
        }

        static List<Cluster> StripModificationDeltas(
            List<Cluster> ions,
            IList<double> modifications,
            double matchTolerancePpm,
            bool direction,
            CancellationToken cancellationToken,
            TagSearchResult result)
        {
            var ion = ions.OrderBy(a => a.MonoMass).ToList();
            modifications.Add(15.9949);
            int i = 0;
            int j = 0;
            int numberOfModifications = 0;
            while (i < ion.Count)
            {
                if (cancellationToken != default(CancellationToken) && cancellationToken.IsCancellationRequested)
                    return ion;

                while (j < ion.Count)
                {
                    var offset = ion[i].MonoMass - ion[j].MonoMass;
                    double dif = PPMCalc.MaxPPM(ion[i].MonoMass, ion[j].MonoMass, matchTolerancePpm);
                    if (modifications.Where(a => Math.Abs(a - Math.Abs(offset)) <= dif).Any())
                    {
                        if (direction)
                        {
                            ion.Remove(ion[j]);
                            numberOfModifications++;
                        }
                        else
                        {
                            ion.Remove(ion[i]);
                            numberOfModifications++;
                        }
                    }
                    j++;
                }
                j = i;
                i++;
            }

            if (result != null)
                result.ModificationCount = numberOfModifications;
            return ion;
        }

        static void AssignIndexes(List<InitialAA> values)
        {
            int index = 1;
            foreach (var val in values)
            {
                val.Index = Convert.ToString(index);
                index++;
            }
        }
    }
}
