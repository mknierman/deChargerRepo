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

namespace Science.Proteomics
{
    /// <summary>
    /// One residue (or residue combo) whose mass matches the delta between two ions.
    /// </summary>
    public class InitialAA
    {
        public string Name { get; set; }
        public float Delta { get; set; }
        public float StartDelta { get; set; }
        public double Start { get; set; }
        public double End { get; set; }
        public string Index { get; set; }
        public float EndDelta { get; set; }

        public string NameIndex
        {
            get { return Convert.ToString(Start) + Convert.ToString(End); }
        }

        public override string ToString()
        {
            return "Seq: " + Name + "; Start: " + Start.ToString("0.00") + "; End: " + End.ToString("0.00");
        }

        public double AverageMonoMassIntensity { get; set; }

        public double SumofMonoMassIntensities { get; set; }
    }
}
