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

using SignalProcessing;
using System;

namespace MassSpectrometry
{
    /// <summary>
    /// JSON-friendly ion record used by the CLI and other programs.
    /// Avoids serializing Cluster peaks, caches, and parent pointers.
    /// </summary>
    public sealed class DetectedIon
    {
        public int Scan { get; set; }
        public double MonoMass { get; set; }
        public double MonoMZ { get; set; }
        public int Z { get; set; }
        public float Score { get; set; }
        public float Intensity { get; set; }
        public string Activation { get; set; }

        public static DetectedIon FromCluster(Cluster cluster, int scan, string activation = null)
        {
            if (cluster == null)
                throw new ArgumentNullException("cluster");

            float intensity = 0;
            try
            {
                intensity = cluster.Intensity;
            }
            catch
            {
            }

            return new DetectedIon
            {
                Scan = scan,
                MonoMass = cluster.MonoMass,
                MonoMZ = cluster.MonoMZ,
                Z = cluster.Z,
                Score = cluster.Score,
                Intensity = intensity,
                Activation = activation ?? cluster.Activation
            };
        }

        public Cluster ToCluster()
        {
            return new Cluster
            {
                Z = Z,
                MonoMass = MonoMass,
                MonoMZ = MonoMZ,
                Score = Score,
                Intensity = Intensity,
                Activation = Activation,
                IsoPattern = new double[0]
            };
        }
    }
}
