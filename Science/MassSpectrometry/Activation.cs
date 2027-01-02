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
    /// Canonical fragmentation methods. Vendor files still store activation as a string;
    /// parse at the boundary instead of comparing those strings throughout the pipeline.
    /// </summary>
    public enum Activation
    {
        Unknown = 0,
        Cid,
        Hcd,
        Etd,
        Ecd,
        Uvpd
    }

    public static class ActivationParser
    {
        public static bool TryParse(string value, out Activation activation)
        {
            activation = Activation.Unknown;
            if (string.IsNullOrWhiteSpace(value))
                return false;

            var key = value.Trim().ToUpperInvariant();
            if (key.IndexOf("COLLISION ENERGY", StringComparison.Ordinal) >= 0)
                return false;

            if (key == "ECD" || key.IndexOf("ELECTRON CAPTURE", StringComparison.Ordinal) >= 0)
            {
                activation = Activation.Ecd;
                return true;
            }
            if (key == "ETD" || key.IndexOf("ELECTRON TRANSFER", StringComparison.Ordinal) >= 0)
            {
                activation = Activation.Etd;
                return true;
            }
            if (key == "HCD" || key.IndexOf("BEAM-TYPE", StringComparison.Ordinal) >= 0
                || key.IndexOf("HIGHER-ENERGY", StringComparison.Ordinal) >= 0
                || key.IndexOf("HIGHER ENERGY", StringComparison.Ordinal) >= 0)
            {
                activation = Activation.Hcd;
                return true;
            }
            if (key == "CID" || key == "CAD"
                || key.IndexOf("COLLISION-INDUCED", StringComparison.Ordinal) >= 0
                || key.IndexOf("COLLISION INDUCED", StringComparison.Ordinal) >= 0)
            {
                activation = Activation.Cid;
                return true;
            }
            if (key == "UVPD" || key == "UV-PD" || key == "UV_PD"
                || key.IndexOf("ULTRAVIOLET", StringComparison.Ordinal) >= 0
                || key.IndexOf("PHOTODISSOCIATION", StringComparison.Ordinal) >= 0)
            {
                activation = Activation.Uvpd;
                return true;
            }

            return false;
        }

        public static Activation Parse(string value)
        {
            Activation activation;
            TryParse(value, out activation);
            return activation;
        }

        /// <summary>
        /// CID and HCD may be merged; other pairs only merge when they are the same method.
        /// Missing or unrecognized activations do not merge.
        /// </summary>
        public static bool CanMerge(Activation first, Activation second)
        {
            if (first == Activation.Unknown || second == Activation.Unknown)
                return false;
            if (first == second)
                return true;
            return (first == Activation.Cid && second == Activation.Hcd)
                || (first == Activation.Hcd && second == Activation.Cid);
        }

        public static bool CanMerge(string first, string second)
        {
            if (string.IsNullOrWhiteSpace(first) || string.IsNullOrWhiteSpace(second))
                return false;

            if (second.IndexOf(',') >= 0)
                throw new Exception("Cannot handle multi-activation scans.");

            return CanMerge(Parse(first), Parse(second));
        }

        /// <summary>
        /// A known override replaces the recorded activation; otherwise the recorded one is used.
        /// </summary>
        public static Activation Effective(Activation activationOverride, string recorded)
        {
            return activationOverride != Activation.Unknown ? activationOverride : Parse(recorded);
        }

        /// <summary>
        /// ECD and ETD fragment mainly into c and z radical ions.
        /// </summary>
        public static bool UsesCzIons(Activation activation)
        {
            return activation == Activation.Ecd || activation == Activation.Etd;
        }

        public static string ToDisplayName(Activation activation)
        {
            switch (activation)
            {
                case Activation.Cid:
                    return "CID";
                case Activation.Hcd:
                    return "HCD";
                case Activation.Etd:
                    return "ETD";
                case Activation.Ecd:
                    return "ECD";
                case Activation.Uvpd:
                    return "UVPD";
                default:
                    return string.Empty;
            }
        }
    }
}
