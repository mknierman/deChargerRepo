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
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Threading;

namespace MassSpectrometry
{
    /// <summary>
    /// Headless entry point for opening a mass spec file and detecting ions
    /// without the WPF MainWindow.
    /// </summary>
    public sealed class MsRun : IDisposable
    {
        readonly FileStream _ownedStream;

        MsRun(IMSProvider provider, FileStream ownedStream)
        {
            Provider = provider ?? throw new ArgumentNullException("provider");
            _ownedStream = ownedStream;
        }

        public IMSProvider Provider { get; }

        public double MassTolerancePpm
        {
            get { return Provider.MassTolerance; }
            set { Provider.MassTolerance = value; }
        }

        /// <summary>
        /// Opens mzML, mzData, ZMS, Thermo RAW, or an Agilent .d folder.
        /// </summary>
        public static MsRun Open(string path, double massTolerancePpm = 5)
        {
            if (string.IsNullOrWhiteSpace(path))
                throw new ArgumentException("A data file or folder path is required.", "path");

            FileSystemInfo source = Directory.Exists(path)
                ? (FileSystemInfo)new DirectoryInfo(path)
                : new FileInfo(path);

            if (!source.Exists)
                throw new FileNotFoundException("Mass spectrometry data was not found.", path);

            if (ZMSProvider.CanReadFormat(source))
            {
                var stream = ((FileInfo)source).OpenRead();
                return new MsRun(new ZMSProvider(stream) { MassTolerance = massTolerancePpm }, stream);
            }

            if (mzDataProvider.CanReadFormat(source))
            {
                var stream = ((FileInfo)source).OpenRead();
                return new MsRun(new mzDataProvider(stream) { MassTolerance = massTolerancePpm }, stream);
            }

            if (mzMLProvider.CanReadFormat(source))
            {
                var stream = ((FileInfo)source).OpenRead();
                return new MsRun(new mzMLProvider(stream) { MassTolerance = massTolerancePpm }, stream);
            }

            if (RMSProvider.CanReadFormat(source))
                return new MsRun(new RMSProvider((FileInfo)source) { MassTolerance = massTolerancePpm }, null);

            if (AgilentProvider.CanReadFormat(source))
                return new MsRun(new AgilentProvider((DirectoryInfo)source) { MassTolerance = massTolerancePpm }, null);

            throw new NotSupportedException("Unsupported mass spectrometry format: " + source.Name);
        }

        /// <summary>
        /// Wrap an already-open provider without taking ownership. Dispose does not close the provider.
        /// </summary>
        public static MsRun Wrap(IMSProvider provider)
        {
            if (provider == null)
                throw new ArgumentNullException("provider");
            return new MsRun(provider, null);
        }

        public List<Cluster> DetectIons(int scan, int minCharge = 1, int maxCharge = 40)
        {
            lock (Provider)
            {
                return Provider.DetectIons(scan, minCharge, maxCharge);
            }
        }

        public string GetActivationType(int scan)
        {
            lock (Provider)
            {
                return Provider.GetActivationType(scan);
            }
        }

        public bool ContainsScan(int scan)
        {
            return Provider.Contains(scan);
        }

        /// <summary>
        /// Instrument or file header precursor charge, without assumed-charge fallback.
        /// </summary>
        public int? ParentCharge(int scan)
        {
            lock (Provider)
            {
                try
                {
                    var z = Provider.ParentCharge(scan);
                    if (z.HasValue && z.Value != 0)
                        return Math.Abs(z.Value);
                }
                catch
                {
                }
                return null;
            }
        }

        public static void NormalizeScanRange(ref int startScan, ref int endScan)
        {
            if (startScan < 1)
                startScan = 1;
            if (endScan < 1)
                endScan = int.MaxValue;
        }

        public List<SpectrumInfo> GetParentInfo(CancellationToken cancellationToken = default(CancellationToken), int startScan = -1, int endScan = -1)
        {
            NormalizeScanRange(ref startScan, ref endScan);
            return Provider.GetParentInfo(cancellationToken, startScan, endScan);
        }

        public SpectrumInfo GetParentInfo(int scan)
        {
            lock (Provider)
            {
                return Provider.GetParentInfo(scan);
            }
        }

        public List<SpectrumInfo> GetInitialParentInfo()
        {
            return Provider.GetInitialParentInfo();
        }

        public void SetParentInfo(SpectrumInfo info, bool useProductScan = false)
        {
            if (info == null)
                return;
            Provider.SetParentInfo(info, useProductScan);
            AssignDetectedParent(info);
        }

        /// <summary>
        /// Merge Spectra tab / Detect Parent Charge Now: load the scan list, then
        /// decharge the precursor from nearby MS1 (or the product scan when requested).
        /// </summary>
        public List<SpectrumInfo> DetectParentMasses(
            CancellationToken cancellationToken = default(CancellationToken),
            int startScan = -1,
            int endScan = -1,
            IList<int> scanNumbers = null,
            bool useProductScan = false,
            Action<int, int, string> progress = null)
        {
            NormalizeScanRange(ref startScan, ref endScan);
            var parents = Provider.GetInitialParentInfo() ?? new List<SpectrumInfo>();
            if (scanNumbers != null && scanNumbers.Count > 0)
            {
                var wanted = new HashSet<int>(scanNumbers);
                parents = parents.Where(p => p != null && wanted.Contains(p.ScanNumber)).ToList();
            }
            else
            {
                parents = parents.Where(p => p != null && p.ScanNumber >= startScan && p.ScanNumber <= endScan).ToList();
            }

            var total = parents.Count;
            var index = 0;
            foreach (var info in parents)
            {
                cancellationToken.ThrowIfCancellationRequested();
                index++;
                if (progress != null)
                    progress(index, total, "Detecting parent ions...");
                if (info.MsLevel == SpecMsLevel.MS)
                    continue;
                try
                {
                    SetParentInfo(info, useProductScan);
                }
                catch (OperationCanceledException)
                {
                    throw;
                }
                catch
                {
                }
                FillInstrumentParent(info);
            }

            return parents;
        }

        public void EnsureParent(SpectrumInfo info, bool useProductScan = false)
        {
            if (info == null)
                return;
            if (info.ParentIon != null)
                AssignDetectedParent(info);
            else if (info.MsLevel != SpecMsLevel.MS
                && !(info.ParentMass.HasValue && info.ParentMass.Value > 0 && info.ParentZ.HasValue && info.ParentZ.Value > 0))
            {
                try
                {
                    SetParentInfo(info, useProductScan);
                }
                catch (OperationCanceledException)
                {
                    throw;
                }
                catch
                {
                }
            }
            FillInstrumentParent(info);
        }

        /// <summary>
        /// When Detect Parent Charge leaves mass/z empty, use instrument isolation m/z and charge.
        /// </summary>
        public void FillInstrumentParent(SpectrumInfo info)
        {
            if (info == null || info.MsLevel == SpecMsLevel.MS)
                return;

            var needZ = !info.ParentZ.HasValue || info.ParentZ.Value <= 0;
            var needMass = !info.ParentMass.HasValue || info.ParentMass.Value <= 0;
            if (!needZ && !needMass)
                return;

            int? z = info.ParentZ;
            double? mz = null;
            double? mass = info.ParentMass;

            try
            {
                mz = Provider.ParentMZ(info.ScanNumber);
            }
            catch
            {
            }

            try
            {
                if (needZ)
                {
                    var headerZ = Provider.ParentCharge(info.ScanNumber);
                    if (headerZ.HasValue && headerZ.Value > 0)
                        z = headerZ;
                }
            }
            catch
            {
            }

            var rms = Provider as RMSProvider;
            if (rms != null)
            {
                try
                {
                    if (needZ && (!z.HasValue || z.Value <= 0))
                        z = rms.ParentCharge(info.ScanNumber);
                    if (needMass)
                    {
                        var recorded = rms.ParentMass(info.ScanNumber);
                        if (recorded.HasValue && recorded.Value > 0)
                            mass = recorded;
                    }
                }
                catch
                {
                }
            }

            if (needZ && (!z.HasValue || z.Value <= 0))
                z = SingleAssumedCharge();

            if (needZ && z.HasValue && z.Value > 0)
                info.ParentZ = z;

            if (needMass)
            {
                var chargeForMass = info.ParentZ;
                double computed;
                if (TryMassFromMzAndCharge(mz, chargeForMass, out computed))
                    info.ParentMass = computed;
                else if (mass.HasValue && mass.Value > 0)
                    info.ParentMass = mass;
            }
        }

        static int? SingleAssumedCharge()
        {
            var assumed = ChargeDetector.AssumedCharges;
            if (assumed == null || assumed.Length != 1 || assumed[0] <= 0)
                return null;
            return assumed[0];
        }

        public static bool TryMassFromMzAndCharge(double? mz, int? charge, out double mass)
        {
            mass = 0;
            if (!mz.HasValue || mz.Value <= 0 || !charge.HasValue || charge.Value <= 0)
                return false;
            mass = mz.Value.ToMass(charge.Value);
            return !double.IsNaN(mass) && mass > 0;
        }

        static void AssignDetectedParent(SpectrumInfo info)
        {
            if (info == null || info.ParentIon == null)
                return;
            if (info.ParentIon.Z > 0)
                info.ParentZ = info.ParentIon.Z;
            if (info.ParentIon.MonoMass > 0)
                info.ParentMass = info.ParentIon.MonoMass;
        }

        /// <summary>
        /// Detect ions and map them to JSON-friendly records.
        /// </summary>
        public List<DetectedIon> Detect(int scan, int minCharge = 1, int maxCharge = 40)
        {
            string activation = null;
            try
            {
                activation = GetActivationType(scan);
            }
            catch
            {
            }

            return DetectIons(scan, minCharge, maxCharge)
                .Select(c => DetectedIon.FromCluster(c, scan, activation))
                .ToList();
        }

        public void Dispose()
        {
            if (_ownedStream != null)
                _ownedStream.Dispose();
        }
    }
}
