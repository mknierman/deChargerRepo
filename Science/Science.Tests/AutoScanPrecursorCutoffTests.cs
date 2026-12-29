using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using MassSpectrometry;
using NUnit.Framework;
using Science.Proteomics;

namespace Science.Tests
{
    [TestFixture]
    public class AutoScanPrecursorCutoffTests
    {
        [Test]
        public void MassJustBelowCutoffIsSkippedAndMassAtCutoffIsSearched()
        {
            Assert.That(PrecursorCutoff.SkipStatus(599.99, 2, 600, true), Is.EqualTo(AutoScanStatus.BelowCutoff));
            Assert.That(PrecursorCutoff.SkipStatus(600.00, 2, 600, true), Is.Null);
        }

        [Test]
        public void ChargeOneIsSkippedRegardlessOfMassWhenEnabled()
        {
            Assert.That(PrecursorCutoff.SkipStatus(900.0, 1, 600, true), Is.EqualTo(AutoScanStatus.SkippedCharge1));
            Assert.That(PrecursorCutoff.SkipStatus(400.0, 1, 600, true), Is.EqualTo(AutoScanStatus.SkippedCharge1));
            Assert.That(PrecursorCutoff.SkipStatus(900.0, 1, 600, false), Is.Null);
            Assert.That(PrecursorCutoff.SkipStatus(400.0, 1, 600, false), Is.EqualTo(AutoScanStatus.BelowCutoff));
        }

        [Test]
        public void UnknownPrecursorMassOrChargeIsSearched()
        {
            Assert.That(PrecursorCutoff.SkipStatus(null, 2, 600, true), Is.Null);
            Assert.That(PrecursorCutoff.SkipStatus(800.0, null, 600, true), Is.Null);
            Assert.That(PrecursorCutoff.SkipStatus(null, null, 600, true), Is.Null);
            Assert.That(PrecursorCutoff.SkipStatus(0, 0, 600, true), Is.Null);
            Assert.That(PrecursorCutoff.SkipStatus(null, 1, 600, true), Is.EqualTo(AutoScanStatus.SkippedCharge1));
        }

        [Test]
        public void StatusLabelsAreBelowCutoffAndSkippedCharge1()
        {
            Assert.That(AutoScanStatus.BelowCutoff, Is.EqualTo("Below cutoff"));
            Assert.That(AutoScanStatus.SkippedCharge1, Is.EqualTo("Skipped +1"));
            Assert.That(PrecursorCutoff.IsSkipped(AutoScanStatus.BelowCutoff), Is.True);
            Assert.That(PrecursorCutoff.IsSkipped(AutoScanStatus.SkippedCharge1), Is.True);
            Assert.That(AutoScanStatus.IsIdentified(AutoScanStatus.BelowCutoff), Is.False);
            Assert.That(AutoScanStatus.IsIdentified(AutoScanStatus.SkippedCharge1), Is.False);
        }

        [Test]
        public void AutoScanListsBelowCutoffAndAtCutoffWithMassAndCharge()
        {
            var lowPath = WriteMzml(599.99, 2);
            var highPath = WriteMzml(600.00, 2);
            try
            {
                var low = RunScan(lowPath);
                Assert.That(low.Count, Is.EqualTo(1));
                Assert.That(low[0].Status, Is.EqualTo(AutoScanStatus.BelowCutoff));
                Assert.That(low[0].ParentMass.HasValue, Is.True);
                Assert.That(low[0].ParentMass.Value, Is.EqualTo(599.99).Within(0.02));
                Assert.That(low[0].ParentZ, Is.EqualTo(2));
                Assert.That(low[0].Tags, Is.Null);
                Assert.That(low[0].Tag, Is.Null);

                var high = RunScan(highPath);
                Assert.That(high.Count, Is.EqualTo(1));
                Assert.That(high[0].Status, Is.Not.EqualTo(AutoScanStatus.BelowCutoff));
                Assert.That(high[0].Status, Is.Not.EqualTo(AutoScanStatus.SkippedCharge1));
                Assert.That(high[0].ParentMass.HasValue, Is.True);
                Assert.That(high[0].ParentMass.Value, Is.EqualTo(600.00).Within(0.02));
                Assert.That(high[0].ParentZ, Is.EqualTo(2));
            }
            finally
            {
                TryDelete(lowPath);
                TryDelete(highPath);
            }
        }

        [Test]
        public void AutoScanSkipCharge1CanBeTurnedOff()
        {
            var path = WriteMzml(800.0, 1);
            try
            {
                var skipped = RunScan(path, skipCharge1: true);
                Assert.That(skipped[0].Status, Is.EqualTo(AutoScanStatus.SkippedCharge1));
                Assert.That(skipped[0].ParentZ, Is.EqualTo(1));
                Assert.That(skipped[0].ParentMass.HasValue, Is.True);
                Assert.That(skipped[0].Tags, Is.Null);

                var searched = RunScan(path, skipCharge1: false);
                Assert.That(searched[0].Status, Is.Not.EqualTo(AutoScanStatus.SkippedCharge1));
                Assert.That(searched[0].Status, Is.Not.EqualTo(AutoScanStatus.BelowCutoff));
                Assert.That(searched[0].ParentZ, Is.EqualTo(1));
            }
            finally
            {
                TryDelete(path);
            }
        }

        [Test]
        public void AutoScanUnknownPrecursorIsSearched()
        {
            var path = WriteMzml(null, null);
            try
            {
                var hits = RunScan(path);
                Assert.That(hits.Count, Is.EqualTo(1));
                Assert.That(hits[0].Status, Is.Not.EqualTo(AutoScanStatus.BelowCutoff));
                Assert.That(hits[0].Status, Is.Not.EqualTo(AutoScanStatus.SkippedCharge1));
                Assert.That(hits[0].ParentMass.HasValue && hits[0].ParentMass.Value > 0, Is.False);
            }
            finally
            {
                TryDelete(path);
            }
        }

        [Test]
        public void MergeGroupUsesTheGroupPrecursorForCutoff()
        {
            var path = WriteMergedMzml(550.0, 2);
            try
            {
                using (var run = MsRun.Open(path, 5))
                {
                    var hits = AutoScanJob.Run(run, new FastaRecord[0], new AutoScanOptions
                    {
                        UseBlast = false,
                        PrecursorFromProduct = false,
                        AutoMergingEnabled = true,
                        AutoMergePrecursorToleranceDa = 0.5,
                        AutoMergeRetentionTimeWindowMin = 5,
                        MinPrecursorMass = 600,
                        SkipCharge1 = true,
                        MaxThreads = 1
                    });
                    Assert.That(hits.Count, Is.EqualTo(1));
                    Assert.That(hits[0].Status, Is.EqualTo(AutoScanStatus.BelowCutoff));
                    Assert.That(hits[0].ParentMass.HasValue, Is.True);
                    Assert.That(hits[0].ParentMass.Value, Is.EqualTo(550.0).Within(0.05));
                    Assert.That(hits[0].ParentZ, Is.EqualTo(2));
                    Assert.That(hits[0].ScanNumbers, Does.Contain("2"));
                    Assert.That(hits[0].ScanNumbers, Does.Contain("3"));
                }
            }
            finally
            {
                TryDelete(path);
            }
        }

        [Test]
        public void ProgressCountsSkippedGroupsAsDone()
        {
            var path = WriteMzml(500.0, 2);
            var lastDone = 0;
            var lastTotal = 0;
            try
            {
                using (var run = MsRun.Open(path, 5))
                {
                    AutoScanJob.Run(run, new FastaRecord[0], new AutoScanOptions
                    {
                        UseBlast = false,
                        PrecursorFromProduct = false,
                        MinPrecursorMass = 600,
                        SkipCharge1 = true,
                        MaxThreads = 1,
                        Progress = (done, total, message) =>
                        {
                            lastDone = done;
                            lastTotal = total;
                        }
                    });
                }
                Assert.That(lastTotal, Is.GreaterThan(0));
                Assert.That(lastDone, Is.EqualTo(lastTotal));
            }
            finally
            {
                TryDelete(path);
            }
        }

        static List<AutoScanHit> RunScan(string path, bool skipCharge1 = true)
        {
            using (var run = MsRun.Open(path, 5))
            {
                return AutoScanJob.Run(run, new FastaRecord[0], new AutoScanOptions
                {
                    UseBlast = false,
                    ScanNumbers = new[] { 2 },
                    PrecursorFromProduct = false,
                    MinPrecursorMass = 600,
                    SkipCharge1 = skipCharge1,
                    MaxThreads = 1
                });
            }
        }

        static string WriteMzml(double? mass, int? charge)
        {
            var path = Path.Combine(Path.GetTempPath(), "autoscan-cutoff-" + Guid.NewGuid().ToString("N") + ".mzML");
            File.WriteAllText(path, BuildMzml(new[] { ScanSpec(2, mass, charge, 61) }));
            return path;
        }

        static string WriteMergedMzml(double mass, int charge)
        {
            var path = Path.Combine(Path.GetTempPath(), "autoscan-cutoff-merge-" + Guid.NewGuid().ToString("N") + ".mzML");
            File.WriteAllText(path, BuildMzml(new[]
            {
                ScanSpec(2, mass, charge, 61),
                ScanSpec(3, mass, charge, 62)
            }));
            return path;
        }

        static Tuple<int, double?, int?, double> ScanSpec(int scan, double? mass, int? charge, double rtSeconds)
        {
            return Tuple.Create(scan, mass, charge, rtSeconds);
        }

        static string BuildMzml(IList<Tuple<int, double?, int?, double>> ms2)
        {
            var spectra = new List<string> { Ms1Spectrum() };
            foreach (var spec in ms2)
                spectra.Add(Ms2Spectrum(spec.Item1, spec.Item2, spec.Item3, spec.Item4, spectra.Count));

            return "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n"
                + "<indexedmzML xmlns=\"http://psi.hupo.org/ms/mzml\">\n"
                + "  <mzML xmlns=\"http://psi.hupo.org/ms/mzml\" id=\"cutoff\" version=\"1.1.0\">\n"
                + "    <cvList count=\"1\">\n"
                + "      <cv id=\"MS\" fullName=\"Proteomics Standards Initiative Mass Spectrometry Ontology\" version=\"4.1.0\" URI=\"https://psidev.info/mzML\"/>\n"
                + "    </cvList>\n"
                + "    <fileDescription>\n"
                + "      <fileContent>\n"
                + "        <cvParam cvRef=\"MS\" accession=\"MS:1000579\" name=\"MS1 spectrum\" value=\"\"/>\n"
                + "        <cvParam cvRef=\"MS\" accession=\"MS:1000580\" name=\"MSn spectrum\" value=\"\"/>\n"
                + "      </fileContent>\n"
                + "    </fileDescription>\n"
                + "    <run id=\"cutoff\">\n"
                + "      <spectrumList count=\"" + spectra.Count.ToString(CultureInfo.InvariantCulture) + "\">\n"
                + string.Join("\n", spectra)
                + "      </spectrumList>\n"
                + "    </run>\n"
                + "  </mzML>\n"
                + "</indexedmzML>\n";
        }

        static string Ms1Spectrum()
        {
            return SpectrumXml(0, 1, 1, 60, null);
        }

        static string Ms2Spectrum(int scan, double? mass, int? charge, double rt, int index)
        {
            string precursor = null;
            if (mass.HasValue && charge.HasValue && charge.Value > 0)
            {
                var mz = mass.Value.ToMZ(charge.Value);
                precursor =
                    "          <precursorList count=\"1\">\n"
                    + "            <precursor spectrumRef=\"controllerType=0 controllerNumber=1 scan=1\">\n"
                    + "              <selectedIonList count=\"1\">\n"
                    + "                <selectedIon>\n"
                    + "                  <cvParam cvRef=\"MS\" accession=\"MS:1000041\" name=\"charge state\" value=\"" + charge.Value.ToString(CultureInfo.InvariantCulture) + "\"/>\n"
                    + "                  <cvParam cvRef=\"MS\" accession=\"MS:1000744\" name=\"selected ion m/z\" value=\"" + mz.ToString("G17", CultureInfo.InvariantCulture) + "\"/>\n"
                    + "                </selectedIon>\n"
                    + "              </selectedIonList>\n"
                    + "              <activation>\n"
                    + "                <cvParam cvRef=\"MS\" accession=\"MS:1000422\" name=\"beam-type collision-induced dissociation\" value=\"\"/>\n"
                    + "              </activation>\n"
                    + "            </precursor>\n"
                    + "          </precursorList>\n";
            }

            return SpectrumXml(index, scan, 2, rt, precursor);
        }

        static string SpectrumXml(int index, int scan, int msLevel, double rt, string precursor)
        {
            return "        <spectrum index=\"" + index.ToString(CultureInfo.InvariantCulture)
                + "\" id=\"controllerType=0 controllerNumber=1 scan=" + scan.ToString(CultureInfo.InvariantCulture)
                + "\" defaultArrayLength=\"3\">\n"
                + "          <cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"" + msLevel.ToString(CultureInfo.InvariantCulture) + "\"/>\n"
                + "          <cvParam cvRef=\"MS\" accession=\"MS:1000130\" name=\"positive scan\" value=\"\"/>\n"
                + "          <scanList count=\"1\">\n"
                + "            <scan>\n"
                + "              <cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"" + rt.ToString(CultureInfo.InvariantCulture) + "\" unitName=\"second\"/>\n"
                + "            </scan>\n"
                + "          </scanList>\n"
                + (precursor ?? string.Empty)
                + "          <binaryDataArrayList count=\"2\">\n"
                + "            <binaryDataArray encodedLength=\"32\">\n"
                + "              <cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\" value=\"\"/>\n"
                + "              <cvParam cvRef=\"MS\" accession=\"MS:1000514\" name=\"m/z array\" value=\"\"/>\n"
                + "              <binary>K4cW2c7jZUCiRbbz/cRuQAAAAAAAAHlA</binary>\n"
                + "            </binaryDataArray>\n"
                + "            <binaryDataArray encodedLength=\"32\">\n"
                + "              <cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\" value=\"\"/>\n"
                + "              <cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\" value=\"\"/>\n"
                + "              <binary>AAAAAABAv0AAAAAAAJTBQAAAAAAAcJdA</binary>\n"
                + "            </binaryDataArray>\n"
                + "          </binaryDataArrayList>\n"
                + "        </spectrum>\n";
        }

        static void TryDelete(string path)
        {
            try
            {
                if (!string.IsNullOrEmpty(path) && File.Exists(path))
                    File.Delete(path);
            }
            catch
            {
            }
        }
    }
}
