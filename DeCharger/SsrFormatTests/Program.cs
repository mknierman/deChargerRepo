using System;
using System.IO;
using System.Xml.Serialization;
using MSViewer.Classes;

namespace SsrFormatTests
{
    /// <summary>
    /// Round-trip checks for SSR v4 stamping and LabileLossMapping persistence.
    /// </summary>
    internal static class Program
    {
        private static int failures;

        private static int Main()
        {
            SaveStampsVersion4EvenWhenPersistedUserSettingIs3();
            SaveAndReopenPreservesLabileLossMappingTrue();
            Version3LoadForcesLabileLossMappingFalse();

            if (failures == 0)
            {
                Console.WriteLine("All SSR format tests passed.");
                return 0;
            }

            Console.WriteLine(failures + " SSR format test(s) failed.");
            return 1;
        }

        private static void SaveStampsVersion4EvenWhenPersistedUserSettingIs3()
        {
            const string name = "SaveStampsVersion4EvenWhenPersistedUserSettingIs3";
            try
            {
                // Simulate an upgraded profile whose User-scoped setting is still 3.
                int persistedUserSetting = 3;
                int stamped = SsrWorkspaceFormat.SaveVersion;

                AssertEqual(name, 4, SsrWorkspaceFormat.CurrentVersion);
                AssertEqual(name, 4, stamped);
                if (stamped == persistedUserSetting)
                    Fail(name, "save version followed the persisted user setting " + persistedUserSetting);
                else
                    Pass(name);
            }
            catch (Exception ex)
            {
                Fail(name, ex.ToString());
            }
        }

        private static void SaveAndReopenPreservesLabileLossMappingTrue()
        {
            const string name = "SaveAndReopenPreservesLabileLossMappingTrue";
            string path = Path.Combine(Path.GetTempPath(), "ssr-v4-labile-roundtrip.ssr.xml");
            try
            {
                var saved = new SearchSummary();
                saved.VersionNumber = SsrWorkspaceFormat.SaveVersion;
                saved.CurrentSettings = new Settings();
                saved.CurrentSettings.LabileLossMapping = true;
                saved.SpectralDataFilename = "labile-roundtrip.raw";

                Serialize(path, saved);
                SearchSummary loaded = Deserialize(path);
                SsrWorkspaceFormat.ApplyLoadVersionContract(loaded);

                AssertEqual(name, 4, loaded.VersionNumber);
                if (loaded.CurrentSettings == null)
                    Fail(name, "CurrentSettings missing after reopen");
                else if (!loaded.CurrentSettings.LabileLossMapping)
                    Fail(name, "LabileLossMapping was false after save and reopen");
                else
                    Pass(name);
            }
            catch (Exception ex)
            {
                Fail(name, ex.ToString());
            }
            finally
            {
                TryDelete(path);
            }
        }

        private static void Version3LoadForcesLabileLossMappingFalse()
        {
            const string name = "Version3LoadForcesLabileLossMappingFalse";
            string path = Path.Combine(Path.GetTempPath(), "ssr-v3-labile-roundtrip.ssr.xml");
            try
            {
                var saved = new SearchSummary();
                saved.VersionNumber = 3;
                saved.CurrentSettings = new Settings();
                saved.CurrentSettings.LabileLossMapping = true;

                Serialize(path, saved);
                SearchSummary loaded = Deserialize(path);
                SsrWorkspaceFormat.ApplyLoadVersionContract(loaded);

                if (loaded.CurrentSettings != null && loaded.CurrentSettings.LabileLossMapping)
                    Fail(name, "v3 load kept LabileLossMapping true; migration should force false");
                else
                    Pass(name);
            }
            catch (Exception ex)
            {
                Fail(name, ex.ToString());
            }
            finally
            {
                TryDelete(path);
            }
        }

        private static void Serialize(string path, SearchSummary summary)
        {
            var serializer = new XmlSerializer(typeof(SearchSummary));
            using (var fs = new FileStream(path, FileMode.Create, FileAccess.Write))
            {
                serializer.Serialize(fs, summary);
            }
        }

        private static SearchSummary Deserialize(string path)
        {
            var serializer = new XmlSerializer(typeof(SearchSummary));
            using (var fs = new FileStream(path, FileMode.Open, FileAccess.Read))
            {
                return (SearchSummary)serializer.Deserialize(fs);
            }
        }

        private static void AssertEqual(string name, int expected, int actual)
        {
            if (expected != actual)
                throw new InvalidOperationException(name + ": expected " + expected + ", got " + actual);
        }

        private static void Pass(string name)
        {
            Console.WriteLine("PASS " + name);
        }

        private static void Fail(string name, string detail)
        {
            failures++;
            Console.WriteLine("FAIL " + name + ": " + detail);
        }

        private static void TryDelete(string path)
        {
            try
            {
                if (File.Exists(path))
                    File.Delete(path);
            }
            catch
            {
            }
        }
    }
}
