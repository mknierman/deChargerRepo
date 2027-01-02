using System;

namespace MSViewer.Classes
{
    /// <summary>
    /// SSR format version written by this build, plus the pre-labile load migration.
    /// Save stamping must not read User-scoped SequenceSearchFileVersion: that setting
    /// can remain 3 in an upgraded user.config and would reopen through the v3 path.
    /// </summary>
    public static class SsrWorkspaceFormat
    {
        /// <summary>
        /// Format version written into newly saved .ssr / .ssr.xml files.
        /// v4 is the first version that persists LabileLossMapping.
        /// </summary>
        public const int CurrentVersion = 4;

        /// <summary>
        /// Version stamped on save. Independent of any persisted user setting.
        /// </summary>
        public static int SaveVersion
        {
            get { return CurrentVersion; }
        }

        /// <summary>
        /// True for SSR versions written before the labile-loss contract.
        /// </summary>
        public static bool IsPreLabileVersion(int versionNumber)
        {
            return versionNumber == 1 || versionNumber == 2 || versionNumber == 3;
        }

        /// <summary>
        /// Apply the load-time version contract used by LoadWorkspace.
        /// v1/v2/v3 force LabileLossMapping false. v4+ keeps the serialized flag.
        /// </summary>
        public static void ApplyLoadVersionContract(SearchSummary sqssrlst)
        {
            if (sqssrlst == null)
                throw new ArgumentNullException("sqssrlst");

            if (IsPreLabileVersion(sqssrlst.VersionNumber))
                EnsurePreLabileMappingDefaults(sqssrlst);
        }

        /// <summary>
        /// Ensure CurrentSettings exists and LabileLossMapping is false for pre-labile workspaces.
        /// </summary>
        public static void EnsurePreLabileMappingDefaults(SearchSummary sqssrlst)
        {
            if (sqssrlst == null)
                throw new ArgumentNullException("sqssrlst");

            if (sqssrlst.CurrentSettings == null)
                sqssrlst.CurrentSettings = new Settings();

            // Pre-labile SSR never wrote this flag; treat missing/default as classic mapping.
            sqssrlst.CurrentSettings.LabileLossMapping = false;
        }
    }
}
