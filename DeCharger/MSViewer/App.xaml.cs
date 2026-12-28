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
using System.Configuration;
using System.Data;
using System.Linq;
using System.Reflection;
using System.IO;
using System.Windows;
using System.Windows.Controls;
using System.Windows.Threading;
using MSViewer.Controls;
using MSViewer.Classes;
using System.Text;
using System.Collections.Specialized;
using System.Diagnostics;
//using CommonClasses;


namespace MSViewer
{
    /// <summary>
    /// Interaction logic for App.xaml
    /// </summary>

    public partial class App : Application
    {
        public static System.Diagnostics.EventLog Log;


        private void Application_DispatcherUnhandledException(object sender,
                               System.Windows.Threading.DispatcherUnhandledExceptionEventArgs e)
        {

        }

        // [Microsoft.VisualStudio.TestTools.UnitTesting.TestMethod]
        public App()
        {
            if (EventLog.SourceExists("Application"))
                Log = new EventLog("Application", Environment.MachineName, "Application");

            //NBug.Settings.HandleProcessCorruptedStateExceptions = true;
            //AppDomain.CurrentDomain.UnhandledException += NBug.Handler.UnhandledException;
            Application.Current.DispatcherUnhandledException += Dispatcher_UnhandledException;
            AppDomain.CurrentDomain.UnhandledException += CurrentDomain_UnhandledException;
        }

        public static string Laststacktrace
        {
            get;
            set;
        }

        public static string CurrentScanActivationType
        {
            get;
            set;
        }


        /// <summary>
        /// Property which gets the current visibility of BYIons based on the Current Activation Type
        /// </summary>
        public static Visibility DisplayBYIons
        {
            get
            {
                if (CurrentScanActivationType != null)
                {
                    if (CurrentScanActivationType.ToUpper().Contains("HCD")) ///If the activation type is HCD then should check if there is any other activation type
                    {
                        if (CurrentScanActivationType.ToUpper().Contains(",")) ///If it has another activation type then should
                        {
                            return Visibility.Visible;
                        }
                        return Visibility.Collapsed; /// If the activation type is only HCD then should not show BYIons
                    }
                    return Visibility.Visible; ///If the activation type is not HCD should display BYIons
                }
                return Visibility.Collapsed;
            }
        }

        /// <summary>
        /// Property which gets the current visibility of CZIons based on the Current Activation Type
        /// </summary>
        public static Visibility DisplayCZIons
        {
            get
            {
                if (CurrentScanActivationType != null)
                {
                    if (CurrentScanActivationType.ToUpper().Contains("HCD")) ///If the activation type is HCD then should check if there is any other activation type
                    {
                        if (CurrentScanActivationType.ToUpper().Contains(",")) ///If it has another activation type then should
                        {
                            return Visibility.Collapsed;
                        }
                        return Visibility.Visible; /// If the activation type is only HCD then should not show BYIons
                    }
                    return Visibility.Collapsed; ///If the activation type is not HCD should display BYIons
                }
                return Visibility.Collapsed;
            }
        }

        public static bool EnabledCZIons
        {
            get
            {
                if (CurrentScanActivationType != null)
                {
                    if (CurrentScanActivationType.ToUpper().Contains("HCD")) ///If the activation type is HCD then should check if there is any other activation type
                    {
                        if (CurrentScanActivationType.ToUpper().Contains(",")) ///If it has another activation type then should
                        {
                            return false;
                        }
                        return true; /// If the activation type is only HCD then should not show BYIons
                    }
                    return false; ///If the activation type is not HCD should display BYIons
                }
                return false;
            }
        }

        public static string AssemblyLocation
        {
            get;
            set;
        }

        public static string ScanNumber
        {
            get;
            set;
        }

        public static SearchSummary SequenceSearchListSSRXML
        {
            get;
            set;
        }

        public static double SSRXMLMatchTolerancePPM
        {
            get;
            set;
        }

        public static double SSRXMLMassTolerancePPM
        {
            get;
            set;
        }


        public static bool SaveorNot
        {
            get;
            set;
        }

        public static bool LoadSpecies
        {
            get;
            set;
        }

        public static List<Species> DistinctSpecies
        {
            get
            {
                return distinctspecies;
            }
            set
            {
                distinctspecies = value;

            }
        }

        public static clsParentInfo ParentDetails
        {
            get;
            set;
        }

        public static string ActivationType
        {
            get;
            set;
        }


        public static string AppVersion
        {
            get;
            set;
        }

        public bool PPmerrorplot
        {
            get;
            set;
        }

        public static bool PPMErrorPlot
        {
            get;
            set;
        }

        public static List<ModificationList> AllValidationModifications
        {
            get;
            set;
        }

        //public static List<ModificationsListAminoAcid> AllValidationModificationAminoAcids
        //{
        //    get;
        //    set;
        //}

        //public static Dictionary<ModificationList, List<string>> AllValidationModificationAminoAcids
        //{
        //    get;
        //    set;
        //}

        //public enum MSFileType
        //{
        //    Agilent,
        //    Raw
        //}

        private static List<Species> distinctspecies;

        private static List<FASTA> lstfasta;

        public static List<FASTA> lstFasta
        {
            get
            {
                return lstfasta;
            }
            set
            {
                lstfasta = value;
            }
        }


        public static ModificationList EditMod
        {
            get;
            set;
        }


        public static string FASTAName
        {
            get;
            set;
        }

        public static StringBuilder FirstTwentyFasta
        {
            get;
            set;
        }

        public static string email
        {
            get;
            set;
        }

        public static string timeduration
        {
            get;
            set;
        }

        public static StringDictionary strDictionary
        {
            get;
            set;
        }

        public static List<Science.Chemistry.Modifications> uniMods
        {
            get;
            set;
        }


        void Dispatcher_UnhandledException(object sender, DispatcherUnhandledExceptionEventArgs e)
        {
            try
            {
                ShowFatalErrorDialog(e != null ? e.Exception : null, "UI thread");
            }
            catch (Exception dialogEx)
            {
                try
                {
                    MessageBox.Show(
                        FormatFatalError(e != null ? e.Exception : null) + Environment.NewLine + Environment.NewLine +
                        "The error dialog failed: " + dialogEx.GetType().FullName + ": " + dialogEx.Message,
                        "Fatal Error: Please help us improve DeCharger",
                        MessageBoxButton.OK,
                        MessageBoxImage.Error);
                }
                catch
                {
                }
            }

            if (e != null)
                e.Handled = true;
        }

        void CurrentDomain_UnhandledException(object sender, UnhandledExceptionEventArgs e)
        {
            Exception ex = e != null ? e.ExceptionObject as Exception : null;
            Action show = () =>
            {
                try
                {
                    ShowFatalErrorDialog(ex, "background thread");
                }
                catch
                {
                    try
                    {
                        MessageBox.Show(FormatFatalError(ex), "Uncaught Thread Exception",
                                        MessageBoxButton.OK, MessageBoxImage.Error);
                    }
                    catch
                    {
                    }
                }
            };

            try
            {
                if (Dispatcher != null && !Dispatcher.CheckAccess())
                    Dispatcher.Invoke(show);
                else
                    show();
            }
            catch
            {
                try { show(); } catch { }
            }
        }

        internal static string FatalErrorLogPath
        {
            get
            {
                var dir = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "DeCharger");
                return Path.Combine(dir, "fatal-errors.log");
            }
        }

        internal static string FormatFatalError(Exception ex)
        {
            var sb = new StringBuilder();
            sb.AppendLine("Time: " + DateTime.Now.ToString("yyyy-MM-dd HH:mm:ss"));
            try
            {
                var asm = Assembly.GetEntryAssembly();
                if (asm != null)
                    sb.AppendLine("Assembly: " + asm.FullName);
            }
            catch
            {
            }

            if (!string.IsNullOrWhiteSpace(FileName))
                sb.AppendLine("File: " + FileName);
            if (!string.IsNullOrWhiteSpace(ScanNumber))
                sb.AppendLine("Scan: " + ScanNumber);

            if (ex == null)
            {
                sb.AppendLine("Type: (unknown)");
                sb.AppendLine("Message: The application reported a fatal error with no exception object.");
                sb.AppendLine("Stack trace:");
                sb.AppendLine(string.IsNullOrWhiteSpace(Laststacktrace) ? "(no stack trace)" : Laststacktrace);
                return sb.ToString();
            }

            int depth = 0;
            for (Exception current = ex; current != null; current = current.InnerException)
            {
                if (depth > 0)
                {
                    sb.AppendLine();
                    sb.AppendLine("--- Inner exception ---");
                }

                sb.AppendLine("Type: " + (current.GetType().FullName ?? current.GetType().Name));
                sb.AppendLine("Message: " + (string.IsNullOrWhiteSpace(current.Message) ? "(no message)" : current.Message));
                sb.AppendLine("Stack trace:");
                if (!string.IsNullOrWhiteSpace(current.StackTrace))
                    sb.AppendLine(current.StackTrace);
                else if (depth == 0 && !string.IsNullOrWhiteSpace(Laststacktrace))
                    sb.AppendLine(Laststacktrace);
                else
                    sb.AppendLine("(no stack trace)");

                depth++;
                if (depth >= 8)
                    break;
            }

            if (sb.Length == 0)
                sb.AppendLine("Unknown fatal error.");

            return sb.ToString();
        }

        static string WriteFatalErrorLog(string details)
        {
            var path = FatalErrorLogPath;
            try
            {
                var dir = Path.GetDirectoryName(path);
                if (!string.IsNullOrEmpty(dir))
                    Directory.CreateDirectory(dir);

                File.AppendAllText(path, details + Environment.NewLine + "==========" + Environment.NewLine);
            }
            catch (Exception logEx)
            {
                try
                {
                    var fallback = Path.Combine(Path.GetTempPath(), "DeCharger-fatal-errors.log");
                    File.AppendAllText(fallback, details + Environment.NewLine + "Log write failed: " + logEx.Message + Environment.NewLine + "==========" + Environment.NewLine);
                    return fallback;
                }
                catch
                {
                    return path + " (write failed: " + logEx.Message + ")";
                }
            }

            try
            {
                if (Log != null)
                    Log.WriteEntry("Fatal DeCharger Exception:" + Environment.NewLine + details, EventLogEntryType.Error);
            }
            catch
            {
            }

            return path;
        }

        static void ShowFatalErrorDialog(Exception ex, string source)
        {
            var details = "Source: " + (source ?? "unknown") + Environment.NewLine + FormatFatalError(ex);
            Laststacktrace = ex != null ? ex.StackTrace : Laststacktrace;
            var logPath = WriteFatalErrorLog(details);

            var body = details;
            if (string.IsNullOrWhiteSpace(body))
                body = "A fatal error occurred, but no details were available.";

            body += Environment.NewLine + "Logged to: " + logPath;

            var window = new Window();
            window.Title = "Fatal Error: Please help us improve DeCharger";
            window.Width = 720;
            window.Height = 480;
            window.MinWidth = 480;
            window.MinHeight = 280;
            window.ResizeMode = ResizeMode.CanResize;
            window.WindowStartupLocation = WindowStartupLocation.CenterScreen;
            window.ShowInTaskbar = true;

            var root = new DockPanel { Margin = new Thickness(10) };

            var buttons = new StackPanel
            {
                Orientation = Orientation.Horizontal,
                HorizontalAlignment = HorizontalAlignment.Right,
                Margin = new Thickness(0, 8, 0, 0)
            };
            DockPanel.SetDock(buttons, Dock.Bottom);

            var copy = new Button { Content = "Copy details", Width = 110, Margin = new Thickness(0, 0, 8, 0), Padding = new Thickness(8, 2, 8, 2) };
            copy.Click += (s, args) =>
            {
                try { Clipboard.SetText(body); } catch { }
            };

            var close = new Button { Content = "Close", Width = 80, Padding = new Thickness(8, 2, 8, 2), IsDefault = true, IsCancel = true };
            close.Click += (s, args) => window.Close();

            buttons.Children.Add(copy);
            buttons.Children.Add(close);

            var text = new TextBox
            {
                Text = body,
                IsReadOnly = true,
                TextWrapping = TextWrapping.Wrap,
                VerticalScrollBarVisibility = ScrollBarVisibility.Auto,
                HorizontalScrollBarVisibility = ScrollBarVisibility.Auto,
                FontFamily = new System.Windows.Media.FontFamily("Consolas"),
                AcceptsReturn = true
            };

            root.Children.Add(buttons);
            root.Children.Add(text);
            window.Content = root;
            window.Show();
        }

        public static bool IsBeta
        {
            get
            {
                return Assembly.GetEntryAssembly().FullName.ToUpper().Contains("BETA");
            }
        }

        public static bool IsAlpha
        {
            get
            {
                return Assembly.GetEntryAssembly().FullName.ToUpper().Contains("ALPHA");
            }
        }



        public static string XMLFileName
        {
            get;
            set;
        }

        public static string FileName
        {
            get;
            set;
        }

        public static Science.Blast.clsFileType.MSFileType CurrentFileType
        {
            get;
            set;
        }

        private void Application_Startup(object sender, StartupEventArgs e)
        {
            Args = e.Args;
        }

        public static string[] Args
        {
            get;
            set;
        }

    }
}
