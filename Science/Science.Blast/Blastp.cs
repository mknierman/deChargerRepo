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
using System.Text;
//using CommonClasses;

namespace Science.Blast
{
    public class BlastP
    {
        /// <summary>
        /// Create a blast database based on sequence and sequenceid.
        /// Paths come from <see cref="BlastOptions"/>; %AppData%\DeCharger is never wiped.
        /// </summary>
        public static bool CreateBlastDatabase(StringBuilder stringbuilder)
        {
            return new BlastClient().CreateDatabase(stringbuilder);
        }

        //static bool Iwasnothere;
        //static List<clsBlastpResults> lstBlastresults = new List<clsBlastpResults>();


        /// <summary>
        /// Creates the special Blast specific input format for a query
        /// </summary>
        /// <param name="sequences"></param>
        ///// <returns></returns>
        //public Dictionary<Guid, string> BuildQuery(IEnumerable<string> searchTags)
        //{
        //    var hashcodesforblastsequences = new Dictionary<Guid, string>();
        //    StringBuilder stringbuilderlocal = new StringBuilder();
        //    Guid localhashcode = new Guid();
        //    string reversestring = string.Empty;
        //    Guid.NewGuid();

        //    foreach (var s in searchTags)
        //    {
        //        localhashcode = Guid.NewGuid();
        //        hashcodesforblastsequences.Add(localhashcode, s);
        //        stringbuilderlocal.Append(">" + localhashcode + "\n" + s + "\n");
        //        reversestring = ReverseString.Reverse(s);
        //        localhashcode = Guid.NewGuid();
        //        hashcodesforblastsequences.Add(localhashcode, reversestring);
        //        stringbuilderlocal.Append(">" + localhashcode + "\n" + reversestring + "\n");
        //    }

        //    return hashcodesforblastsequences;
        //}



        /// <summary>
        /// Search the blast database for results
        /// </summary>
        /// <param name="query">Special Blast format</param>
        /// <returns></returns>
        public static List<clsBlastpResults> BlastQueryResults(StringBuilder query)
        {
            return new BlastClient().Query(query);
        }
    }

    public class clsFileType
    {
        public enum MSFileType
        {
            Agilent,
            Thermo,
            None
        }

        public Dictionary<MSFileType, double> FileType
        {
            get;
            set;
        }
    }


    /// <summary>
    /// All the blastp results in a class
    /// </summary>
    public class clsBlastpResults
    {
        /// <summary>
        /// Query String
        /// </summary>
        public string BlastString
        {
            get;
            set;
        }

        /// <summary>
        /// Actual Protein Sequence
        /// </summary>
        public string Sequence
        {
            get;
            set;
        }

        /// <summary>
        /// SequenceID for the query is specified
        /// </summary>
        public string QuerySequenceID
        {
            get;
            set;
        }

        /// <summary>
        /// Accession of the Protein created by the indexed database.
        /// </summary>
        public string SubjectSequenceID
        {
            get;
            set;
        }

        /// <summary>
        /// How identical is the query string to the database match
        /// </summary>
        public double PercentageIdenticalMatch
        {
            get;
            set;
        }

        /// <summary>
        /// Length of the query which is identical to the matched sequence
        /// </summary>
        public int AlignmentLength
        {
            get;
            set;
        }

        /// <summary>
        /// Difference between the query length and the matched part of the sequence
        /// </summary>
        public int NumberofMismatches
        {
            get;
            set;
        }

        /// <summary>
        /// Number of Gap openings
        /// </summary>
        public int GapOpen
        {
            get;
            set;
        }

        /// <summary>
        /// Start position of the query within the query term which is actually matched to the sequence
        /// </summary>
        public int QueryStart
        {
            get;
            set;
        }

        /// <summary>
        /// End position of the query within the query term which is actually matched to the sequence
        /// </summary>
        public int QueryEnd
        {
            get;
            set;
        }

        public string Parentz_s
        {
            get;
            set;
        }

        /// <summary>
        /// The start position in the Sequence which is matched to the Query
        /// </summary>
        public int SequenceStart
        {
            get;
            set;
        }

        /// <summary>
        /// The end position in the Sequence which is matched to the Query
        /// </summary>
        public int SequenceEnd
        {
            get;
            set;
        }

        /// <summary>
        /// The probability of the query not be a match to the sequence.
        /// The lower the expectvalue, the better is the query a match to the sequence.
        /// </summary>
        public double Expectvalue
        {
            get;
            set;
        }

        /// <summary>
        /// Don't know what this is
        /// </summary>
        public double BitScore
        {
            get;
            set;
        }
    }
}



#region Unused code
/// <summary>
/// Unused code
/// </summary>
//startInfo.WindowStyle = System.Diagnostics.ProcessWindowStyle.Hidden;
//Get the assembly information
//System.Diagnostics.Process proc1 = System.Diagnostics.Process.Start("cmd", ClickOnceLocation + "blastp.exe " + "-help");
//startInfo.FileName = "blastp.exe";
//startInfo.Arguments = "-help"; //" -query @tempFile -evalue 200 -max_target_seqs 100 -comp_based_stats 0 -db e:\blast_index\bdb -task blastp-short -num_threads 12 -outfmt 10 ";/// /C copy /b Image1.jpg + Archive.rar Image2.jpg";
//startInfo.LoadUserProfile = true;
//string allthevariables = string.Join(",", startInfo.EnvironmentVariables.Values);
//startInfo.Domain = 
//process.StartInfo = startInfo;
//process.Start();
//string output = process.StandardOutput.ReadToEnd();
//process.WaitForExit();
//StreamReader reader = process.StandardOutput;
//string result = reader.ReadToEnd();
//process.Start("cmd", "/C copy c:\\file.txt lpt1");

/// <summary>
/// Gets the blast results based on the database created and the query
/// </summary>
/// <param name="SearchString"></param>
/// <param name="database"></param>
/// <param name="stringbuilder"></param>
/// <param name="threadcount"></param>
/// <returns></returns>
//public static List<clsBlastpResults> GetBlastResuls(BlastCommands blastcmd, string SearchString, StringBuilder stringbuilder, int threadcount = 1)
//{
//    List<clsBlastpResults> Alltheresults = new List<clsBlastpResults>();
//    try
//    {

//        ///Current Assembly information
//        System.Reflection.Assembly assemblyInfo = System.Reflection.Assembly.GetExecutingAssembly();

//        //Location is where the assembly is run from 
//        string assemblyLocation = assemblyInfo.Location;

//        //CodeBase is the location of the ClickOnce deployment files
//        Uri uriCodeBase = new Uri(assemblyInfo.CodeBase);

//        string ClickOnceLocation = Path.GetDirectoryName(uriCodeBase.LocalPath.ToString()) + "\\Executables\\";// Location for the clickonce
//        string filePath = ClickOnceLocation + "blastp.exe"; //Current file path

//        using (StreamWriter outfile = new StreamWriter(ClickOnceLocation + @"\AllTxtFiles.txt"))
//        {
//            outfile.Write(stringbuilder.ToString());
//        }

//        BlastCommands blstcmd = new BlastCommands();
//        blstcmd = BlastCommands.CreateDatabase;
//        ExecuteBlastCommand(blstcmd);

//        Alltheresults.Add(new clsBlastpResults()
//        {
//            BlastString = ExecuteBlastCommand(blstcmd),
//            Sequence = "Nothing"
//        });
//    }
//    catch (Exception ex)
//    {
//        Alltheresults.Add(new clsBlastpResults
//        {
//            Sequence = ex.Message + "\t" + ex.StackTrace,
//            BlastString = ex.Message + "\t" + ex.StackTrace
//        });
//    }
//    return Alltheresults;
//}

/// <summary>
/// Execute all the blast commands based on the enum value
/// </summary>
/// <param name="blstcmds"></param>
//static string ExecuteBlastCommand(BlastCommands blstcmds, string query = "") ///, List<FASTA> lstFASTA)
//{
//    string output = string.Empty;
//    ///Current Assembly information
//    System.Reflection.Assembly assemblyInfo = System.Reflection.Assembly.GetExecutingAssembly();

//    //Location is where the assembly is run from 
//    string assemblyLocation = assemblyInfo.Location;

//    //CodeBase is the location of the ClickOnce deployment files
//    Uri uriCodeBase = new Uri(assemblyInfo.CodeBase);

//    string ClickOnceLocation = Path.GetDirectoryName(uriCodeBase.LocalPath.ToString()) + "\\Executables\\";

//    string filePath = ClickOnceLocation + "blastp.exe"; //Current file path

//    return output;
//}

//public enum BlastCommands
//{
//    CreateDatabase,
//    Query
//}

//string SearchString
//{
//    get;
//    set;
//}

//int ThreadCound
//{
//    get;
//    set;
//}

//FileInfo database
//{
//    get;
//    set;
//}
#endregion
