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
using System.Linq;
using System.Xml.Serialization;
using System.IO;
using Ionic.Zip;

namespace Science.Chemistry
{
    public class MassValuesModel
    {
        // based on: http://www.yoda.arachsys.com/csharp/singleton.html
        static readonly MassValuesModel instance = new MassValuesModel();
 
        // Explicit static constructor to tell C# compiler
        // not to mark type as beforefieldinit
        static MassValuesModel()
        {
            
        }

        /// <summary>
        /// Opens MassValues.zip from an embedded resource, or from a file next to this assembly.
        /// Does not use WPF pack URIs so this library can load in a console or test host.
        /// </summary>
        static Stream OpenMassValuesZipStream()
        {
            var assembly = typeof(MassValuesModel).Assembly;
            var resourceName = assembly.GetManifestResourceNames()
                .FirstOrDefault(n => n.EndsWith("MassValues.zip", StringComparison.OrdinalIgnoreCase));
            if (resourceName != null)
            {
                var embedded = assembly.GetManifestResourceStream(resourceName);
                if (embedded != null)
                    return embedded;
            }

            var directory = Path.GetDirectoryName(assembly.Location);
            if (!string.IsNullOrEmpty(directory))
            {
                var besideAssembly = Path.Combine(directory, "MassValues.zip");
                if (File.Exists(besideAssembly))
                    return File.OpenRead(besideAssembly);
            }

            throw new FileNotFoundException(
                "MassValues.zip was not found as an embedded resource or next to Science.Chemistry.dll.");
        }

        MassValuesModel()
        {
            using (var zipStream = OpenMassValuesZipStream())
            using (var zip1 = ZipFile.Read(zipStream))
            {
                if (zip1.Any(f => f.FileName == "AminoAcids.xml")) 
                {
                    using (MemoryStream m = new MemoryStream())
                    {
                        zip1["AminoAcids.xml"].Extract(m);
                        AminoAcids = new List<AminoAcid>(XMLUtility<List<AminoAcid>>.Read(m));
                    }
                }
                else
                {
                    AminoAcids = new List<AminoAcid>();
                }

                if (zip1.Any(f => f.FileName == "AtomIsotopes.xml"))
                {
                    using (MemoryStream m = new MemoryStream())
                    {
                        zip1["AtomIsotopes.xml"].Extract(m);
                        AtomIsotopes = new List<AtomIsotope>(XMLUtility<List<AtomIsotope>>.Read(m));
                    }
 
                }
                else
                {
                    AtomIsotopes = new List<AtomIsotope>();
                }

                if (zip1.Any(f => f.FileName == "FragmentTypes.xml"))
                {
                    using (MemoryStream m = new MemoryStream())
                    {
                        zip1["FragmentTypes.xml"].Extract(m);
                        FragmentTypes = new List<FragmentType>(XMLUtility<List<FragmentType>>.Read(m));
                    }
                }
                else
                {
                    FragmentTypes = new List<FragmentType>();
                }

                if (zip1.Any(f => f.FileName == "InstrumentFragmentXRefs.xml"))
                {
                    using (MemoryStream m = new MemoryStream())
                    {
                        zip1["InstrumentFragmentXRefs.xml"].Extract(m);
                        InstrumentFragmentXRefs = new List<InstrumentFragmentXRef>(XMLUtility<List<InstrumentFragmentXRef>>.Read(m));
                    }
                }
                else
                {
                    InstrumentFragmentXRefs = new List<InstrumentFragmentXRef>();
                }


                if (zip1.Any(f => f.FileName == "Instruments.xml"))
                {
                    using (MemoryStream m = new MemoryStream())
                    {
                        zip1["Instruments.xml"].Extract(m);
                        Instruments = new List<Instrument>(XMLUtility<List<Instrument>>.Read(m));
                    }
                }
                else
                {
                    Instruments = new List<Instrument>();
                }
            }
 
        }
 
        public static MassValuesModel Instance
        {
            get
            {
                return instance;
            }
        }

        public List<AminoAcid> AminoAcids = new List<AminoAcid>();
        public List<AtomIsotope> AtomIsotopes = new List<AtomIsotope>();
        public List<FragmentType> FragmentTypes = new List<FragmentType>();
        public List<InstrumentFragmentXRef> InstrumentFragmentXRefs = new List<InstrumentFragmentXRef>();
        public List<Instrument> Instruments = new List<Instrument>();
 
        //public bool SaveChanges()
        //{   
        //    using (ZipFile zip = new ZipFile())
        //    {
        //        using (var m = new MemoryStream())
        //        {
        //            XMLUtility<List<AminoAcid>>.Write(AminoAcids.ToList(), m);
        //            zip.AddEntry("AminoAcids.xml", m);
        //            zip.Save(Path.Combine(App.DataPath, "MassValuesModel.zip"));
        //        }
 
        //        using (var m = new MemoryStream())
        //        {
        //            XMLUtility<List<AtomIsotope>>.Write(AtomIsotopes.ToList(), m);
        //            zip.AddEntry("AtomIsotopes.xml", m);
        //            zip.Save(Path.Combine(App.DataPath, "MassValuesModel.zip"));
        //        }
 
        //        using (var m = new MemoryStream())
        //        {
        //            XMLUtility<List<FragmentType>>.Write(FragmentTypees.ToList(), m);
        //            zip.AddEntry("FragmentTypees.xml", m);
        //            zip.Save(Path.Combine(App.DataPath, "MassValuesModel.zip"));
        //        }
 
        //        using (var m = new MemoryStream())
        //        {
        //            XMLUtility<List<InstrumentFragmentXRef>>.Write(InstrumentFragmentXRefs.ToList(), m);
        //            zip.AddEntry("InstrumentFragmentXRefs.xml", m);
        //            zip.Save(Path.Combine(App.DataPath, "MassValuesModel.zip"));
        //        }
 
        //        using (var m = new MemoryStream())
        //        {
        //            XMLUtility<List<Instrument>>.Write(Instruments.ToList(), m);
        //            zip.AddEntry("Instruments.xml", m);
        //            zip.Save(Path.Combine(App.DataPath, "MassValuesModel.zip"));
        //        }
 
        //    }
 
        //    return true;
        //}
    }
 
    //[Serializable]
    [System.Diagnostics.DebuggerDisplay("{Name}")]
    public class AminoAcid
    {
        public string Name { get; set; }
        public string Symbol { get; set; }
        public string Abbreviation { get; set; }
        public string Composition { get; set; }
    }
 
 
    //[Serializable]
    public class AtomIsotope
    {
        public string Symbol { get; set; }
        public string IsoSymbol { get; set; }
        public string Name { get; set; }
        public double Mass { get; set; }
        public double Abundance { get; set; }
    }


    public class FragmentType
    {
        public int FragmentTypeID { get; set; }
        public string FragmentClass { get; set; }
        public string Label { get; set; }
        public string Composition { get; set; }
        public string MatchExpression { get; set; }
        public string Terminus { get; set; }
        public IEnumerable<Instrument> Instruments
        {
            get
            {
                return from i in MassValuesModel.Instance.Instruments
                       join x in MassValuesModel.Instance.InstrumentFragmentXRefs on i.InstrumentID equals x.InstrumentID
                       where x.FragmentTypeID == this.FragmentTypeID
                       select i;
            }
        }
    }
 
    public partial class InstrumentFragmentXRef
    {
        public int InstrumentID { get; set; }
        public int FragmentTypeID { get; set; }
 
        //[XmlElement("Instrument")]
        //internal string _Instrument { get; set; }
 
        //[XmlIgnore]
        //public Instrument Instrument
        //{
        //    get
        //    {
        //        return MassValuesModel.Instance.Instruments.Where(o => o.ID == this._Instrument).FirstOrDefault();
        //    }
 
        //    set
        //    {
        //        _Instrument = value.ID;
        //    }
        //}
 
        //[XmlElement("Prefix")]
        //internal int _Prefix { get; set; }
 
        //[XmlIgnore]
        //public AminoAcid Prefix
        //{
        //    get
        //    {
        //        return MassValuesModel.Instance.AminoAcides.Where(o => o.ID == this._Prefix).FirstOrDefault();
        //    }
 
        //    set
        //    {
        //        _Prefix = value.ID;
        //    }
        //}
 
        //[XmlElement("Destination")]
        //internal byte? _Destination { get; set; }
 
        //[XmlIgnore]
        //public FragmentType Destination
        //{
        //    get
        //    {
        //        return MassValuesModel.Instance.FragmentTypes.Where(o => o.ID == this._Destination).FirstOrDefault();
        //    }
 
        //    set
        //    {
        //        _Destination = value.ID;
        //    }
        //}
 
        //[XmlElement("Source")]
        //internal byte? _Source { get; set; }
 
        //[XmlIgnore]
        //public FragmentType Source
        //{
        //    get
        //    {
        //        return MassValuesModel.Instance.FragmentTypees.Where(o => o.ID == this._Source).FirstOrDefault();
        //    }
 
        //    set
        //    {
        //        _Source = value.ID;
        //    }
        //}
 
    }
 
    //[Serializable]
    public class Instrument
    {
        public int InstrumentID { get; set; }
        public string InstrumentName { get; set; }

        public IEnumerable<FragmentType> FragmentTypes
        {
            get
            {
                return from f in MassValuesModel.Instance.FragmentTypes
                       join x in MassValuesModel.Instance.InstrumentFragmentXRefs on f.FragmentTypeID equals x.FragmentTypeID
                       where x.InstrumentID == this.InstrumentID
                       select f;
            }
        }
    }
 
    public sealed class XMLUtility<T>
    {
        // Based on http://www.codeproject.com/KB/XML/XMLSupport.aspx
        
        public static T Read(Stream theStream)
        {
            XmlSerializer xs = new XmlSerializer(typeof(T));
            theStream.Position = 0;
            return (T)xs.Deserialize(theStream);
        }
 
        public static void Write(T xmlObject, Stream theStream)
        {
            XmlSerializer xs = new XmlSerializer(typeof(T));
            xs.Serialize(theStream, xmlObject);
            theStream.Position = 0;
        }
    }
}
