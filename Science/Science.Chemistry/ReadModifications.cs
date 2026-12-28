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
using System.Diagnostics;
using System.IO;
using System.Reflection;
using System.Xml.Linq;

namespace Science.Chemistry
{
    public static class ReadModifications
    {
        public static List<Modifications> ReadMods(string unimodPath = null)
        {
            List<Modifications> allmods = new List<Modifications>();

            try
            {
                var path = ResolveUnimodPath(unimodPath);
                XElement xelement = XElement.Load(path);

                IEnumerable<XElement> mods = xelement.Elements("modifications");

                IEnumerable<XElement> mod = mods.Elements("mod");

                foreach (var md in mod)
                {
                    IEnumerable<XElement> specificity = md.Elements("specificity");

                    List<String> spefs = new List<String>();

                    foreach (var sp in specificity)
                    {
                        spefs.Add(sp.Attribute("site").Value);
                    }

                    allmods.Add(new Modifications()
                    {
                        InterimName = md.Attribute("title").Value,
                        Description = md.Attribute("full_name").Value,
                        Monomass = Convert.ToDouble(md.Element("delta").Attribute("mono_mass").Value),
                        Sites = spefs
                    });
                }
            }
            catch (Exception ex)
            {
                Trace.WriteLine("ReadModifications.ReadMods failed: " + ex.Message + "  Stack trace" + ex.StackTrace);
            }
            return allmods;
        }

        static string ResolveUnimodPath(string unimodPath)
        {
            if (!string.IsNullOrWhiteSpace(unimodPath) && File.Exists(unimodPath))
                return unimodPath;

            if (File.Exists("unimod_mod.xml"))
                return "unimod_mod.xml";

            var directory = Path.GetDirectoryName(Assembly.GetExecutingAssembly().Location);
            if (!string.IsNullOrEmpty(directory))
            {
                var besideAssembly = Path.Combine(directory, "unimod_mod.xml");
                if (File.Exists(besideAssembly))
                    return besideAssembly;
            }

            return "unimod_mod.xml";
        }
    }
}
