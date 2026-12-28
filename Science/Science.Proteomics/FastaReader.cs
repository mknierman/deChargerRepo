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
using System.IO;
using System.Text;

namespace Science.Proteomics
{
    public sealed class FastaRecord
    {
        public string Accession { get; set; }

        public string Description { get; set; }

        public string Sequence { get; set; }

        public string SequenceId { get; set; }

        public string Species { get; set; }

        string _isoSequenceJ;
        string _isoSequenceBlast;

        public string ModifiedSequenceforJ
        {
            get
            {
                if (Sequence == null)
                    return string.Empty;
                if (_isoSequenceJ == null)
                    _isoSequenceJ = Sequence.ModifiedSequenceforJ();
                return _isoSequenceJ;
            }
        }

        public string ModifiedSequenceforBlast
        {
            get
            {
                if (Sequence == null)
                    return string.Empty;
                if (_isoSequenceBlast == null)
                    _isoSequenceBlast = Sequence.MakeBlastNeutral();
                return _isoSequenceBlast;
            }
        }
    }

    public static class FastaReader
    {
        public static List<FastaRecord> Read(string path)
        {
            if (string.IsNullOrWhiteSpace(path))
                throw new ArgumentException("A FASTA path is required.", "path");
            if (!File.Exists(path))
                throw new FileNotFoundException("FASTA file was not found.", path);

            using (var reader = new StreamReader(path))
                return Parse(reader);
        }

        public static List<FastaRecord> Parse(TextReader reader)
        {
            if (reader == null)
                throw new ArgumentNullException("reader");

            var records = new List<FastaRecord>();
            FastaRecord current = null;
            var sequence = new StringBuilder();
            string line;
            while ((line = reader.ReadLine()) != null)
            {
                if (line.StartsWith(">"))
                {
                    AddCurrent(records, current, sequence);
                    current = ParseHeader(line);
                    sequence.Clear();
                }
                else if (current != null)
                {
                    for (int i = 0; i < line.Length; i++)
                    {
                        char c = line[i];
                        if (!char.IsWhiteSpace(c) && !char.IsDigit(c))
                            sequence.Append(c);
                    }
                }
            }

            AddCurrent(records, current, sequence);
            return records;
        }

        public static StringBuilder ToBlastDatabase(IEnumerable<FastaRecord> records)
        {
            if (records == null)
                throw new ArgumentNullException("records");

            var builder = new StringBuilder();
            foreach (var record in records)
            {
                if (record == null || string.IsNullOrEmpty(record.Sequence))
                    continue;
                builder.Append('>');
                builder.Append(record.SequenceId);
                builder.Append('\n');
                builder.Append(record.ModifiedSequenceforBlast);
                builder.Append('\n');
            }
            return builder;
        }

        static void AddCurrent(List<FastaRecord> records, FastaRecord current, StringBuilder sequence)
        {
            if (current == null)
                return;
            current.Sequence = sequence.ToString();
            records.Add(current);
        }

        static FastaRecord ParseHeader(string line)
        {
            var header = line.Substring(1).Trim();
            string accession = header;
            string description = string.Empty;
            int space = header.IndexOfAny(new[] { ' ', '\t' });
            if (space >= 0)
            {
                accession = header.Substring(0, space);
                description = header.Substring(space + 1).Trim();
            }

            return new FastaRecord
            {
                Accession = accession,
                Description = description,
                SequenceId = Guid.NewGuid().ToString(),
                Species = string.Empty
            };
        }
    }
}
