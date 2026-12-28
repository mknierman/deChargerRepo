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
using System.Threading;
using System.Threading.Tasks;

namespace Science.Proteomics
{
    /// <summary>
    /// Thread-count, ETA, and ordered parallel helpers for Auto Scan.
    /// </summary>
    public static class AutoScanConcurrency
    {
        public static int DefaultMaxThreads()
        {
            return Math.Max(1, Environment.ProcessorCount - 1);
        }

        public static int ClampMaxThreads(int requested)
        {
            if (requested <= 0)
                return DefaultMaxThreads();
            return Math.Max(1, requested);
        }

        public static string FormatProgress(int done, int total, DateTime startedUtc, string noun)
        {
            if (total <= 0)
                return noun;
            var text = done + "/" + total + " " + noun;
            if (done > 0 && done < total)
            {
                var elapsed = DateTime.UtcNow - startedUtc;
                var remainingTicks = (long)(elapsed.Ticks * ((total - done) / (double)done));
                if (remainingTicks > 0)
                {
                    var remaining = TimeSpan.FromTicks(remainingTicks);
                    text += ", ETA " + FormatEta(remaining);
                }
            }
            else if (done >= total)
            {
                text += ", done";
            }
            return text;
        }

        public static string FormatEta(TimeSpan remaining)
        {
            if (remaining.TotalHours >= 1)
                return ((int)remaining.TotalHours) + "h " + remaining.Minutes + "m";
            if (remaining.TotalMinutes >= 1)
                return remaining.Minutes + "m " + remaining.Seconds + "s";
            return Math.Max(1, remaining.Seconds) + "s";
        }

        /// <summary>
        /// Runs <paramref name="body"/> across items with a bounded thread count.
        /// Results are stored in input order. Cancellation keeps finished items
        /// and asks <paramref name="cancelledItem"/> for the rest. A body
        /// exception becomes <paramref name="errorItem"/> and does not stop others.
        /// </summary>
        public static TResult[] Map<TSource, TResult>(
            IList<TSource> items,
            int maxThreads,
            CancellationToken token,
            Func<TSource, int, TResult> body,
            Action<int, TResult> onCompleted,
            Action<int, int> progress,
            Func<TSource, int, TResult> cancelledItem,
            Func<TSource, int, Exception, TResult> errorItem)
        {
            if (items == null)
                throw new ArgumentNullException("items");
            if (body == null)
                throw new ArgumentNullException("body");

            var count = items.Count;
            var results = new TResult[count];
            var finished = new bool[count];
            var nextEmit = 0;
            var done = 0;
            var gate = new object();
            var threads = ClampMaxThreads(maxThreads);

            Action<int, TResult> store = (index, value) =>
            {
                lock (gate)
                {
                    results[index] = value;
                    finished[index] = true;
                    done++;
                    if (progress != null)
                        progress(done, count);
                    if (onCompleted == null)
                        return;
                    while (nextEmit < count && finished[nextEmit])
                    {
                        onCompleted(nextEmit, results[nextEmit]);
                        nextEmit++;
                    }
                }
            };

            var parallel = new ParallelOptions
            {
                MaxDegreeOfParallelism = threads
            };

            Parallel.For(0, count, parallel, i =>
            {
                if (token.IsCancellationRequested)
                    return;

                TResult value;
                try
                {
                    value = body(items[i], i);
                }
                catch (OperationCanceledException)
                {
                    return;
                }
                catch (Exception ex)
                {
                    value = errorItem != null ? errorItem(items[i], i, ex) : default(TResult);
                }

                store(i, value);
            });

            if (token.IsCancellationRequested && cancelledItem != null)
            {
                for (var i = 0; i < count; i++)
                {
                    if (finished[i])
                        continue;
                    store(i, cancelledItem(items[i], i));
                }
            }

            return results;
        }
    }
}
