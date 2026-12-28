using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading;
using NUnit.Framework;
using Science.Proteomics;

namespace Science.Tests
{
    [TestFixture]
    public class AutoScanConcurrencyTests
    {
        [Test]
        public void DefaultMaxThreadsIsAtLeastOne()
        {
            Assert.That(AutoScanConcurrency.DefaultMaxThreads(), Is.GreaterThanOrEqualTo(1));
            Assert.That(AutoScanConcurrency.ClampMaxThreads(0), Is.EqualTo(AutoScanConcurrency.DefaultMaxThreads()));
            Assert.That(AutoScanConcurrency.ClampMaxThreads(-3), Is.EqualTo(AutoScanConcurrency.DefaultMaxThreads()));
            Assert.That(AutoScanConcurrency.ClampMaxThreads(1), Is.EqualTo(1));
        }

        [Test]
        public void ParallelMapKeepsInputOrderForOneAndManyThreads()
        {
            var items = Enumerable.Range(1, 40).ToList();
            Func<int, int, int> body = (value, index) =>
            {
                Thread.Sleep(value % 3);
                return value * 10;
            };

            var sequential = AutoScanConcurrency.Map(items, 1, CancellationToken.None, body, null, null, null, null);
            var parallel = AutoScanConcurrency.Map(items, 4, CancellationToken.None, body, null, null, null, null);

            Assert.That(sequential, Is.EqualTo(items.Select(v => v * 10).ToArray()));
            Assert.That(parallel, Is.EqualTo(sequential));
        }

        [Test]
        public void ParallelMapKeepsFinishedItemsWhenCancelled()
        {
            var items = Enumerable.Range(1, 8).ToList();
            using (var cts = new CancellationTokenSource())
            {
                var results = AutoScanConcurrency.Map(
                    items,
                    1,
                    cts.Token,
                    (value, index) =>
                    {
                        if (index == 2)
                            cts.Cancel();
                        cts.Token.ThrowIfCancellationRequested();
                        return "ok-" + value;
                    },
                    null,
                    null,
                    (value, index) => "unsearched-" + value,
                    (value, index, ex) => "err-" + value);

                Assert.That(results.Length, Is.EqualTo(items.Count));
                Assert.That(results[0], Is.EqualTo("ok-1"));
                Assert.That(results[1], Is.EqualTo("ok-2"));
                Assert.That(results.Skip(2).All(r => r != null && r.StartsWith("unsearched-")), Is.True);
            }
        }

        [Test]
        public void ParallelMapTurnsOneItemExceptionIntoErrorWithoutStoppingOthers()
        {
            var items = new List<int> { 1, 2, 3, 4 };
            var results = AutoScanConcurrency.Map(
                items,
                3,
                CancellationToken.None,
                (value, index) =>
                {
                    if (value == 3)
                        throw new InvalidOperationException("boom");
                    return "ok-" + value;
                },
                null,
                null,
                (value, index) => "unsearched-" + value,
                (value, index, ex) => "err-" + ex.Message);

            Assert.That(results[0], Is.EqualTo("ok-1"));
            Assert.That(results[1], Is.EqualTo("ok-2"));
            Assert.That(results[2], Is.EqualTo("err-boom"));
            Assert.That(results[3], Is.EqualTo("ok-4"));
        }

        [Test]
        public void OrderedEmitWaitsForEarlierItems()
        {
            var items = new List<int> { 1, 2, 3, 4 };
            var emitted = new List<int>();
            AutoScanConcurrency.Map(
                items,
                4,
                CancellationToken.None,
                (value, index) =>
                {
                    Thread.Sleep((5 - value) * 15);
                    return value;
                },
                (index, value) => emitted.Add(value),
                null,
                null,
                null);

            Assert.That(emitted, Is.EqualTo(items));
        }
    }
}
