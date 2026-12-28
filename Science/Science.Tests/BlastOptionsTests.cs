using System;
using System.IO;
using System.Text;
using NUnit.Framework;
using Science.Blast;

namespace Science.Tests
{
    [TestFixture]
    public class BlastOptionsTests
    {
        [TearDown]
        public void ResetCurrent()
        {
            BlastOptions.Current = null;
        }

        [Test]
        public void ResolveHonorsExplicitToolsDirectory()
        {
            var tools = CreateTempDir();
            File.WriteAllBytes(Path.Combine(tools, "blastp32.exe"), new byte[] { 0 });
            File.WriteAllBytes(Path.Combine(tools, "makeblastdb32.exe"), new byte[] { 0 });

            BlastOptions.Current = new BlastOptions { ToolsDirectory = tools, WorkingDirectory = CreateTempDir() };
            var resolved = BlastOptions.Resolve();

            Assert.That(resolved.ToolsDirectory, Is.EqualTo(tools));
            Assert.That(resolved.ToolsExist(), Is.True);
            Assert.That(resolved.EValue, Is.EqualTo(2500));
            Assert.That(resolved.Task, Is.EqualTo("blastp-short"));
            Assert.That(resolved.NumThreads, Is.EqualTo(4));
        }

        [Test]
        public void CreateDatabaseDoesNotWipeWorkingDirectory()
        {
            var work = CreateTempDir();
            var sentinel = Path.Combine(work, "keep-me.txt");
            File.WriteAllText(sentinel, "safe");

            var options = new BlastOptions
            {
                ToolsDirectory = CreateTempDir(),
                WorkingDirectory = work
            };

            var thrown = Assert.Throws<FileNotFoundException>(() => new BlastClient(options).CreateDatabase(new StringBuilder(">a\nACDE\n")));
            Assert.That(File.Exists(sentinel), Is.True, "BLAST must not delete the working directory.");
            Assert.That(thrown.Message, Does.Contain("makeblastdb").IgnoreCase);
        }

        [Test]
        public void QueryThrowsWhenToolsAreMissing()
        {
            var options = new BlastOptions
            {
                ToolsDirectory = CreateTempDir(),
                WorkingDirectory = CreateTempDir()
            };

            Assert.Throws<FileNotFoundException>(() => new BlastClient(options).Query(new StringBuilder(">q\nACDE\n")));
        }

        static string CreateTempDir()
        {
            var path = Path.Combine(Path.GetTempPath(), "decharger-blast-" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(path);
            return path;
        }
    }
}
