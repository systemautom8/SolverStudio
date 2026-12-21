// SolverStudio all-in-one: ONE .exe that carries the program, its own Python with every package, and the solvers
// that run natively on Windows. Nothing else has to be installed.
//
// The file is this small program followed by a zip archive (the payload) and a 32-byte trailer:
//     [build id, 16 ASCII bytes][payload length, 8 bytes little endian]["SSPAYLD1", 8 bytes]
// First start: the payload is unpacked once to %LOCALAPPDATA%\SolverStudio\pkg\<build id> (a progress window is
// shown; about 5 GB). Every later start finds the READY marker there and starts the program at once.
// Unpacked copies of other builds are removed on each start, but only once nothing runs from them any more: a copy
// that is still running (an older version left open) is left alone and removed at a later start.
//
// Build: packaging\build_allinone.ps1
using System;
using System.Diagnostics;
using System.Drawing;
using System.IO;
using System.IO.Compression;
using System.Text;
using System.Threading;
using System.Windows.Forms;

sealed class SubStream : Stream
{
    readonly Stream s; readonly long start, len; long pos;
    public SubStream(Stream s, long start, long len) { this.s = s; this.start = start; this.len = len; }
    public override bool CanRead { get { return true; } }
    public override bool CanSeek { get { return true; } }
    public override bool CanWrite { get { return false; } }
    public override long Length { get { return len; } }
    public override long Position { get { return pos; } set { pos = value; } }
    public override void Flush() { }
    public override int Read(byte[] b, int o, int c)
    {
        if (pos >= len) return 0;
        if (c > len - pos) c = (int)(len - pos);
        s.Position = start + pos;
        int n = s.Read(b, o, c);
        pos += n;
        return n;
    }
    public override long Seek(long o, SeekOrigin w)
    {
        pos = w == SeekOrigin.Begin ? o : w == SeekOrigin.Current ? pos + o : len + o;
        return pos;
    }
    public override void SetLength(long v) { throw new NotSupportedException(); }
    public override void Write(byte[] b, int o, int c) { throw new NotSupportedException(); }
}

static class AllInOne
{
    const string Magic = "SSPAYLD1";

    static string Root()
    {
        string test = Environment.GetEnvironmentVariable("SOLVERSTUDIO_PKG_ROOT");      // tests/check_allinone_stub.py
        if (!string.IsNullOrEmpty(test)) return test;
        return Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "SolverStudio", "pkg");
    }

    static bool ReadTrailer(string exe, out string id, out long offset, out long length)
    {
        id = ""; offset = 0; length = 0;
        using (var f = new FileStream(exe, FileMode.Open, FileAccess.Read, FileShare.Read))
        {
            if (f.Length < 64) return false;
            var t = new byte[32];
            f.Position = f.Length - 32;
            f.Read(t, 0, 32);
            if (Encoding.ASCII.GetString(t, 24, 8) != Magic) return false;
            id = Encoding.ASCII.GetString(t, 0, 16).Trim();
            length = BitConverter.ToInt64(t, 16);
            offset = f.Length - 32 - length;
            return offset > 0 && length > 0;
        }
    }

    static void Unpack(string exe, long offset, long length, string target, Action<int, string> progress)
    {
        string tmp = target + ".part";
        if (Directory.Exists(tmp)) Directory.Delete(tmp, true);
        Directory.CreateDirectory(tmp);
        using (var f = new FileStream(exe, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 20))
        using (var zip = new ZipArchive(new SubStream(f, offset, length), ZipArchiveMode.Read))
        {
            long total = 0, done = 0;
            foreach (var e in zip.Entries) total += e.Length;
            var buf = new byte[1 << 20];
            int last = -1;
            foreach (var e in zip.Entries)
            {
                string dest = Path.Combine(tmp, e.FullName.Replace('/', Path.DirectorySeparatorChar));
                if (e.FullName.EndsWith("/") || e.FullName.EndsWith("\\")) { Directory.CreateDirectory(dest); continue; }
                Directory.CreateDirectory(Path.GetDirectoryName(dest));
                using (var src = e.Open())
                using (var dst = new FileStream(dest, FileMode.Create, FileAccess.Write, FileShare.None, 1 << 20))
                {
                    int n;
                    while ((n = src.Read(buf, 0, buf.Length)) > 0)
                    {
                        dst.Write(buf, 0, n);
                        done += n;
                        int pct = total > 0 ? (int)(done * 1000 / total) : 0;
                        if (pct != last) { last = pct; progress(pct, e.FullName); }
                    }
                }
            }
        }
        // complete? (every file there with its size: nothing else may have touched the folder meanwhile)
        using (var f = new FileStream(exe, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 20))
        using (var zip = new ZipArchive(new SubStream(f, offset, length), ZipArchiveMode.Read))
            foreach (var e in zip.Entries)
            {
                if (e.FullName.EndsWith("/") || e.FullName.EndsWith("\\")) continue;
                var fi = new FileInfo(Path.Combine(tmp, e.FullName.Replace('/', Path.DirectorySeparatorChar)));
                if (!fi.Exists || fi.Length != e.Length)
                    throw new IOException("a file is missing or incomplete after unpacking: " + e.FullName +
                        "\n(a virus scanner may have removed it)");
            }
        // a virus scanner reading the new files holds them open for a while: the rename is tried for a minute
        for (int i = 0; ; i++)
        {
            try
            {
                if (Directory.Exists(target)) Directory.Delete(target, true);
                Directory.Move(tmp, target);
                break;
            }
            catch (Exception e)
            {
                if (!(e is IOException || e is UnauthorizedAccessException) || i >= 60) throw;
                progress(1000, "finishing (waiting for other programs, e.g. a virus scanner) ...");
                Thread.Sleep(1000);
            }
        }
        File.WriteAllText(Path.Combine(target, "READY"), DateTime.Now.ToString("s"));
    }

    // Deleting a copy that is still running would pull the program out from under it (its Python keeps loading modules
    // from there long after it started). Two tests, neither of which changes anything: the main Python DLL, loaded by
    // every Python process of that copy, cannot be opened for writing while it is loaded; and the folder cannot be
    // renamed while a program has its working folder inside it. Only a copy that passes both is deleted.
    static void RemoveOtherBuilds(string keep)
    {
        // never while another version is unpacking (it holds the gate): its half-made folder is not an old copy
        using (var gate = new Mutex(false, "Local\\SolverStudio.AllInOne.unpack"))
        {
            bool mine;
            try { mine = gate.WaitOne(0); } catch (AbandonedMutexException) { mine = true; }
            if (!mine) return;
            try { RemoveOtherBuildsNow(keep); } finally { gate.ReleaseMutex(); }
        }
    }

    static void RemoveOtherBuildsNow(string keep)
    {
        string[] dirs;
        try { dirs = Directory.GetDirectories(Root()); } catch { return; }
        foreach (var d in dirs)
        {
            if (string.Equals(Path.GetFullPath(d), Path.GetFullPath(keep), StringComparison.OrdinalIgnoreCase)) continue;
            try
            {
                string py = Path.Combine(d, "python");
                if (Directory.Exists(py))
                    foreach (var dll in Directory.GetFiles(py, "python3*.dll"))
                        if (!string.Equals(Path.GetFileName(dll), "python3.dll", StringComparison.OrdinalIgnoreCase))
                            using (new FileStream(dll, FileMode.Open, FileAccess.ReadWrite,
                                                  FileShare.ReadWrite | FileShare.Delete)) { }   // throws while loaded
                string gone = d.EndsWith(".remove", StringComparison.OrdinalIgnoreCase) ? d : d + ".remove";
                if (gone != d) Directory.Move(d, gone);      // throws while a program works inside it
                Directory.Delete(gone, true);
            }
            catch { }
        }
    }

    static bool UnpackWithWindow(string exe, long offset, long length, string target)
    {
        var form = new Form
        {
            Text = "SolverStudio - first start", Width = 560, Height = 170, StartPosition = FormStartPosition.CenterScreen,
            FormBorderStyle = FormBorderStyle.FixedDialog, MaximizeBox = false, MinimizeBox = false, ControlBox = false
        };
        var label = new Label { Left = 16, Top = 14, Width = 520, Height = 40,
            Text = "Unpacking the program and its solvers (once, about 5 GB). This takes a few minutes..." };
        var bar = new ProgressBar { Left = 16, Top = 60, Width = 512, Height = 22, Minimum = 0, Maximum = 1000 };
        var file = new Label { Left = 16, Top = 90, Width = 512, Height = 20, ForeColor = Color.Gray, AutoEllipsis = true };
        form.Controls.Add(label); form.Controls.Add(bar); form.Controls.Add(file);
        Exception error = null;
        var worker = new Thread(() =>
        {
            try
            {
                Unpack(exe, offset, length, target, (p, name) =>
                {
                    try { form.BeginInvoke((Action)(() => { bar.Value = Math.Min(p, 1000); file.Text = name; })); } catch { }
                });
            }
            catch (Exception e) { error = e; }
            try { form.BeginInvoke((Action)(() => form.Close())); } catch { }
        });
        form.Shown += (s, e) => worker.Start();
        Application.Run(form);
        worker.Join();
        if (error != null)
        {
            MessageBox.Show("SolverStudio could not be unpacked to\n" + target + "\n\n" + error.Message +
                "\n\nAbout 6 GB of free space is needed on the drive that holds your user profile.",
                "SolverStudio", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return false;
        }
        return true;
    }

    [STAThread]
    static int Main(string[] args)
    {
        Application.EnableVisualStyles();
        string exe = Process.GetCurrentProcess().MainModule.FileName;
        string id; long offset, length;
        if (!ReadTrailer(exe, out id, out offset, out length))
        {
            MessageBox.Show("This SolverStudio file is incomplete (no program data found in it). Copy it again.",
                "SolverStudio", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 2;
        }
        string target = Path.Combine(Root(), id);
        // a second start while the first one is still unpacking waits for it instead of unpacking over it
        using (var gate = new Mutex(false, "Local\\SolverStudio.AllInOne.unpack"))
        {
            try { gate.WaitOne(); } catch (AbandonedMutexException) { }
            try
            {
                if (!File.Exists(Path.Combine(target, "READY")))
                {
                    try
                    {
                        var drive = new DriveInfo(Path.GetPathRoot(Root()));
                        if (drive.AvailableFreeSpace < 6L * 1024 * 1024 * 1024)
                        {
                            MessageBox.Show("SolverStudio needs about 6 GB of free space on drive " + drive.Name +
                                " to unpack itself; only " + (drive.AvailableFreeSpace / (1024 * 1024 * 1024)) + " GB are free.",
                                "SolverStudio", MessageBoxButtons.OK, MessageBoxIcon.Error);
                            return 3;
                        }
                    }
                    catch { }
                    Directory.CreateDirectory(Root());
                    if (!UnpackWithWindow(exe, offset, length, target)) return 4;
                }
            }
            finally { gate.ReleaseMutex(); }
        }
        if (args.Length == 1 && args[0] == "--unpack-only") { RemoveOtherBuilds(target); return 0; }
        string py = Path.Combine(target, "python", "pythonw.exe");
        string app = Path.Combine(target, "app");
        if (!File.Exists(py) || !Directory.Exists(Path.Combine(app, "solverstudio")))
        {
            try { File.Delete(Path.Combine(target, "READY")); } catch { }
            MessageBox.Show("The unpacked program was damaged:\n" + target + "\n\nStart SolverStudio again: it is unpacked anew.",
                "SolverStudio", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 5;
        }
        var psi = new ProcessStartInfo(py, "-m solverstudio " + string.Join(" ", args))
        {
            WorkingDirectory = app, UseShellExecute = false
        };
        psi.EnvironmentVariables["SOLVERSTUDIO_BUNDLE"] = target;
        psi.EnvironmentVariables["PYTHONNOUSERSITE"] = "1";
        psi.EnvironmentVariables["SOLVERSTUDIO_EXE_DIR"] = Path.GetDirectoryName(exe);
        psi.EnvironmentVariables["PYTHONPATH"] = app;
        psi.EnvironmentVariables.Remove("PYTHONHOME");
        psi.EnvironmentVariables.Remove("VIRTUAL_ENV");
        Process p;
        try { p = Process.Start(psi); }
        catch (Exception e)
        {
            MessageBox.Show("SolverStudio could not be started:\n" + e.Message, "SolverStudio", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 6;
        }
        // while the program starts: remove unpacked copies of other builds that nothing runs from any more
        RemoveOtherBuilds(target);
        // a start that fails must not be silent: if the program ends within 20 s with an error, say where to look
        if (p.WaitForExit(20000) && p.ExitCode != 0)
        {
            string log = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "SolverStudio");
            string why = "";
            try
            {
                var lines = File.ReadAllLines(Path.Combine(log, "start.log"));      // written by solverstudio/__main__.py
                for (int i = Math.Max(0, lines.Length - 6); i < lines.Length; i++) why += lines[i] + "\n";
            }
            catch { }
            if (MessageBox.Show("SolverStudio ended right after starting (exit code " + p.ExitCode + ").\n\n" + why +
                    "\nLogs: " + log + "\\start.log and errors.log\n\nA file of the program may be damaged or removed by a virus " +
                    "scanner. Unpack the program again at the next start? (Your studies are not touched.)",
                    "SolverStudio", MessageBoxButtons.YesNo, MessageBoxIcon.Error) == DialogResult.Yes)
                try { File.Delete(Path.Combine(target, "READY")); } catch { }
            return 7;
        }
        return 0;
    }
}
