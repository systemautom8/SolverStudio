// SolverStudio all-in-one: ONE .exe that carries the program, its own Python with every package, and the solvers
// that run natively on Windows. Nothing else has to be installed.
//
// The file is this small program followed by a zip archive (the payload) and a 32-byte trailer:
//     [build id, 16 ASCII bytes][payload length, 8 bytes little endian]["SSPAYLD1", 8 bytes]
// First start: the payload is unpacked once to %LOCALAPPDATA%\SolverStudio\pkg\<build id> (a progress window is
// shown; about 5 GB). Every later start finds the READY marker there and starts the program at once.
// Older unpacked builds are removed after a successful unpack.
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
        if (Directory.Exists(target)) Directory.Delete(target, true);
        Directory.Move(tmp, target);
        File.WriteAllText(Path.Combine(target, "READY"), DateTime.Now.ToString("s"));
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
            try      // remove unpacked copies of other builds
            {
                foreach (var d in Directory.GetDirectories(Root()))
                    if (!string.Equals(Path.GetFullPath(d), Path.GetFullPath(target), StringComparison.OrdinalIgnoreCase))
                        try { Directory.Delete(d, true); } catch { }
            }
            catch { }
        }
        if (args.Length == 1 && args[0] == "--unpack-only") return 0;
        string py = Path.Combine(target, "python", "pythonw.exe");
        string app = Path.Combine(target, "app");
        if (!File.Exists(py) || !Directory.Exists(Path.Combine(app, "solverstudio")))
        {
            MessageBox.Show("The unpacked program is damaged:\n" + target + "\n\nDelete that folder and start again.",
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
        // a start that fails must not be silent: if the program ends within 20 s with an error, say where to look
        if (p.WaitForExit(20000) && p.ExitCode != 0)
        {
            string log = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "SolverStudio");
            MessageBox.Show("SolverStudio ended right after starting (exit code " + p.ExitCode + ").\n\nLogs: " + log +
                "\\errors.log and crash.log", "SolverStudio", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 7;
        }
        return 0;
    }
}
