// SolverStudio.exe - native launcher.
//
// Starts the SolverStudio GUI from its install folder (the Python environment and the solver adapters live
// there; the solvers themselves live in WSL, so the app is not a self-contained bundle) and never fails
// silently: start-up output goes to %LOCALAPPDATA%\SolverStudio\launch.log, and if the app exits or shows no
// window within the start-up time the last lines of that log are shown in a message box.
//
// Build: packaging\build_launcher.ps1   (csc from the .NET Framework that ships with Windows)
using System;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Runtime.InteropServices;
using System.Threading;
using System.Windows.Forms;

static class Launcher
{
    const string DefaultHome = @"__SOLVERSTUDIO_HOME__";

    [DllImport("user32.dll")] static extern bool SetForegroundWindow(IntPtr h);
    [DllImport("user32.dll")] static extern bool ShowWindow(IntPtr h, int cmd);
    [DllImport("user32.dll")] static extern bool EnumWindows(EnumProc cb, IntPtr l);
    [DllImport("user32.dll")] static extern uint GetWindowThreadProcessId(IntPtr h, out uint pid);
    [DllImport("user32.dll")] static extern bool IsWindowVisible(IntPtr h);
    [DllImport("user32.dll", CharSet = CharSet.Unicode)] static extern int GetWindowText(IntPtr h, System.Text.StringBuilder s, int n);
    delegate bool EnumProc(IntPtr h, IntPtr l);
    [DllImport("user32.dll")] static extern bool SetWindowPos(IntPtr h, IntPtr after, int x, int y, int cx, int cy, uint flags);
    [DllImport("user32.dll")] static extern bool BringWindowToTop(IntPtr h);
    [DllImport("user32.dll")] static extern IntPtr GetForegroundWindow();
    [DllImport("user32.dll")] static extern bool AttachThreadInput(uint a, uint b, bool attach);
    [DllImport("kernel32.dll")] static extern uint GetCurrentThreadId();

    // Windows refuses SetForegroundWindow from a process that is not in the foreground, and then the new window
    // opens BEHIND whatever the user is looking at ("nothing happened"). Put it on top of the z-order first
    // (topmost on / off never needs foreground rights), then take the focus through the foreground thread.
    static void BringToFront(IntPtr h)
    {
        ShowWindow(h, 9);                                                    // restore if minimised
        SetWindowPos(h, new IntPtr(-1), 0, 0, 0, 0, 0x0001 | 0x0002 | 0x0040);   // HWND_TOPMOST, no move / size
        SetWindowPos(h, new IntPtr(-2), 0, 0, 0, 0, 0x0001 | 0x0002 | 0x0040);   // HWND_NOTOPMOST: stays on top
        uint pid;
        uint fg = GetWindowThreadProcessId(GetForegroundWindow(), out pid);
        uint me = GetCurrentThreadId();
        if (fg != 0 && fg != me) AttachThreadInput(me, fg, true);
        BringWindowToTop(h);
        SetForegroundWindow(h);
        if (fg != 0 && fg != me) AttachThreadInput(me, fg, false);
    }

    static string Home()
    {
        string env = Environment.GetEnvironmentVariable("SOLVERSTUDIO_HOME");
        string beside = Path.Combine(AppDomain.CurrentDomain.BaseDirectory, "SolverStudio.home");
        if (File.Exists(beside)) return File.ReadAllText(beside).Trim();
        if (!string.IsNullOrEmpty(env)) return env;
        return DefaultHome;
    }

    static IntPtr FindAppWindow(int rootPid)
    {
        // the venv's python.exe starts the real interpreter as a child: accept a window of any descendant
        var pids = new System.Collections.Generic.HashSet<uint>();
        pids.Add((uint)rootPid);
        try
        {
            using (var s = new System.Management.ManagementObjectSearcher("SELECT ProcessId, ParentProcessId FROM Win32_Process"))
            {
                var all = s.Get().Cast<System.Management.ManagementObject>()
                    .Select(o => new uint[] { (uint)o["ProcessId"], (uint)o["ParentProcessId"] }).ToList();
                bool grew = true;
                while (grew)
                {
                    grew = false;
                    foreach (var p in all) if (pids.Contains(p[1]) && pids.Add(p[0])) grew = true;
                }
            }
        }
        catch { }
        IntPtr found = IntPtr.Zero;
        EnumWindows((h, l) =>
        {
            uint pid;
            GetWindowThreadProcessId(h, out pid);
            if (pids.Contains(pid) && IsWindowVisible(h))
            {
                var sb = new System.Text.StringBuilder(256);
                GetWindowText(h, sb, 256);
                if (sb.ToString().StartsWith("SolverStudio")) { found = h; return false; }
            }
            return true;
        }, IntPtr.Zero);
        return found;
    }

    static string Tail(string path, int lines)
    {
        try
        {
            using (var fs = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.ReadWrite))
            using (var sr = new StreamReader(fs))
            {
                var all = sr.ReadToEnd().Split('\n').Where(x => x.Trim().Length > 0 && !x.Contains("Deregistering")).ToArray();
                return string.Join("\n", all.Skip(Math.Max(0, all.Length - lines)));
            }
        }
        catch (Exception e) { return "(no log: " + e.Message + ")"; }
    }

    [STAThread]
    static int Main(string[] args)
    {
        string home = Home();
        string py = Path.Combine(home, ".venv", "Scripts", "python.exe");
        string pkg = Path.Combine(home, "solverstudio", "__main__.py");
        if (!File.Exists(py) || !File.Exists(pkg))
        {
            MessageBox.Show("SolverStudio is not where this launcher expects it:\n\n" + home +
                "\n\nMissing: " + (File.Exists(py) ? pkg : py) +
                "\n\nIf the folder was moved, put its path in a text file named SolverStudio.home next to this exe.",
                "SolverStudio", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 2;
        }
        string logDir = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "SolverStudio");
        Directory.CreateDirectory(logDir);
        // one log file per launch: a running SolverStudio keeps its log open, so a shared file made every
        // second launch fail at once with exit code 1 and an empty log (found 2026-12-06). Old logs are pruned.
        string log = Path.Combine(logDir, "launch_" + DateTime.Now.ToString("yyyyMMdd_HHmmss") + "_" +
                                  Process.GetCurrentProcess().Id + ".log");
        try
        {
            foreach (var old in new DirectoryInfo(logDir).GetFiles("launch*.log").OrderByDescending(f => f.LastWriteTimeUtc).Skip(15))
                try { old.Delete(); } catch { }
        }
        catch { }
        try { File.WriteAllText(log, "launch " + DateTime.Now.ToString("s") + "  home " + home + Environment.NewLine); } catch { }
        string extra = string.Join(" ", args.Select(a => "\"" + a.Replace("\"", "\\\"") + "\""));
        var psi = new ProcessStartInfo("cmd.exe",
            "/d /c \"\"" + py + "\" -X faulthandler -u -m solverstudio " + extra + " >> \"" + log + "\" 2>&1\"")
        {
            WorkingDirectory = home, UseShellExecute = false, CreateNoWindow = true,
        };
        psi.EnvironmentVariables["PYTHONUNBUFFERED"] = "1";
        Process p;
        try { p = Process.Start(psi); }
        catch (Exception e)
        {
            MessageBox.Show("Could not start SolverStudio:\n\n" + e.Message, "SolverStudio", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 3;
        }
        // wait for the main window (first start can take a while: Qt, VTK, numba caches)
        var sw = Stopwatch.StartNew();
        while (sw.Elapsed.TotalSeconds < 120)
        {
            if (p.HasExited)
            {
                if (p.ExitCode != 0)
                    MessageBox.Show("SolverStudio stopped while starting (exit code " + p.ExitCode + ").\n\n" + Tail(log, 25) +
                        "\n\nFull log: " + log, "SolverStudio", MessageBoxButtons.OK, MessageBoxIcon.Error);
                return p.ExitCode;
            }
            IntPtr h = FindAppWindow(p.Id);
            if (h != IntPtr.Zero)
            {
                BringToFront(h);
                Thread.Sleep(600);
                BringToFront(h);             // once more after the window has finished laying itself out
                return 0;
            }
            Thread.Sleep(400);
        }
        MessageBox.Show("SolverStudio has been starting for 2 minutes without showing its window.\n\n" + Tail(log, 25) +
            "\n\nFull log: " + log, "SolverStudio", MessageBoxButtons.OK, MessageBoxIcon.Warning);
        return 4;
    }
}
