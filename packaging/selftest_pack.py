"""Solver pack test: install the pack through the program's own window code into a throw-away WSL distro, then
check that the app finds every Linux solver in it (and nothing from any other distro).

    python packaging/selftest_pack.py <SolverStudio-SolverPack.tar.xz> [distro name] [--keep]

Also checks the refusals: a missing file and a cut-off file must give a plain message and leave nothing behind.
The distro is removed at the end unless --keep is given (the full test suite can then be run against it with
SOLVERSTUDIO_WSL_DISTRO=<name>).
"""
import os
import sys
import tempfile
import time
import traceback

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.environ["SOLVERSTUDIO_NO_PACK_PROMPT"] = "1"
args = [a for a in sys.argv[1:] if not a.startswith("--")]
PACK = args[0]
NAME = args[1] if len(args) > 1 else "SolverStudioPackTest"
KEEP = "--keep" in sys.argv
os.environ["SOLVERSTUDIO_WSL_DISTRO"] = NAME
os.environ["SOLVERSTUDIO_NO_NATIVE"] = "1"      # this tests the Linux pack: a Windows solver pack must not stand in for it

from solverstudio.core import solverpack as sp, wsl  # noqa: E402

fails = []
MADE = []           # set once this run may have made the distro NAME: only then is it removed at the end


def listed():
    """The registered WSL distros, or None when that cannot be known (then nothing may be removed at the end)."""
    try:
        r = sp._wsl(["-l", "-q"], timeout=60)
        if r.returncode == 0:
            return [ln.strip() for ln in sp._text(r.stdout).splitlines() if ln.strip()]
    except (OSError, sp.subprocess.TimeoutExpired):
        pass
    # wsl.exe also fails when no distro is registered at all: then the user's registry list decides
    import winreg
    try:
        k = winreg.OpenKey(winreg.HKEY_CURRENT_USER, r"Software\Microsoft\Windows\CurrentVersion\Lxss")
    except FileNotFoundError:
        return []
    except OSError:
        return None
    names = []
    with k:
        for i in range(winreg.QueryInfoKey(k)[0]):
            try:
                with winreg.OpenKey(k, winreg.EnumKey(k, i)) as s:
                    names.append(winreg.QueryValueEx(s, "DistributionName")[0])
            except OSError:
                return None
    return names


def check(what, ok, detail=""):
    print(("PASS  " if ok else "FAIL  ") + what + (f"  [{detail}]" if detail else ""), flush=True)
    if not ok:
        fails.append(what)


def main():
    from PySide6.QtWidgets import QApplication
    from solverstudio.gui.main import MainWindow
    app = QApplication.instance() or QApplication(sys.argv)
    w = MainWindow()
    w.show()
    app.processEvents()

    def gui_install(pack, name, limit):
        out = {}
        w.solver_pack(ask=False, pack=pack, name=name, done=lambda e: out.setdefault("err", e))
        t0 = time.time()
        seen = set()
        while "err" not in out and time.time() - t0 < limit:
            app.processEvents()
            from PySide6.QtWidgets import QProgressDialog
            for d in w.findChildren(QProgressDialog):
                seen.add(d.value() // 100)
            time.sleep(0.02)
        return out.get("err", "TIMEOUT"), seen, time.time() - t0

    raw = sp.unpacked_size(PACK)
    check("pack: unpacked size can be read from the file", bool(raw) and raw > 2 * 1024 ** 3,
          f"{(raw or 0) / 1024 ** 3:.2f} GB unpacked, {os.path.getsize(PACK) / 1024 ** 3:.2f} GB packed")
    ok, why = sp.wsl_ready()
    check("WSL is ready on this PC", ok, why)
    names = listed()
    check("the registered WSL distros can be listed", names is not None)
    check(f"no distro named {NAME} before the test", names is not None and NAME not in names, ", ".join(names or []))
    if fails:
        return
    # from here on a distro named NAME can only be this run's own: the end removes it - never one the user had (review
    # 2026-12-24: a failed check above removed the user's own distro of that name)
    MADE.append(NAME)

    # ---- refusals
    err, _, _ = gui_install(os.path.join(tempfile.gettempdir(), "no_such_pack.tar.xz"), NAME, 60)
    check("missing file: plain message", "not found" in err, (err.splitlines() or [""])[0])
    cut = os.path.join(tempfile.gettempdir(), "ss_cut_pack.tar.xz")
    with open(PACK, "rb") as a, open(cut, "wb") as b:
        b.write(a.read(40 * 1024 * 1024))
    try:
        err, _, _ = gui_install(cut, NAME, 900)
        check("cut-off file: refused with a plain message", bool(err) and err != "TIMEOUT" and
              ("incomplete" in err or "damaged" in err or "import" in err), err.splitlines()[0] if err else "")
        check("cut-off file: no distro left behind", not sp.installed(NAME))
        check("cut-off file: no folder left behind", not os.path.exists(sp.default_target(NAME)))
    finally:
        os.remove(cut)

    # ---- the real install, through the window's own code path
    err, seen, dt = gui_install(PACK, NAME, 3600)
    check("install: finished without an error", err == "", err or f"{dt:.0f} s")
    check("install: the progress window advanced", len(seen) >= 5, f"{len(seen)} of 10 tenths seen")
    check("install: distro registered", sp.installed(NAME))
    if err:
        return
    check("install: window can be closed afterwards", w._pack_thread is None)
    user = sp.verify(NAME)
    check("default Linux user is the solvers' owner", user == "rootuser", user)
    vhd = os.path.join(sp.default_target(NAME), "ext4.vhdx")
    check("disk image created", os.path.isfile(vhd), f"{os.path.getsize(vhd) / 1024 ** 3:.1f} GB" if os.path.isfile(vhd) else "")

    # ---- what the app finds in it (this process is pinned to the test distro)
    check("app is pinned to the pack distro", wsl.distros() == [NAME])
    for prog in ("ccx", "python3", "liggghts", "yade", "gmsh", "mpirun", "getdp"):
        check(f"found in the pack: {prog}", wsl.distro_for(prog) == NAME)
    from flowstudio import foam
    inst = foam.find_install(refresh=True)
    check("OpenFOAM 13 (meshing) found", bool(inst) and inst["distro"] == NAME and inst["version"] == 13, str(inst))
    check("OpenFOAM v2412 (solving) found", bool(foam.esi_env(inst, refresh=True)))
    from solverstudio.modules.structural import solvers as ss
    for nm, (_, types, chk) in ss.ADAPTERS.items():
        check(f"structural solver available: {nm}", bool(chk()))
    from solverstudio.modules.sph import core as sph
    check("free-surface engines available", bool(sph.available()), str(sph.available()))
    from solverstudio.gui.dem_ws import engines_available
    check("granular engines available", bool(engines_available()), str(engines_available()))
    r = wsl.run(NAME, "ls -a ~ | tr '\\n' ' '; echo; cat /etc/wsl.conf; "
                      "~/miniconda3/envs/rad/bin/python -c 'import openmc, geant4_pybind; print(\"rad ok\")'; "
                      "~/miniconda3/envs/em/bin/python -c 'import PyNEC; print(\"nec ok\")'; "
                      "python3 -c 'import meep; print(\"meep ok\")'; "
                      "~/miniconda3/envs/sph/bin/python -c 'import pysph; print(\"pysph ok\")'; "
                      "~/miniconda3/envs/oems/bin/python -c 'import openEMS, CSXCAD; print(\"openems ok\")'; "
                      "ls ~/DualSPHysics/bin/linux | head -3", timeout=600)
    print(r.stdout)
    print(r.stderr[-600:])
    lines = r.stdout.splitlines()
    home = lines[0].split() if lines else []
    for bad in (".bash_history", ".powerhouse", ".cache", ".conda", ".config", ".flowstudio", "ss_runs"):
        check(f"not in the pack: ~/{bad}", bad not in home)
    rr = sp._wsl(["-d", NAME, "-u", "root", "--exec", "bash", "-c",
                  "awk -F: '$2 !~ /^[*!]*$/' /etc/shadow | wc -l; wc -l < /etc/shadow; "
                  "find / -xdev \\( -name aau_token -o -name .bash_history -o -name 'ssh_host_*' \\) | wc -l"])
    nums = sp._text(rr.stdout).split()
    check("no password hashes in the pack", len(nums) == 3 and nums[0] == "0" and int(nums[1]) > 5, str(nums))
    check("no usage token, shell history or host keys in the pack", len(nums) == 3 and nums[2] == "0", str(nums))
    for tag in ("rad ok", "nec ok", "meep ok", "pysph ok", "openems ok"):
        check(f"Python environment loads: {tag[:-3]}", tag in r.stdout)
    w.close()


try:
    main()
except Exception:  # noqa: BLE001
    traceback.print_exc()
    fails.append("exception")
finally:
    if (not KEEP or fails) and MADE:
        if sp.installed(NAME):
            sp.remove(NAME)
            print("test distro removed")
    elif not MADE:
        print(f"nothing removed: this run made no distro (a distro named {NAME} is not touched)")
print("RESULT:", "ALL PASS" if not fails else f"{len(fails)} FAILED: {fails}")
sys.exit(1 if fails else 0)
