"""Check: the all-in-one exe's starter (packaging/allinone.cs) and its handling of other unpacked builds.

The starter is compiled into a scratch folder with a tiny payload and pointed at a scratch package root
(SOLVERSTUDIO_PKG_ROOT), so the real %LOCALAPPDATA%\\SolverStudio\\pkg is never touched.

U1 first start unpacks the payload (every file, READY marker)
U2 an older unpacked copy that nothing runs from is removed
U3 an older copy whose Python is running (its python3XY.dll loaded) is left complete - not a file is deleted
U4 an older copy with a program working inside it (its working folder there) is left complete
U5 once those programs have ended, the next start removes both
U6 a second start while the first is unpacking waits for it (both end with the build unpacked once)
"""
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import time
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
fails = []


def check(name, ok, info=""):
    print(f"{name}: {info}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        fails.append(name)


def compile_stub(out):
    fw = os.path.join(os.environ.get("WINDIR", r"C:\Windows"), "Microsoft.NET", "Framework64")
    cscs = sorted(os.path.join(fw, d, "csc.exe") for d in os.listdir(fw)
                  if d.startswith("v4") and os.path.exists(os.path.join(fw, d, "csc.exe")))
    r = subprocess.run([cscs[-1], "/nologo", "/target:winexe", "/optimize+", f"/out:{out}",
                        "/r:System.Windows.Forms.dll", "/r:System.Drawing.dll", "/r:System.IO.Compression.dll",
                        "/r:System.IO.Compression.FileSystem.dll", os.path.join(ROOT, "packaging", "allinone.cs")],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("csc failed:\n" + r.stdout + r.stderr)


def make_exe(stub, out, build_id, files):
    payload = out + ".zip"
    with zipfile.ZipFile(payload, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in files.items():
            z.writestr(name, data)
    with open(out, "wb") as o, open(stub, "rb") as s, open(payload, "rb") as p:
        o.write(s.read())
        data = p.read()
        o.write(data)
        o.write(build_id.ljust(16).encode("ascii") + struct.pack("<q", len(data)) + b"SSPAYLD1")
    os.remove(payload)


def fake_copy(root, name):
    """An unpacked copy as the starter leaves it (python folder with the runtime DLL, app, READY)."""
    d = os.path.join(root, name)
    os.makedirs(os.path.join(d, "python"))
    os.makedirs(os.path.join(d, "app", "solverstudio"))
    for f in ("python312.dll", "python3.dll", "pythonw.exe"):
        with open(os.path.join(d, "python", f), "wb") as fh:
            fh.write(b"x")
    with open(os.path.join(d, "app", "solverstudio", "__init__.py"), "w") as fh:
        fh.write("")
    with open(os.path.join(d, "READY"), "w") as fh:
        fh.write("t")
    return d


def files_in(d):
    return sorted(os.path.relpath(os.path.join(a, f), d) for a, _, fs in os.walk(d) for f in fs)


def main():
    scratch = tempfile.mkdtemp(prefix="ss_stub_")
    procs = []
    try:
        stub = os.path.join(scratch, "stub.exe")
        compile_stub(stub)
        payload = {"python/pythonw.exe": b"not a real program", "python/python312.dll": b"d",
                   "app/solverstudio/__init__.py": b"", "app/README.md": b"r" * 200000,
                   "solvers/SU2/bin/SU2_CFD.exe": os.urandom(3 << 20)}
        exe = os.path.join(scratch, "SolverStudio-AllInOne.exe")
        make_exe(stub, exe, "209901010000", payload)
        root = os.path.join(scratch, "pkg")
        os.makedirs(root)
        env = dict(os.environ, SOLVERSTUDIO_PKG_ROOT=root)

        idle = fake_copy(root, "209001010000")
        # U3: a real Python running from an older copy (its runtime DLLs copied in, the standard library from the
        # base installation through PYTHONHOME), working folder outside the copy
        running = fake_copy(root, "209002020000")
        base = sys.base_prefix
        ver = f"python{sys.version_info[0]}{sys.version_info[1]}.dll"
        for f in ("pythonw.exe", ver, "python3.dll", "vcruntime140.dll", "vcruntime140_1.dll"):
            if os.path.exists(os.path.join(base, f)):
                shutil.copy2(os.path.join(base, f), os.path.join(running, "python", f))
        if ver != "python312.dll":
            os.remove(os.path.join(running, "python", "python312.dll"))
        procs.append(subprocess.Popen([os.path.join(running, "python", "pythonw.exe"), "-c",
                                       "import time; time.sleep(120)"], cwd=scratch,
                                      env=dict(os.environ, PYTHONHOME=base)))
        # U4: a program (not Python) whose working folder is inside an older copy
        cwdcopy = fake_copy(root, "209003030000")
        work = os.path.join(cwdcopy, "app")
        procs.append(subprocess.Popen([os.path.join(os.environ.get("WINDIR", r"C:\Windows"), "System32",
                                                    "PING.EXE"), "-n", "120", "127.0.0.1"], cwd=work,
                                      stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                      creationflags=subprocess.CREATE_NO_WINDOW))
        time.sleep(2.0)
        alive = [p.poll() is None for p in procs]
        check("setup: the two programs in the older copies run", all(alive), str(alive))
        before_running, before_cwd = files_in(running), files_in(cwdcopy)

        r = subprocess.run([exe, "--unpack-only"], env=env, timeout=300)
        new = os.path.join(root, "209901010000")
        got = files_in(new)
        want = sorted(n.replace("/", os.sep) for n in payload) + ["READY"]
        check("U1 first start unpacks the payload", r.returncode == 0 and got == sorted(want),
              f"rc {r.returncode}, {len(got)} files")
        check("U2 an older copy nothing runs from is removed", not os.path.exists(idle) and not os.path.exists(
            idle + ".remove"), str(os.listdir(root)))
        check("U3 an older copy whose Python runs is left complete",
              os.path.isdir(running) and files_in(running) == before_running,
              f"{len(files_in(running)) if os.path.isdir(running) else 0} of {len(before_running)} files")
        check("U4 an older copy with a program working inside it is left complete",
              os.path.isdir(cwdcopy) and files_in(cwdcopy) == before_cwd,
              f"{len(files_in(cwdcopy)) if os.path.isdir(cwdcopy) else 0} of {len(before_cwd)} files")

        for p in procs:
            p.kill()
            p.wait(30)
        time.sleep(1.0)
        r = subprocess.run([exe, "--unpack-only"], env=env, timeout=300)
        left = sorted(os.listdir(root))
        check("U5 after the programs end, the next start removes both", r.returncode == 0 and left == [
            "209901010000"], str(left))

        # U6: two starts at once of a build not yet unpacked
        exe2 = os.path.join(scratch, "SolverStudio-AllInOne-2.exe")
        payload2 = dict(payload)
        payload2["solvers/big.bin"] = os.urandom(40 << 20)
        make_exe(stub, exe2, "209912120000", payload2)
        a = subprocess.Popen([exe2, "--unpack-only"], env=env)
        time.sleep(0.3)
        b = subprocess.Popen([exe2, "--unpack-only"], env=env)
        ra, rb = a.wait(300), b.wait(300)
        new2 = os.path.join(root, "209912120000")
        got2 = files_in(new2) if os.path.isdir(new2) else []
        want2 = sorted(n.replace("/", os.sep) for n in payload2) + ["READY"]
        check("U6 two starts at once: both end, the build is unpacked once and complete",
              ra == 0 and rb == 0 and got2 == sorted(want2) and not os.path.exists(new2 + ".part"),
              f"rc {ra}/{rb}, {len(got2)} files, left {sorted(os.listdir(root))}")
    finally:
        for p in procs:
            if p.poll() is None:
                p.kill()
        time.sleep(0.5)
        shutil.rmtree(scratch, ignore_errors=True)
    print("ALL PASS" if not fails else f"FAILED: {fails}", flush=True)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
