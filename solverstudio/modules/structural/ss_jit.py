"""FEniCSx form compiler on Windows without Visual Studio: CFFI (which FFCx uses to build each form) is made to
compile with the GCC of the Windows solver pack (conda-forge MinGW-w64 UCRT GCC) instead of looking for Microsoft's
compiler. Self-contained (no SolverStudio imports): imported by the FEniCSx scripts when they run on Windows.

    import ss_jit; ss_jit.install()

FFCx writes C17 code; CFFI's own code generator turns it into a Python extension source, which is compiled here
into <module>.pyd in FFCx's cache folder, where FFCx then imports it. Nothing else of CFFI or FFCx is changed.
SOLVERSTUDIO_JIT=msvc leaves CFFI alone (setuptools then looks for Visual Studio, as on a developer PC).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import sysconfig

_DONE = []


def gcc_path():
    """gcc.exe of the pack: next to this Python (conda layout Library\\bin), else on PATH."""
    for d in (os.path.join(sys.base_prefix, "Library", "bin"), os.path.join(sys.prefix, "Library", "bin")):
        p = os.path.join(d, "gcc.exe")
        if os.path.isfile(p):
            return p
    return shutil.which("gcc")


def install():
    if _DONE or sys.platform != "win32" or os.environ.get("SOLVERSTUDIO_JIT", "").lower() == "msvc":
        return
    gcc = gcc_path()
    if not gcc:
        return
    import cffi

    def compile(self, tmpdir=".", verbose=0, target=None, debug=None):   # noqa: A001 - CFFI's own method name
        module_name, _source, _ext, kwds = self._assigned_source
        os.makedirs(tmpdir, exist_ok=True)
        c_file = os.path.join(tmpdir, module_name + ".c")
        self.emit_c_code(c_file)
        out = os.path.join(tmpdir, module_name + ".pyd")
        # the environment's own include / lib folders, given here as well: conda's gcc specs name them with the
        # absolute path the pack was built at (conda.specs: -isystem <prefix>/Library/include), which is wrong once
        # the pack folder has been copied somewhere else
        lib_inc = os.path.join(sys.base_prefix, "Library", "include")
        inc = [sysconfig.get_paths()["include"]] + list(kwds.get("include_dirs", []))
        pylib = f"python{sys.version_info[0]}{sys.version_info[1]}"
        # -D__STDC_NO_COMPLEX__: DOLFINx itself is built with Microsoft's compiler, which defines it, so its view of
        # the form structs (ufcx.h) has no complex kernels; without it GCC adds two pointers to ufcx_integral and
        # DOLFINx reads the fields after them from the wrong place ("geometry element does not match", hash 0)
        cmd = ([gcc, "-shared", "-O2", "-std=c17", "-DNDEBUG", "-D__STDC_NO_COMPLEX__", "-static-libgcc"] +
               [f"-I{d}" for d in inc] + ["-isystem", lib_inc] +
               [c_file, "-o", out, f"-L{sys.base_prefix}", f"-L{os.path.join(sys.base_prefix, 'libs')}", f"-l{pylib}"])
        r = subprocess.run(cmd, capture_output=True, text=True, errors="replace",
                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        if r.returncode != 0 or not os.path.isfile(out):
            raise cffi.VerificationError("GCC could not compile the form:\n" + (r.stderr or r.stdout)[-3000:])
        if verbose:
            print(" ".join(cmd))
        return out

    cffi.FFI.compile = compile
    _DONE.append(gcc)
