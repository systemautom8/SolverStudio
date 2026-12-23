"""Write THIRD_PARTY_NOTICES.md: every component the all-in-one exe bundles, with its licence as the component itself
states it (Python package metadata, or the licence file shipped with the solver) and where its source is.

    python packaging/third_party_notices.py [out.md]

Nothing is typed in from memory: a package whose metadata names no licence is listed as "see the package"."""
import importlib.metadata as md
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

SOLVERS = [
    ("SU2 8.6.0 (Windows build)", "GNU Lesser General Public License v2.1",
     "packaging/licenses/SU2_LICENSE.md (from github.com/su2code/SU2, LICENSE.md)", "https://github.com/su2code/SU2"),
    ("OpenCourant (continuation of OpenRadioss)", "GNU Affero General Public License v3 or later (its COPYRIGHT.md)",
     "packaging/licenses/OpenCourant_COPYRIGHT.md, packaging/licenses/OpenCourant_AGPL-3.0.txt (gnu.org); "
     "third-party library licences in solvers/OpenCourant/licenses", "https://github.com/OpenCourant/OpenCourant"),
    ("Elmer FEM (CSC, Windows build without GUI / MPI)", "GNU GPL v2 / LGPL v2.1 (the build's own license_texts)",
     "solvers/Elmer/share/elmersolver/license_texts", "https://github.com/ElmerCSC/elmerfem"),
    ("DualSPHysics v6.0 - unofficial build made by SolverStudio from the official source (commit 92c27e03c0fd), not "
     "an official DualSPHysics release; GenCase, PartVTK and the other tools are the official prebuilt files, "
     "unchanged", "GNU Lesser General Public License v2.1 or later",
     "packaging/licenses/DualSPHysics_LGPL-2.1.txt (the repository's LICENSE); solvers/DualSPHysics/"
     "README_SOLVERSTUDIO.txt says how it was built", "https://github.com/DualSPHysics/DualSPHysics"),
    ("NVIDIA CUDA Runtime 12.8 (cudart_static, linked into DualSPHysics6.0_win64.exe)",
     "NVIDIA CUDA Toolkit End User License Agreement: a distributable file (its Attachment A)",
     "packaging/licenses/NVIDIA_CUDA_EULA.txt (from the conda-forge cuda-cudart-static 12.8.90 package)",
     "https://docs.nvidia.com/cuda/eula/"),
]


def lic_of(d):
    m = d.metadata
    for key in ("License-Expression", "License"):
        v = (m.get(key) or "").strip()
        if v and len(v) < 120 and "\n" not in v:
            return v
    cls = [c.split("::")[-1].strip() for c in (m.get_all("Classifier") or []) if c.startswith("License ::")]
    if cls:
        return "; ".join(cls)
    return "see the package (no licence field in its metadata)"


def home_of(d):
    m = d.metadata
    url = m.get("Home-page") or ""
    for pu in (m.get_all("Project-URL") or []):
        name, _, u = pu.partition(",")
        if not url and name.strip().lower() in ("homepage", "source", "repository", "source code"):
            url = u.strip()
    return url.strip() or "-"


def main(out):
    rows = []
    for d in md.distributions():
        name = d.metadata.get("Name")
        if not name or name.lower() in ("pip", "debugpy") or name.lower().startswith("pymupdf"):   # (not bundled)
            continue
        rows.append((name, d.version, lic_of(d), home_of(d)))
    rows.sort(key=lambda r: r[0].lower())
    L = ["# Third-party software in SolverStudio-AllInOne.exe", "",
         "SolverStudio itself is licensed under the GNU General Public License, version 3 or (at your option) any later",
         "version (GPL-3.0-or-later): see `LICENSE`.", "",
         "SolverStudio's all-in-one program bundles the components below. Each keeps its own licence; the texts ship",
         "inside the program (unpacked to `%LOCALAPPDATA%\\SolverStudio\\pkg\\<id>\\`) and in this repository",
         "(`packaging/licenses/`). Source code of each component is at the address given.",
         "", "## Solvers", "", "| Component | Licence | Licence text | Source |", "|---|---|---|---|"]
    L += [f"| {a} | {b} | {c} | {d} |" for a, b, c, d in SOLVERS]
    L += ["", f"## Python {sys.version.split()[0]} (Python Software Foundation License) and its packages", "",
          "Licences as each package's own metadata states them.", "", "| Package | Version | Licence | Home |",
          "|---|---|---|---|"]
    L += [f"| {n} | {v} | {l.replace('|', '/')} | {h} |" for n, v, l, h in rows]
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print(f"{out}: {len(SOLVERS)} solvers, {len(rows)} packages")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "THIRD_PARTY_NOTICES.md"))
