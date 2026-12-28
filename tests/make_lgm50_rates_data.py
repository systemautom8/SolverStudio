"""Extract the reference data of tests/bench_battery_ref.py into two small files:

tests/data/lgm50_measured_rates.csv   constant-current discharges of LG M50 cells measured at 25 degC, from a full
    charge to 2.5 V: 0.1C, 0.5C, 1C and 2C (four cells each) and C/10 and 1.5C (three other cells)
tests/data/comsol_dfn_marquis2019.csv   the terminal voltage of a published COMSOL solution of the Doyle-Fuller-Newman
    equations at 0.1C, 0.5C, 1C, 2C and 3C

Sources (opened 2026-12-25; every downloaded file is checked against its checksum below):
(1) F. Brosa Planella, M. Sheikh, W. D. Widanage, "Systematic derivation and validation of a reduced thermal-
    electrochemical model for lithium-ion batteries using asymptotic methods", Electrochimica Acta 388 (2021) 138524,
    section 4.2; data: https://github.com/brosaplanella/TEC-reduced-model (folder data/25degC), licence BSD-3-Clause.
    The first of the two discharges of each cell is kept, as in the paper's own comparison. Cell 791's temperature is
    left empty: the authors say its thermocouple was faulty.
(2) Zenodo record 4032561 (https://doi.org/10.5281/zenodo.4032561, CC-BY-4.0), supplement to C.-H. Chen et al.,
    J. Electrochem. Soc. 167 (2020) 080534: cycle 2 step 7 (C/10) and cycle 5 step 22 (1.5C); its C/2 and 1C are in
    chen2020_lgm50_discharges.csv already.
(3) https://github.com/pybamm-team/pybamm-data, release v1.0.1, comsol_*.json, licence BSD-3-Clause; the set-up is in
    PyBaMM's notebook "compare-comsol-discharge-curve".
The values are the instruments' own (or COMSOL's own); of the measured curves about POINTS rows per discharge are kept,
nearest to equal steps of charge, always with the first and the last one.

    .venv\\Scripts\\python tests\\make_lgm50_rates_data.py [folder with all the source files]
(without a folder the files, 53 MB, are downloaded into a temporary folder and deleted afterwards)
"""
import csv
import hashlib
import json
import os
import shutil
import sys
import tempfile
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "lgm50_measured_rates.csv")
OUT_COMSOL = os.path.join(HERE, "data", "comsol_dfn_marquis2019.csv")
POINTS = 100
TEC = "https://raw.githubusercontent.com/brosaplanella/TEC-reduced-model/978f8c38005892d98f1204b71422f6ff64c32acd/data/25degC/"
TEC_FILES = {   # file: (rate, sha-256)
    "Cell781_0p1C_25degC.csv": ("0.1C", "8a55538774f4106b6f98cc49ebc10978d1bef247dc1e585a3c3ed2e8482595e2"),
    "Cell782_0p1C_25degC.csv": ("0.1C", "d70ad9b1f2b91197e016f448231bec7699c3223ce7316b1295308ccc92afebb2"),
    "Cell783_0p1C_25degC.csv": ("0.1C", "ec6ee88ea50e6a8df77d0eb8927f9054d0cf07655b2ab03b7892cfceba585656"),
    "Cell784_0p1C_25degC.csv": ("0.1C", "81d9ca8db66651c51107e6ed7bbb98386c390ea173f3d5d806e4c965c6e3c958"),
    "Cell785_0p5C_25degC.csv": ("0.5C", "9be11091243ab1585a1e337e4be8fbb831765db8247d5d21a196e821e164170c"),
    "Cell786_0p5C_25degC.csv": ("0.5C", "bc0aebe017a06458407a92e0284dbc9269cfe8313ac356af45c1385ca670d6f8"),
    "Cell787_0p5C_25degC.csv": ("0.5C", "4fd58337a6b8fc94cdc6d6c33f83cb28d8c720bab80c61bace592e126014980b"),
    "Cell788_0p5C_25degC.csv": ("0.5C", "43c68c66851189b7fe1bd2f731a40f0112f66ade386f46320dc27cc9f8cbb30e"),
    "Cell789_1C_25degC.csv": ("1C", "641c89e6a5221939cc20e194c1e8565a71c4e3fbc7a870f935f5b787db9c3713"),
    "Cell790_1C_25degC.csv": ("1C", "d50ad6da00d54d7aadf8e7c680f4885580e8bce263756fe8bfd4c0ec0720a4f5"),
    "Cell791_1C_25degC.csv": ("1C", "6823c6812b5d8afb76091a11f156613b0c7a619882d944dbec61768934386e7f"),
    "Cell792_1C_25degC.csv": ("1C", "52fa3f318ce2d96ed70468ace6c941f4b9a505c6615cbd4ebb6c36b78c9a3afa"),
    "Cell793_2C_25degC.csv": ("2C", "a08459e63be8fadf155f65c1f80de294989ade52e6b2a7076046159140dd445b"),
    "Cell794_2C_25degC.csv": ("2C", "beee0a5d6f2a96806eb52212f3a4e4061bcdfef9b39e22e26a4eab00ac1a77f0"),
    "Cell795_2C_25degC.csv": ("2C", "39cbc59e7b343050f0804fe1a3d45a1c47290b676eeb916ff98f8e87fe893ee7"),
    "Cell796_2C_25degC.csv": ("2C", "2ca02a7654dbb2692a8a1cf59051206c2fc7ef9c09f96c2abe17cc0cbb438cad")}
NO_TEMPERATURE = ("Cell791_1C_25degC.csv",)
CHEN = "https://zenodo.org/api/records/4032561/files/{}/content"
CHEN_FILES = {"LGM50_cell02.csv": "0bbf959cbfc367296ec69d7a74d2f5c1",      # md5, as Zenodo gives it
              "LGM50_cell03.csv": "a09cbd8eff0af55dfe9bc8728fa89908", "LGM50_cell04.csv": "f17615476283d2e15087165697ff9d7c"}
CHEN_STEPS = {("2", "7"): "C/10", ("5", "22"): "1.5C"}                     # (Cycle C, Step)
COMSOL = "https://github.com/pybamm-team/pybamm-data/releases/download/v1.0.1/comsol_{}C.json"
COMSOL_FILES = {
    "01": ("0.1", "bc5136fe961e269453bdc31fcaa97376d6f8c347d570fd30ce4b7660c68ae22c"),
    "05": ("0.5", "3b044135ad88bdb88959304a33fe42b654d5ef7ef79d1271dd909cec55b257fb"),
    "1": ("1", "d45e3ab482c497c37ebbc68898da22bab0b0263992d8f2302502028bfd5ba0e9"),
    "2": ("2", "15c2637f54bf1639621c58795db859cb08611c8182b7b20ade10e4c3e2839a5b"),
    "3": ("3", "11d5afccb70be85d4ac7e61d413c6e0f5e318e1635b1347c9a3c6784119711e6")}
BSD3 = """# Redistribution and use in source and binary forms, with or without modification, are permitted provided that the
# following conditions are met: 1. Redistributions of source code must retain the above copyright notice, this list of
# conditions and the following disclaimer. 2. Redistributions in binary form must reproduce the above copyright notice,
# this list of conditions and the following disclaimer in the documentation and/or other materials provided with the
# distribution. 3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or
# promote products derived from this software without specific prior written permission. THIS SOFTWARE IS PROVIDED BY
# THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
# THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
# COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR
# BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
# (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.
"""
HEADER = """# Measured constant-current discharges of LG M50 cells at 25 degC, full charge to 2.5 V. Made by
# tests/make_lgm50_rates_data.py from two published data sets (rows selected, values unchanged):
# set "TEC": F. Brosa Planella, M. Sheikh, W. D. Widanage, Electrochimica Acta 388 (2021) 138524,
# https://github.com/brosaplanella/TEC-reduced-model - BSD 3-Clause License, Copyright (c) 2020, Ferran Brosa Planella.
# All rights reserved.
""" + BSD3 + """# set "Chen": Zenodo record 4032561, https://doi.org/10.5281/zenodo.4032561 - licence CC-BY-4.0
# (https://creativecommons.org/licenses/by/4.0/), authors Chang-Hui Chen, Ferran Brosa Planella, Kieran O'Regan,
# Dominika Gastol, W. Dhammika Widanage, Emma Kendrick; supplement to J. Electrochem. Soc. 167 (2020) 080534.
# Columns: set, rate, cell, time from the start of the discharge [s], current [A], voltage [V], charge delivered [Ah],
# energy delivered [Wh], cell surface temperature [degC] (empty: the authors call this cell's thermocouple faulty).
"""
HEADER_COMSOL = """# Terminal voltage [V] over time [s] of a constant-current discharge, COMSOL solution of the Doyle-Fuller-Newman
# equations, cell data of Marquis et al. 2019 with 1 m2 of electrode, 24 A at 1C. Made by tests/make_lgm50_rates_data.py
# from https://github.com/pybamm-team/pybamm-data release v1.0.1 (comsol_01C, 05C, 1C, 2C, 3C .json; voltage only,
# values unchanged) - BSD 3-Clause License, Copyright (c) 2024, PyBaMM Team.
""" + BSD3


def digest(path, kind):
    h = hashlib.new(kind)
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def thinned(rows, q_col):
    """About POINTS rows at equal steps of charge, with the first and the last one."""
    q = [float(r[q_col]) for r in rows]
    keep, k = [], 0
    for i in range(POINTS):
        want = q[0] + (q[-1] - q[0]) * i / (POINTS - 1)
        while k < len(q) - 1 and abs(q[k + 1] - want) <= abs(q[k] - want):
            k += 1
        keep.append(k)
    keep = sorted(set(keep) | {0, len(rows) - 1})
    return [rows[i] for i in keep]


def tec_rows(path, name, rate):
    with open(path, encoding="latin-1", newline="") as fh:
        rows = list(csv.reader(fh))
    h = next(i for i, r in enumerate(rows) if r and r[0] == "Step")
    col = {n: k for k, n in enumerate(rows[h]) if n}
    data = [r for r in rows[h + 2:] if len(r) > 8 and r[0].strip()]
    i0 = next(i for i, r in enumerate(data) if r[col["Status"]] == "DCH")
    i1 = next(i for i in range(i0, len(data)) if data[i][col["Status"]] != "DCH")
    tcol = col["LogTempMid"] if "LogTempMid" in col else col["LogTemp001"]
    q0, e0 = float(data[i0][col["AhAccu"]]), float(data[i0][col["WhAccu"]])
    out = []
    for r in data[i0:i1]:
        out.append(("TEC", rate, name[4:7], r[col["Step Time"]], f"{-float(r[col['Current']]):.5f}", r[col["Voltage"]],
                    f"{q0 - float(r[col['AhAccu']]):.5f}", f"{e0 - float(r[col['WhAccu']]):.5f}",
                    "" if name in NO_TEMPERATURE else f"{float(r[tcol]):.1f}"))
    return thinned(out, 6)


def chen_rows(path, name):
    with open(path, encoding="latin-1", newline="") as fh:
        rows = list(csv.reader(fh))
    h = next(i for i, r in enumerate(rows) if r and r[0].strip() == "Rec")
    out = {}
    for r in rows[h + 1:]:
        if len(r) < 14 or not r[0].strip().isdigit() or r[10].strip() != "D":
            continue
        rate = CHEN_STEPS.get((r[2].strip(), r[3].strip()))
        if rate:
            out.setdefault(rate, []).append(("Chen", rate, name[len("LGM50_cell"):-4], r[5].strip(), r[8].strip(),
                                             r[9].strip(), r[6].strip(), r[7].strip(), r[13].strip()))
    return [x for rate in CHEN_STEPS.values() for x in thinned(out[rate], 6)]


def main(folder=None):
    tmp = None
    if not folder:
        folder = tmp = tempfile.mkdtemp(prefix="lgm50_")
        for f in TEC_FILES:
            urllib.request.urlretrieve(TEC + f, os.path.join(folder, f))
        for f in CHEN_FILES:
            urllib.request.urlretrieve(CHEN.format(f), os.path.join(folder, f))
        for k in COMSOL_FILES:
            urllib.request.urlretrieve(COMSOL.format(k), os.path.join(folder, f"comsol_{k}C.json"))
    try:
        for f, want, kind in ([(f, s, "sha256") for f, (_r, s) in TEC_FILES.items()]
                              + [(f, m, "md5") for f, m in CHEN_FILES.items()]
                              + [(f"comsol_{k}C.json", s, "sha256") for k, (_c, s) in COMSOL_FILES.items()]):
            if digest(os.path.join(folder, f), kind) != want:
                raise SystemExit(f"{f}: the checksum does not match the published file")
        data = []
        for f, (rate, _s) in TEC_FILES.items():
            data += tec_rows(os.path.join(folder, f), f, rate)
        for f in CHEN_FILES:
            data += chen_rows(os.path.join(folder, f), f)
        comsol = []
        for k, (rate, _s) in COMSOL_FILES.items():
            with open(os.path.join(folder, f"comsol_{k}C.json"), encoding="utf-8") as fh:
                d = json.load(fh)
            comsol += [(rate, repr(float(t)), repr(float(v))) for t, v in zip(d["time"], d["voltage"])]
    finally:
        if tmp:
            shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    for path, header, columns, rows in (
            (OUT, HEADER, ("set", "rate", "cell", "t_s", "I_A", "V", "Q_Ah", "E_Wh", "T_cell_C"), data),
            (OUT_COMSOL, HEADER_COMSOL, ("rate", "t_s", "V"), comsol)):
        with open(path, "w", encoding="utf-8", newline="") as fh:
            fh.write(header)
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(columns)
            w.writerows(rows)
        print(f"{os.path.basename(path)}: {len(rows)} rows, {os.path.getsize(path) / 1024:.0f} kB")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
