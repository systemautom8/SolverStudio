"""Extract the C/2 and 1C constant-current discharges of Chen et al. 2020's LG M50 validation data into
tests/data/chen2020_lgm50_discharges.csv (used by tests/bench_battery_battmo.py).

Source: Zenodo record 4032561 (https://doi.org/10.5281/zenodo.4032561, licence CC-BY-4.0), "Experimental data for
'Development of Experimental Techniques for Parameterization of Multi-scale Lithium-ion Battery Models'" - Chang-Hui
Chen, Ferran Brosa Planella, Kieran O'Regan, Dominika Gastol, W. Dhammika Widanage, Emma Kendrick; supplement to
J. Electrochem. Soc. 167 080534 (2020). Three cells (LGM50_cell02/03/04.csv, Maccor exports); the discharges are
cycle 3 step 12 (C/2, 2.5 A) and cycle 4 step 17 (1C, 5 A). Only the columns the benchmark needs are kept; the rows
are the instrument's own (every 30 s), unchanged.

    .venv\\Scripts\\python tests\\make_chen2020_data.py [folder with the three csv files]
(without a folder the three files are downloaded from Zenodo into a temporary folder, md5-checked and deleted)
"""
import csv
import hashlib
import os
import shutil
import sys
import tempfile
import urllib.request

FILES = {"LGM50_cell02.csv": "0bbf959cbfc367296ec69d7a74d2f5c1", "LGM50_cell03.csv": "a09cbd8eff0af55dfe9bc8728fa89908",
         "LGM50_cell04.csv": "f17615476283d2e15087165697ff9d7c"}
URL = "https://zenodo.org/api/records/4032561/files/{}/content"
STEPS = {("3", "12"): "C/2", ("4", "17"): "1C"}      # (Cycle C, Step) of the discharges kept
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "chen2020_lgm50_discharges.csv")
HEADER = ("# Chen et al. 2020 LG M50 validation discharges (C/2 and 1C, three cells), from Zenodo record 4032561\n"
          "# https://doi.org/10.5281/zenodo.4032561 - licence CC-BY-4.0 (https://creativecommons.org/licenses/by/4.0/)\n"
          "# Authors: Chang-Hui Chen, Ferran Brosa Planella, Kieran O'Regan, Dominika Gastol, W. Dhammika Widanage,\n"
          "# Emma Kendrick. Supplement to J. Electrochem. Soc. 167 080534 (2020), https://doi.org/10.1149/1945-7111/ab9050\n"
          "# Extracted by tests/make_chen2020_data.py: columns Step Time [s], Current [A], Voltage [V], Capacity [Ah],\n"
          "# Temperature Cell [degC] of the discharge steps (cycle 3 step 12 = C/2, cycle 4 step 17 = 1C); values unchanged.\n")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def rows_of(path, cell):
    with open(path, encoding="latin-1", newline="") as fh:
        rows = list(csv.reader(fh))
    head = next(i for i, r in enumerate(rows) if r and r[0].strip() == "Rec")
    out = []
    for r in rows[head + 1:]:
        if len(r) < 14 or not r[0].strip().isdigit():
            continue
        rate = STEPS.get((r[2].strip(), r[3].strip()))
        if rate and r[10].strip() == "D":
            out.append((rate, cell, r[5].strip(), r[8].strip(), r[9].strip(), r[6].strip(), r[13].strip()))
    return out


def main(folder=None):
    tmp = None
    if not folder:
        folder = tmp = tempfile.mkdtemp(prefix="chen2020_")
        for f in FILES:
            urllib.request.urlretrieve(URL.format(f), os.path.join(folder, f))
    try:
        data = []
        for f, m in FILES.items():
            p = os.path.join(folder, f)
            if md5(p) != m:
                raise SystemExit(f"{f}: md5 does not match the Zenodo record")
            data += rows_of(p, f[len("LGM50_"):-len(".csv")])
    finally:
        if tmp:
            shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        fh.write(HEADER)
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(("rate", "cell", "t_s", "I_A", "V", "Q_Ah", "T_cell_C"))
        w.writerows(data)
    print(f"{OUT}: {len(data)} rows")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
