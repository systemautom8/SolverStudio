"""Build the README's commercial-benchmark table from tests/_out/commercial/results_*.json (newest row per case):
    python tests/make_bench_table.py <folder that holds tests/_out> README.md   (replaces the @@BENCH_TABLE@@ marker)"""
import glob
import json
import os
import sys

root = sys.argv[1]
draft = sys.argv[2]
rows = {}
for f in sorted(glob.glob(os.path.join(root, "tests", "_out", "commercial", "results_*.json")), key=os.path.getmtime):
    for r in json.load(open(f, encoding="utf-8")):
        rows[(r["case"], r["label"])] = r                        # later files replace older rows
lines = ["| Case | Quantity | Target | This app (error) | Published by | Result |", "|---|---|---|---|---|---|"]
def natural(case):
    """'C8.10' after 'C8.9': digits compared as numbers."""
    import re
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", case)]


for (case, label), r in sorted(rows.items(), key=lambda kv: natural(kv[0][0])):
    app = ", ".join(f"{k} {v:.5g} ({r['error_pct'][k]:+.2f} %)" for k, v in r["app"].items())
    lines.append(f"| {case} | {label} | {r['target']:g} {r['unit']} | {app} | {r['vendors']} | "
                 f"{'PASS' if r['pass'] else '**FAIL**'} |")
table = "\n".join(lines)
s = open(draft, encoding="utf-8").read()
assert "@@BENCH_TABLE@@" in s
open(draft, "w", encoding="utf-8").write(s.replace("@@BENCH_TABLE@@", table))
print(table)
