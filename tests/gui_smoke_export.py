"""GUI smoke: Export Video and Export Report from the results panel (static study and a frequency study).
Checks that the files exist, the video has the expected number of frames and a sensible size, the frames differ
(it really animates), the PDF is a PDF of non-trivial size and the HTML contains the verdict and the results table."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_export")
os.makedirs(OUT, exist_ok=True)


def main():
    import imageio
    import numpy as np
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:200])),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    ok = True
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    for stype in ("static", "frequency"):
        st = sm.StructStudy(name=f"Export {stype}", type=stype, material=materials.get(materials.DEFAULT).to_dict())
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, stype))
        w._add(ws, st.name, "load")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.05)
        st.fixtures.append(sm.Fixture("fixed", [ws.tess.find_face([0, 0, 0])]))
        if stype == "static":
            st.loads.append(sm.Load("force", [ws.tess.find_face([0, 0, 100])], 100.0, [0, -1, 0], "Force"))
        ws._changed()
        ws.run()
        t0 = time.time()
        while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 900:
            app.processEvents()
            time.sleep(0.05)
        if ws.results_panel is None:
            print("RUN FAILED", msgs)
            return 1
        rp = ws.results_panel
        n0 = len(msgs)
        v = rp.export_video(os.path.join(OUT, f"{stype}.mp4"))
        r = rp.export_report(os.path.join(OUT, f"{stype}_report.pdf"))
        good = bool(v) and bool(r) and not any(m[0] == "warning" for m in msgs[n0:])
        if good:
            rd = imageio.get_reader(v)
            fr = [np.asarray(f) for f in rd]
            rd.close()
            moving = float(np.abs(fr[0].astype(int) - fr[len(fr) // 3].astype(int)).mean())
            pdf = open(r, "rb").read()
            htm = open(r[:-4] + ".html", encoding="utf-8").read()
            good = (len(fr) >= 40 and fr[0].shape[0] > 300 and moving > 0.05 and pdf[:4] == b"%PDF" and len(pdf) > 20000
                    and "VERIFIED" in htm and "<table" in htm and rp._anim is None)
            print(f"{stype}: video {len(fr)} frames {fr[0].shape[1]}x{fr[0].shape[0]}, frame difference {moving:.2f}, "
                  f"{os.path.getsize(v) // 1024} kB; report PDF {len(pdf) // 1024} kB, HTML {len(htm)} chars  "
                  f"{'PASS' if good else 'FAIL'}")
        else:
            print(f"{stype}: export failed", msgs[n0:])
        ok &= good
    g = rp.export_video(os.path.join(OUT, "frequency.gif"))
    good = bool(g) and os.path.getsize(g) > 10000
    ok &= good
    print(f"gif: {os.path.getsize(g) // 1024 if g else 0} kB  {'PASS' if good else 'FAIL'}")
    # a report / CSV whose file is held open by another program (as a PDF viewer or Excel holds it: no write sharing)
    # is refused with a clear message - not "Report saved", not the crash dialog (review 2026-12-24)
    import ctypes
    from ctypes import wintypes
    k32 = ctypes.WinDLL("kernel32", use_last_error=True)
    k32.CreateFileW.restype = wintypes.HANDLE
    k32.CreateFileW.argtypes = [wintypes.LPCWSTR, wintypes.DWORD, wintypes.DWORD, wintypes.LPVOID, wintypes.DWORD,
                                wintypes.DWORD, wintypes.HANDLE]
    held_pdf, held_csv = os.path.join(OUT, "frequency_report.pdf"), os.path.join(OUT, "held_values.csv")
    open(held_csv, "w").close()
    handles = [k32.CreateFileW(p_, 0x80000000, 0x1, None, 3, 0x80, None) for p_ in (held_pdf, held_csv)]  # read, share read
    n0 = len(msgs)
    try:
        r2 = rp.export_report(held_pdf)
        c2 = rp.export_csv(held_csv)
    finally:
        for h_ in handles:
            k32.CloseHandle(h_)
    said = " | ".join(m[1] for m in msgs[n0:] if m[0] == "warning")
    good = (all(h_ not in (None, wintypes.HANDLE(-1).value) for h_ in handles) and r2 is None and c2 is None
            and "cannot be written" in said and "could not be written" in said
            and not any(m[0] == "information" and "saved" in m[1].lower() for m in msgs[n0:]))
    ok &= good
    print(f"held files: report {r2}, CSV {c2}; said '{said[:160]}'  {'PASS' if good else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
