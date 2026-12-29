"""Can window tests run on this machine? tests/ci/run_shard.py starts this before them, as a process of its own.

Needed: a screen of 1920 x 1080 (the tests open windows of up to 1600 x 960), OpenGL 3.2 or newer in a window like the
program's, and a picture in it that is not empty. Prints what it finds; if something is missing, the last line says
what, with exit code 1. That this process ends by itself belongs to the check: with a software OpenGL, one that has
drawn can hang at its end (PyVista's GitHub action turns the threads of Mesa's off-screen driver off for that reason;
with the driver for windows, used here, 15 of 15 processes ended, 2026-12-25)."""
import re
import sys
import time

import numpy as np
import pyvista as pv
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication
from pyvistaqt import QtInteractor

QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)          # as the program does (solverstudio/gui/main.py)
app = QApplication([])
screen = app.primaryScreen()
w, h = (round(v * screen.devicePixelRatio()) for v in screen.size().toTuple())
view = QtInteractor()
view.resize(1200, 700)
view.show()
view.add_mesh(pv.Sphere(theta_resolution=60, phi_resolution=60), color="tomato", show_edges=True)
for _ in range(10):
    app.processEvents()
    time.sleep(0.02)
picture = np.asarray(view.screenshot(return_img=True))
about = dict(re.findall(r"^OpenGL (vendor|renderer|version) string: *(.*)$", view.render_window.ReportCapabilities(),
                        re.M))
t0 = time.time()
for _ in range(10):
    view.camera.azimuth += 3
    view.render()
ms = (time.time() - t0) * 100
view.close()
print(f"screen {w} x {h}; OpenGL {about.get('version', '(none)')}, {about.get('renderer', '(none)')}\n"
      f"{ms:.0f} ms for a picture of {picture.shape[1]} x {picture.shape[0]}", flush=True)
version = tuple(int(x) for x in re.findall(r"\d+", about.get("version", ""))[:2])
why = ("the screen is smaller than 1920 x 1080" if w < 1920 or h < 1080 else
       "there is no OpenGL 3.2" if version < (3, 2) else
       "the OpenGL picture is empty" if picture.std() < 5 else "")
if why:
    sys.exit(why)
