"""IES LM-63 photometric files (".ies"): a lamp's luminous intensity in every direction, for a point source.

Format (docs/research_illumination.md, 8e - Lighting Analysts' LM-63 page and Autodesk's IES file help):
  lines before "TILT=" are description ("Without keywords, all information preceding the TILT= line is read as
  descriptive information"); "TILT=NONE" (INCLUDE / a file name are refused here); then, as whitespace-separated
  numbers: <# lamps> <lumens/lamp> <multiplier> <# vertical angles> <# horizontal angles> <photometric type>
  <units type> <width> <length> <height>, <ballast factor> <ballast lamp factor> <input watts>, the vertical angles
  ("listed in increasing order"), the horizontal angles ("listed in increasing order", the first 0) and the candela
  values, for each horizontal angle "starting with the value corresponding to the smallest vertical angle and moving
  up the associated vertical plane"; every candela value times the multiplier. Lumens per lamp: "the initial rated
  lumens for the lamp used in the test or -1 if absolute photometry is used".
Type C only (photometric type 1): "The poles of the web lie along the vertical axis, with the nadir corresponding to
a vertical angle of zero degrees"; "The horizontal axis corresponds to a horizontal angle of zero degrees and is
oriented parallel to the length of the luminaire". The last horizontal angle sets the symmetry: 0 axially symmetric,
90 symmetric in each quadrant, 180 symmetric about a vertical plane, more than 180 up to 360 none.
Horizontal angles increase counterclockwise seen from above (the right-hand rule about the upward axis) - the app's
convention for 360-degree files (an assumption; the public pages do not say).

What the tracers sample: a table of cells 0.5 deg in theta by 1 deg in phi over the whole sphere, the intensity in a
cell = the file's (bilinear between its angles) at the cell centre, uniform within the cell (per solid angle). The
lumens the study gives scale the distribution (relative photometry); the file's own lumens are reported.
"""
from __future__ import annotations

import math

import numpy as np

D_THETA = 0.5            # degrees: table cells in the vertical angle
D_PHI = 1.0              # degrees: in the horizontal angle
NT, NP = int(round(180 / D_THETA)), int(round(360 / D_PHI))


class Photometry:
    def __init__(self, v, h, cd, lumens_per_lamp, n_lamps, multiplier, name=""):
        self.v, self.h, self.cd = v, h, cd          # angles deg, candela (n_h, n_v) with the multiplier applied
        self.lumens_per_lamp, self.n_lamps, self.multiplier, self.name = lumens_per_lamp, n_lamps, multiplier, name
        self._table = None

    def intensity(self, theta_deg, phi_deg):
        """Candela at vertical angle theta (0 = nadir) and horizontal angle phi, with the file's symmetry."""
        th = np.asarray(theta_deg, float)
        ph = np.mod(np.asarray(phi_deg, float), 360.0)
        last = self.h[-1]
        if len(self.h) == 1 or last == 0:
            ph = np.zeros_like(ph)
        elif abs(last - 90) < 1e-9:
            ph = np.where(ph > 180, 360 - ph, ph)
            ph = np.where(ph > 90, 180 - ph, ph)
        elif abs(last - 180) < 1e-9:
            ph = np.where(ph > 180, 360 - ph, ph)
        H, CD = self.h, self.cd
        if len(H) > 1 and abs(last) > 1e-9 and abs(last - 90) > 1e-9 and abs(last - 180) > 1e-9 and last < 360 - 1e-9:
            # full-turn data ending before 360 (e.g. 0..345): wrap back to the 0 plane rather than extrapolating the
            # last interval (found 2026-12-13: 0..345 gave 213-219 cd at 355-359.5 where 100..200 cd belong; a falling
            # trend went negative)
            H, CD = np.append(H, 360.0), np.vstack([CD, CD[:1]])
        # vertical: outside the file's range the lamp gives no light
        inside = (th >= self.v[0] - 1e-9) & (th <= self.v[-1] + 1e-9)
        thc = np.clip(th, self.v[0], self.v[-1])
        if len(self.h) == 1:
            out = np.interp(thc, self.v, self.cd[0])
        else:
            # bilinear on the (phi, theta) grid
            jh = np.clip(np.searchsorted(H, ph, side="right") - 1, 0, len(H) - 2)
            h0, h1 = H[jh], H[jh + 1]
            t = np.where(h1 > h0, (ph - h0) / np.where(h1 > h0, h1 - h0, 1.0), 0.0)
            a = np.array([np.interp(x, self.v, CD[j]) for x, j in zip(np.ravel(thc), np.ravel(jh))]).reshape(thc.shape)
            b = np.array([np.interp(x, self.v, CD[j + 1]) for x, j in zip(np.ravel(thc), np.ravel(jh))]).reshape(thc.shape)
            out = (1 - t) * a + t * b
        return np.where(inside, out, 0.0)

    def table(self):
        """(intensity (NT, NP) cd, cos theta at the cell edges (NT + 1), phi edges deg (NP + 1)): the sampled table."""
        if self._table is None:
            te = np.linspace(0.0, 180.0, NT + 1)
            pe = np.linspace(0.0, 360.0, NP + 1)
            tc, pc = 0.5 * (te[:-1] + te[1:]), 0.5 * (pe[:-1] + pe[1:])
            T_, P_ = np.meshgrid(tc, pc, indexing="ij")
            I = self.intensity(T_, P_)
            self._table = (I, np.cos(np.radians(te)), pe)
        return self._table

    def flux(self):
        """Luminous flux of the table (lm): sum of I x solid angle."""
        I, ce, pe = self.table()
        dom = (ce[:-1] - ce[1:])[:, None] * np.radians(np.diff(pe))[None, :]
        return float((I * dom).sum())

    def sampling(self):
        """(cell probabilities (NT * NP,), cos edges, phi edges): probability = I x solid angle / flux."""
        I, ce, pe = self.table()
        dom = (ce[:-1] - ce[1:])[:, None] * np.radians(np.diff(pe))[None, :]
        w = (I * dom).ravel()
        if w.sum() <= 0:
            raise ValueError("The photometric file gives no light in any direction.")
        return w / w.sum(), ce, pe


def read(path):
    with open(path, encoding="latin-1") as fh:
        text = fh.read()
    return parse(text, name=path)


def parse(text, name=""):
    lines = text.replace("\r", "\n").split("\n")
    k = next((i for i, l in enumerate(lines) if l.strip().upper().startswith("TILT")), None)
    if k is None:
        raise ValueError("Not an IES LM-63 file: no TILT= line.")
    tilt = lines[k].split("=", 1)[1].strip().upper() if "=" in lines[k] else ""
    if tilt != "NONE":
        raise ValueError(f"The file's TILT={tilt or '?'}: only lamps without tilt data (TILT=NONE) are read.")
    nums = []
    for l in lines[k + 1:]:
        for tok in l.replace(",", " ").split():
            try:
                nums.append(float(tok))
            except ValueError:
                raise ValueError(f"The photometric file has a word where a number belongs: '{tok}'.") from None
    if len(nums) < 13:
        raise ValueError("The photometric file ends before its lamp and angle data.")
    n_lamps, lm, mult, nv, nh, ptype, _units, _w, _l, _h, _bf, _blf, _watts = nums[:13]
    nv, nh = int(nv), int(nh)
    if int(ptype) != 1:
        raise ValueError(f"Photometric type {int(ptype)}: only type C files (type 1, the common kind) are read.")
    need = 13 + nv + nh + nv * nh
    if nv < 2 or nh < 1 or len(nums) < need:
        raise ValueError(f"The photometric file has {len(nums) - 13} numbers after its header line, {need - 13} "
                         f"expected for {nv} vertical x {nh} horizontal angles.")
    v = np.array(nums[13:13 + nv])
    h = np.array(nums[13 + nv:13 + nv + nh])
    cd = np.array(nums[13 + nv + nh:need]).reshape(nh, nv) * mult
    if np.any(np.diff(v) <= 0) or (nh > 1 and np.any(np.diff(h) <= 0)):
        raise ValueError("The angles of the photometric file must increase.")
    if abs(h[0]) > 1e-9:
        raise ValueError("The first horizontal angle of the file must be 0.")
    last = h[-1]
    if not (last == 0 or abs(last - 90) < 1e-9 or abs(last - 180) < 1e-9 or 180 < last <= 360):
        raise ValueError(f"The last horizontal angle is {last:g}: it must be 0, 90, 180 or up to 360.")
    if np.any(cd < 0):
        raise ValueError("The photometric file has negative candela values.")
    return Photometry(v, h, cd, lm, int(n_lamps), mult, name=name)


def write(path, v, h, cd, lumens=-1.0, multiplier=1.0, title="SolverStudio test lamp"):
    """A minimal LM-63 file (used by the tests to make lamps with known distributions)."""
    v, h = np.asarray(v, float), np.asarray(h, float)
    cd = np.asarray(cd, float).reshape(len(h), len(v))
    out = ["IESNA:LM-63-2002", f"[TEST] {title}", "TILT=NONE",
           f"1 {lumens:g} {multiplier:g} {len(v)} {len(h)} 1 2 0 0 0", "1.0 1.0 0.0",
           " ".join(f"{x:g}" for x in v), " ".join(f"{x:g}" for x in h)]
    out += [" ".join(f"{x:.9g}" for x in row) for row in cd]
    with open(path, "w", encoding="ascii") as fh:
        fh.write("\n".join(out) + "\n")


def frame(nadir, zero_axis):
    """Lamp axes: (nadir unit, horizontal-zero unit, horizontal-90 unit): phi counterclockwise seen from above, i.e. the
    right-hand rule about the UP axis (-nadir): e90 = up x e0."""
    n = np.asarray(nadir, float)
    if not np.all(np.isfinite(n)) or np.linalg.norm(n) < 1e-12:
        raise ValueError("The lamp's downward axis must not be zero.")
    n = n / np.linalg.norm(n)
    a = np.asarray(zero_axis, float)
    a = a - (a @ n) * n
    if np.linalg.norm(a) < 1e-9:
        raise ValueError("The lamp's zero-degree axis must not be along its downward axis.")
    a = a / np.linalg.norm(a)
    up = -n
    return n, a, np.cross(up, a)


def direction(nadir_f, e0, e90, cos_theta, phi_rad):
    """World direction for (theta from nadir, phi from e0 towards e90)."""
    st = math.sqrt(max(0.0, 1.0 - cos_theta * cos_theta))
    return cos_theta * nadir_f + st * (math.cos(phi_rad) * e0 + math.sin(phi_rad) * e90)
