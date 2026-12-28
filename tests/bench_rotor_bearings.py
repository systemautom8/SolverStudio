"""Rotor dynamics with bearings and speed (close-out B13, user 2026-12-10: "Rotor speed sweep with bearings"):
whirl frequencies vs speed (Campbell diagram) and forward critical speeds on the own finite elements and on ROSS,
against the exact solution of a rigid thin disk on a massless shaft (shaft density 1e-4 of steel).

  K1 Jeffcott rotor: 10 kg disk at mid-span, shaft 600 x 20 mm, rigid bearings: the critical speed is
     sqrt(48 EI / (L^3 m)) - the translational whirl does not change with speed (no tilt at mid-span)
  K2 the same on 5 kN/mm bearings: 1/k_eff = L^3/(48 EI) + 1/(2 k)
  K3 overhung disk (5 kg, 150 mm diameter) at the end of the shaft, 150 mm beyond the second bearing, rigid bearings:
     forward and backward whirl frequencies at 0, 6000 and 15000 rpm from the quartic of the disk's flexibility
     coefficients (overhanging beam), and the forward critical speed (gyroscopic stiffening)
  K4 the same on 20 kN/mm bearings
Tolerance 0.5 % on every frequency and critical speed, both solvers.
"""
import math
import os
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")

TOL = 0.005


def params(**kw):
    p = dict(L_m=0.6, d_mm=20.0, E_GPa=200.0, rho=7850e-4, disk_kg=10.0, disk_d_mm=200.0, elements=24,
             bearing_kN_mm=0.0, overhang_mm=0.0, speed_max_rpm=20000.0,
             disk_w_mm=0.01)            # thin: left out it follows from the density, here 400 m
    p.update(kw)
    return p


def close(a, b):
    return abs(a - b) <= TOL * abs(b)


def main():
    from solverstudio.modules.systems import rotor as R
    ok = True
    for tag, p, speeds_rpm in (("K1", params(), (0.0,)),
                               ("K2", params(bearing_kN_mm=5.0), (0.0,)),
                               ("K3", params(disk_kg=5.0, disk_d_mm=150.0, overhang_mm=150.0), (0.0, 6000.0, 15000.0)),
                               ("K4", params(disk_kg=5.0, disk_d_mm=150.0, overhang_mm=150.0, bearing_kN_mm=20.0),
                                (0.0, 6000.0, 15000.0))):
        ly = R.layout(p)
        mats = R.fe_matrices(ly)
        rot = R.ross_rotor(ly)
        fe = lambda s: R.fe_whirl(ly, s, mats=mats)                 # noqa: E731
        ro = lambda s: R.ross_whirl(rot, s)                          # noqa: E731
        good = True
        for n_rpm in speeds_rpm:
            W = n_rpm * R.RPM
            fw_ex, bw_ex = R.exact_whirl(ly, W)
            for name, fn in (("own FE", fe), ("ROSS", ro)):
                f, dr = fn(W)
                if W == 0.0:
                    # at rest every whirl pair is degenerate: 'forward' and 'backward' mean nothing - compare all
                    allf, allx = sorted(f), sorted(fw_ex + bw_ex)
                    fw, bw = allf[0::2], allf[1::2]
                    g = all(close(allf[i], allx[i]) for i in range(min(4, len(allx))))
                else:
                    fw, bw = sorted(f[dr > 0]), sorted(f[dr < 0])
                    # the exact roots against the solver's lowest whirl frequencies of the same direction
                    g = len(fw) >= min(2, len(fw_ex)) and len(bw) >= min(2, len(bw_ex)) and \
                        all(close(fw[i], fw_ex[i]) for i in range(min(2, len(fw_ex)))) and \
                        all(close(bw[i], bw_ex[i]) for i in range(min(2, len(bw_ex))))
                good &= g
                print(f"   {tag} {n_rpm:7.0f} rpm {name:7s}: forward {[round(x / R.RPM, 1) for x in fw[:2]]} rpm-equiv "
                      f"(exact {[round(x / R.RPM, 1) for x in fw_ex[:2]]}), backward "
                      f"{[round(x / R.RPM, 1) for x in bw[:2]]} (exact {[round(x / R.RPM, 1) for x in bw_ex[:2]]})  "
                      f"{'ok' if g else 'FAIL'}", flush=True)
        crit_ex = R.exact_critical(ly)
        smax = 1.5 * max(crit_ex) if crit_ex else 2000.0
        for name, fn in (("own FE", fe), ("ROSS", ro)):
            c = R.criticals(fn, smax, samples=31)
            g = len(c) >= len(crit_ex) and all(close(c[i], crit_ex[i]) for i in range(len(crit_ex)))
            good &= g
            print(f"   {tag} {name:7s} forward critical speeds {[round(x / R.RPM, 1) for x in c]} rpm "
                  f"(exact {[round(x / R.RPM, 1) for x in crit_ex]})  {'ok' if g else 'FAIL'}", flush=True)
        ok &= good
        print(f"{tag} {'PASS' if good else 'FAIL'}", flush=True)
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
