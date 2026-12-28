"""Johnson-Cook on OpenRadioss and on the program's own explicit solver, each against the exact formulas (request
2026-12-10, item 22: "stress-state-dependent failure (Johnson-Cook D1-D3, published data) ... verify"; the Taylor bar
needs the strength's rate and heat terms). The own solver has them since 2026-12-25 and is judged alone, too.

A 10 mm cube on three symmetry rollers is pulled or pushed through its top face at 10 m/s. It deforms homogeneously,
so every element sees the same stress state.

Failure, test constants D1 0.1, D2 0.6, D3 -1.2, D5 0 (mean-stress convention, sigma* = sigma_m / sigma_VM):
  J1 uniaxial tension         sigma* = 1/3        eps_f = 0.1 + 0.6 exp(-0.4)  = 0.502
  J2 plane-strain tension     sigma* = 1/sqrt(3)  eps_f = 0.1 + 0.6 exp(-0.69) = 0.400   (y = 10 mm face on a roller)
  J3 uniaxial compression     sigma* = -1/3       eps_f = 0.1 + 0.6 exp(0.4)   = 0.995
  J4 uniaxial tension with the rate term D4 0.1, reference rate 1/s (the deck turns it into 1/ms): the damage sum
     integrated along the run's own strain-rate history (v / L(t)), eps_f = 0.502 (1 + 0.1 ln(rate / 1 per s))
  With the other convention (sigma* = p / sigma_VM) J1 and J3 would swap - the sign is what this test pins down.
  Measured in OpenRadioss: the plastic strain in the last frame before the elements are deleted and the extrapolated
  next frame; the exact value must lie in that bracket widened by 2 %. In the own solver: the plastic strain of the
  first and of the last element at its deletion, both within 2 %.
Strength (a published-style set: the deck writes c, EPS_DOT_0 with flagVP = 1, m, T_melt, rho cp, T_r):
  J5 rate term: A 300, B 500 MPa, n 0.5, C 0.1, reference 1/s, no heating - the von Mises stress of the run against
     (A + B eps_p^n)(1 + C ln(rate_p / 1 per s)) at the run's own plastic strain and plastic strain rate, within 2 %
  J6 adiabatic heating: C 0, m 1, T_melt 1000 K, T_r 300 K, rho cp 3.5325e-3 J/(mm^3 K): the stress against
     (A + B eps_p^n)(1 - T*) with T = T_r + (plastic work) / (rho cp) integrated from the run's own stress, within 2 %
  J7 the temperature term of the failure strain: J6 pulled until it breaks, D1 0.1, D2 0.6, D3 -1.2, D5 2: the damage
     sum of eps_f = 0.502 (1 + 2 T*) with the T* of J6's formula along the pull (without heat it would break at 0.502)
"""
import math
import os
import sys
import threading

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_jc_failure")
D_TEST = (0.1, 0.6, -1.2, 0.0, 0.0)
V = 10.0                      # m/s = mm/ms
L0 = 10.0


def _study(tag, plane, sign, t_end, mat, frames):
    from impactstudio import model as imod, mesher as imesh
    work = os.path.join(OUT, tag)
    mesh = imesh.run_mesher({"kind": "box", "path": "", "dims": {"x": L0, "y": L0, "z": L0}, "scale_to_mm": 1.0},
                            "mesh", 2.5, 0.5, os.path.join(work, "mesh"))
    P = mesh.nodes
    lo, hi = P.min(0), P.max(0)
    faces = {}
    for f in mesh.faces:
        c = P[np.unique(mesh.face_nodes([f]))].mean(0)
        for ax in range(3):
            if abs(c[ax] - lo[ax]) < 1e-6:
                faces[("lo", ax)] = f
            if abs(c[ax] - hi[ax]) < 1e-6:
                faces[("hi", ax)] = f
    st = imod.Study(name=tag, type="dynamic")
    st.geometry = imod.Geometry(kind="box", dims={"x": L0, "y": L0, "z": L0})
    st.bodies = [imod.BodySetup(tag=t, name=nm, material=mat.to_dict()) for t, nm in zip(mesh.bodies, mesh.body_names)]
    rollers = [faces[("lo", 0)], faces[("lo", 1)], faces[("lo", 2)]] + ([faces[("hi", 1)]] if plane else [])
    st.fixtures = [imod.Fixture(kind="roller", faces=[f], name=f"roller {f}") for f in rollers]
    st.loads = [imod.Load(kind="velocity", faces=[faces[("hi", 2)]], value=V, direction=[0.0, 0.0, float(sign)],
                          curve="constant", name="pull")]
    st.run = imod.RunSettings(end_time_ms=t_end, frames=frames, self_contact=False, auto_mass_scaling=False)
    return st, mesh, work


def _own(tag, plane, sign, t_end, mat, frames=250):
    """The same cube on the program's own explicit solver."""
    from solverstudio.modules.impact import explicit
    st, mesh, _work = _study(tag, plane, sign, t_end, mat, frames)
    return explicit.run(st, mesh)


def _run(tag, plane, sign, t_end, mat, frames=250):
    from impactstudio import deck, solver, results
    st, mesh, work = _study(tag, plane, sign, t_end, mat, frames)
    rw = os.path.join(work, "radioss")
    _s, _e, t_run = deck.write(st, mesh, rw)
    sp = os.path.join(rw, "model_0000.rad")
    txt = open(sp).read()
    # the app's 'prescribed velocity' drives only the chosen direction (Z here), so the pulled face is free sideways
    # and the cube deforms homogeneously (until 2026-12-10 it held X and Y too and this test removed those cards)
    assert txt.count("/IMPVEL/") == 1, txt.count("/IMPVEL/")
    done, res = threading.Event(), {}
    job = solver.Job(solver.find_install(), rw, "model", t_run,
                     on_done=lambda ok, msg: (res.update(ok=ok, msg=msg), done.set()))
    job.start()
    if not done.wait(1800):
        job.cancel()
        raise RuntimeError("OpenRadioss did not finish in 30 min")
    if not res["ok"]:
        raise RuntimeError(res["msg"][:400])
    return results.Frames(rw), txt


def failure_metal(tag, D, eps0_s):
    from impactstudio import materials as im, jc
    name = f"Test metal ({tag})"
    jc.FAIL[name] = dict(D=D, eps0=eps0_s, src="test constants")
    # a tensile strength reached at a strain of 0.9 keeps the tension uniform (no neck) beyond the failure strains
    return im.Material(name, 7850, 200.0, 0.3, 300.0, 450.0, 0.9, 1.0)


def own_failure(tag, plane, sign, t_end, mat, exact):
    """(verdict, text) of the own solver: the plastic strain of every element when it is deleted."""
    r = _own(tag, plane, sign, t_end, mat, frames=10)
    p = r["peeq_fail"][np.isfinite(r["peeq_fail"])]
    if not len(p):
        return False, f"no element deleted, plastic strain {r['peeq_max']:.4f} at the end"
    good = abs(p.min() / exact - 1) <= 0.02 and abs(p.max() / exact - 1) <= 0.02
    return good, (f"{len(p)} of {r['n_elements']} elements deleted at eps_p {p.min():.4f} to {p.max():.4f} "
                  f"({(p.min() / exact - 1) * 100:+.1f} .. {(p.max() / exact - 1) * 100:+.1f} % of {exact:.4f})")


def failure_case(tag, plane, sign, t_end, mat):
    fr, _txt = _run(tag, plane, sign, t_end, mat)
    first = next((i for i in range(len(fr)) if fr.broken(i)[0] > 0), None)
    if first is None or first < 2:
        return None, None, fr.broken(len(fr) - 1)
    pe = [float(np.max(fr.values(i, "peeq")[0])) for i in (first - 2, first - 1)]
    return (pe[1], pe[1] + (pe[1] - pe[0])), fr.times[first - 1], fr.broken(first)


def exact_rate_failure(D, eps0_s):
    """J4: integrate sum(d eps_p / eps_f) for uniaxial tension at constant end velocity V: L = L0 + V t,
    eps_p = ln(L/L0) - sigma/E (the elastic part, from the hardening law), rate = V / L per ms."""
    from impactstudio import materials as im
    curve = im.Material("x", 7850, 200.0, 0.3, 300.0, 450.0, 0.9, 1.0).hardening()
    L = L0 + V * np.linspace(0.0, 3.0, 300001)
    q = np.linspace(0.0, 3.0, 300001)
    ep = np.interp(np.log(L / L0), q + curve.stress(q) / 200e3, q)
    rate_s = V / L * 1e3                               # 1/ms -> 1/s
    ef = (D[0] + D[1] * math.exp(D[2] / 3.0)) * (1.0 + D[3] * np.log(np.maximum(rate_s / eps0_s, 1.0)))
    dmg = np.cumsum(np.diff(ep, prepend=0.0) / ef)
    return float(ep[np.argmax(dmg >= 1.0)]) if dmg[-1] >= 1.0 else float("nan")


def exact_hot_failure(full):
    """J7: the plastic strain at which sum(d eps_p / eps_f) reaches 1 with the metal heating itself (J6's formula)."""
    p = np.linspace(0.0, 4.0, 400001)
    dp = p[1]
    s0 = full["A"] + full["B"] * p ** full["n"]
    # dT*/dp = s0 (1 - T*) / (rho cp (T_melt - T_room)) with m = 1: a linear equation, solved exactly
    w = np.concatenate([[0.0], np.cumsum(0.5 * (s0[1:] + s0[:-1]) * dp)])                          # MPa
    hot = 1.0 - np.exp(-w / (full["rho"] * full["cp"] * 1e-6 * (full["T_melt"] - full["T_room"])))
    D = full["D"]
    ef = (D[0] + D[1] * math.exp(D[2] / 3.0)) * (1.0 + D[4] * hot)
    dmg = np.concatenate([[0.0], np.cumsum(0.5 * (1 / ef[1:] + 1 / ef[:-1]) * dp)])
    return float(np.interp(1.0, dmg, p))


def strength_case(tag, full, own=False):
    """J5 / J6: the run's mean stress and plastic strain per frame, against the strength formula."""
    from impactstudio import materials as im, jc
    name = f"Test JC strength ({tag})"
    jc.FULL[name] = full
    mat = im.Material(name, full["rho"], full["E"], full["nu"], full["A"], 400.0, 0.3, 0.0)
    if own:
        r = _own(tag, False, +1, 0.6, mat, frames=120)
        card = ["own solver"]
        t = np.array([f[0] for f in r["frames"]])
        sv, ep = (np.array([float(np.mean(f[k])) for f in r["frames"]]) for k in (2, 3))         # MPa, -
    else:
        fr, txt = _run(tag, False, +1, 0.6, mat, frames=120)
        card = txt[txt.find("/MAT/PLAS_JOHNS"):].splitlines()[:12]
        t = np.asarray(fr.times)
        ep = np.array([float(np.mean(fr.values(i, "peeq")[0])) for i in range(len(fr))])
        sv = np.array([float(np.mean(fr.values(i, "vm")[0])) for i in range(len(fr))])           # MPa
    rate = np.gradient(ep, t) * 1e3                                                           # 1/ms -> 1/s
    A, B, n = full["A"], full["B"], full["n"]
    base = A + B * np.maximum(ep, 1e-12) ** n
    if full["C"]:
        model = base * (1.0 + full["C"] * np.log(np.maximum(rate / full["eps0"], 1.0)))
    else:
        rcp = full["rho"] * full["cp"] * 1e-9                                                 # J/(mm^3 K)
        w = np.concatenate([[0.0], np.cumsum(0.5 * (sv[1:] + sv[:-1]) * np.diff(ep))]) * 1e-3  # MPa -> J/mm^3
        T = full["T_room"] + w / rcp
        model = base * (1.0 - ((T - full["T_room"]) / (full["T_melt"] - full["T_room"])) ** full["m"])
    sel = (ep > 0.1) & (ep < 0.6)
    dev = np.abs(sv[sel] / model[sel] - 1)
    return float(dev.max()) if sel.any() else float("nan"), ep[sel], sv[sel], model[sel], card


def main():
    from impactstudio import jc, materials as im
    ok = True
    cases = [("J1 uniaxial tension, sigma* = 1/3", "j1", False, +1, 0.9, D_TEST, 1.0,
              jc.failure_strain(D_TEST, 1 / 3)),
             ("J2 plane-strain tension, sigma* = 1/sqrt(3)", "j2", True, +1, 0.7, D_TEST, 1.0,
              jc.failure_strain(D_TEST, 1 / math.sqrt(3))),
             ("J3 uniaxial compression, sigma* = -1/3", "j3", False, -1, 0.8, D_TEST, 1.0,
              jc.failure_strain(D_TEST, -1 / 3))]
    d4 = (0.1, 0.6, -1.2, 0.1, 0.0)
    cases.append(("J4 uniaxial tension with the rate term (D4 0.1, reference 1/s)", "j4", False, +1, 1.6, d4, 1.0,
                  exact_rate_failure(d4, 1.0)))
    base = dict(rho=7850.0, E=200.0, nu=0.3, A=300.0, B=500.0, n=0.5, eps0=1.0, eps0_f=1.0, D=(1e3, 0, 0, 0, 0),
                src="test constants")
    hot = dict(base, C=0.0, m=1.0, T_melt=1000.0, T_room=300.0, cp=450.0)
    metal = [(title, tag, plane, sign, t_end, failure_metal(tag, D, eps0), ex)
             for title, tag, plane, sign, t_end, D, eps0, ex in cases]
    jc.FULL["Test hot failure"] = full = dict(hot, D=(0.1, 0.6, -1.2, 0.0, 2.0))
    metal.append(("J7 uniaxial tension with heating, D5 2", "j7", False, +1, 1.0,
                  im.Material("Test hot failure", 7850, 200.0, 0.3, 300.0, 400.0, 0.3, 1.0), exact_hot_failure(full)))
    for title, tag, plane, sign, t_end, mat, ex in metal:
        try:
            good, text = own_failure(tag, plane, sign, t_end, mat, ex)
        except Exception as e:  # noqa: BLE001
            good, text = False, f"ERROR {e}"
        ok &= good
        print(f"{title}, own solver: {text}  {'PASS' if good else 'FAIL'}", flush=True)
        try:
            br, t_fail, brk = failure_case(tag, plane, sign, t_end, mat)
        except Exception as e:  # noqa: BLE001
            print(f"{title}: ERROR {e}  FAIL", flush=True)
            ok = False
            continue
        if br is None:
            print(f"{title}: no element deleted ({brk} at the end)  FAIL", flush=True)
            ok = False
            continue
        good = br[0] * 0.98 <= ex <= br[1] * 1.02
        ok &= good
        print(f"{title}: deleted between eps_p {br[0]:.4f} and {br[1]:.4f} (t {t_fail:.4g} ms, {brk[0]} of {brk[1]} "
              f"elements at once); exact {ex:.4f}  {'PASS' if good else 'FAIL'}", flush=True)
    for title, tag, full in (
            ("J5 strength rate term (C 0.1, reference 1/s, plastic strain rate)", "j5",
             dict(base, C=0.1, m=0.0, T_melt=0.0, T_room=0.0, cp=0.0)),
            ("J6 adiabatic heating and thermal softening (m 1, T_melt 1000 K, rho cp 3.53e-3 J/mm^3K)", "j6",
             hot)):
        for who in ("OpenRadioss", "own solver"):
            try:
                dev, ep, sv, mo, card = strength_case(tag, full, own=who == "own solver")
            except Exception as e:  # noqa: BLE001
                print(f"{title}, {who}: ERROR {e}  FAIL", flush=True)
                ok = False
                continue
            good = dev < 0.02
            ok &= good
            k = np.linspace(0, len(ep) - 1, 4).astype(int) if len(ep) else []
            pts = ", ".join(f"eps_p {ep[i]:.3f}: {sv[i]:.1f} vs {mo[i]:.1f} MPa" for i in k)
            print(f"{title}, {who}: largest deviation {dev * 100:.2f} % over eps_p 0.1-0.6 ({pts})  "
                  f"{'PASS' if good else 'FAIL'}", flush=True)
            if not good:
                print("   card:", " | ".join(card))
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
