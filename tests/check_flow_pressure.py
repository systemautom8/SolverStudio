"""Pressure of a Flow study on a part (structural/pfield.py, structural/fsi.py): the load itself, before any stress can
be believed. The flow folders are written by tests/flow_folder.py with a pressure that is known exactly (linear along
the part: it lies in the space of the mapping, so the limit below is round-off of the 4-byte numbers in the files, with
room to spare). Every check but D4, P3, P5 and V4 failed on the program as it was before 2026-12-25 (what it did is in
brackets).

Limit on the load: 0.1 % of the local pressure, away from the two ends (there a Flow result has its first value half a
cell inside the fluid). Reason: a linear field is mapped without error, 4-byte numbers carry 7 digits.

D1 air flow, 998 kg/m3 typed in the study: the load is the flow's own pressure (was 829 x too large)
D2 the same from a run without the Flow window's record: the density comes from the OpenFOAM case
D3 a folder that says nothing and no density typed: refused (was silently 1000 kg/m3)
D4 a folder that says nothing, density typed: used
G1 gas: the absolute pressure less 101,325 Pa on the other side of the wall (was the absolute pressure x density)
G2 gas without the Flow window's record    G3 gas flowing around a part: less the pressure of the free stream
G4 gas: the pressure on the other side as typed
P1 the part 12 mm away from the flow, P2 the flow drawn 1000 x smaller (units), P4 the flow ends before the face does:
   refused by name with the distance (was loaded with the pressure of the nearest cell)
P3 a round wall against the flat facets of a coarse flow mesh, P5 half a millimetre off with 2 mm flow cells: accepted
V1-V6 the structural solvers agree, the Flow study is ... V1 UNVERIFIED, V2 stopped before it settled, V3 never
   cross-checked, V5 not possible to cross-check, V6 not confirmed (its mesh too coarse for both flow solvers): the
   verdict is not "verified" (was) and the result says why. V4 VERIFIED: verified
T1 heat and stress with a flow pressure as the only load: the support reaction is compared (was left out)
S1 a two-way study given to a mesh check or design study: refused (was solved as one-way, without a word)
W1 two-way: the density of the .flow file (was the one typed, 998 at first)    W2 a gas there: refused by name
W3 two-way with a scale factor other than 1: refused (the flow and the wall must feel the same pressure)
W4 two-way over time: one liquid, 1000 kg/m3 and 0.1 Pa s, described as Newtonian, as a power law and as a paste with
   n = 1, needs the same shortest time step, 10 x radius^2 / kinematic viscosity = 40 s (was 40, 4000 and 4 s)
W5 two-way: what the flow solution remarks on itself stands in full under the result (was a number at most)
"""
import copy
import os
import shutil
import sys
import tempfile
import types

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))
import flow_folder as ff  # noqa: E402
from solverstudio.core import materials, mesher  # noqa: E402
from solverstudio.modules.structural import fsi, model, pfield, solvers  # noqa: E402

LIMIT = 1e-3
COARSE = "The results still change by 9 % with the cell size, more than the 5 % allowed between the solvers."
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
BAD = []


def check(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def said(fn, *a, **k):
    """The message of the refusal, or None when it was accepted."""
    try:
        fn(*a, **k)
    except (ValueError, RuntimeError) as e:
        return str(e)
    return None


class Part:
    """A bar 10 x 10 x 40 mm wetted on its face y = 5, or a tube 5 / 6 x 40 mm wetted inside."""

    def __init__(self, tmp, kind="bar"):
        dims = {"x": 10, "y": 10, "z": 40} if kind == "bar" else {"ro": 6.0, "ri": 5.0, "h": 40.0}
        geo = {"kind": "box" if kind == "bar" else "tube", "path": "", "dims": dims, "scale_to_mm": 1.0}
        self.mesh = mesher.run_mesher(geo, "mesh2" if kind != "bar" else "mesh", 3.0, 0.5,
                                      os.path.join(tmp, "mesh_" + kind))
        m = self.mesh
        if kind == "bar":
            self.wet = m.find_face([0, 5, 20])
        else:
            rad = {q: np.linalg.norm(m.nodes[m.face_nodes([q])][:, :2], axis=1) for q in m.faces}
            self.wet = min(m.faces, key=lambda q: abs(rad[q].mean() - 5.0) + 10 * np.ptp(rad[q]))
        self.root = m.find_face([0, 0, 0])

    def study(self, src, value=1.0, **k):
        return model.StructStudy(name="part", type=k.pop("type", "static"), material=MAT,
                                 fixtures=[model.Fixture("fixed", [self.root])],
                                 loads=[model.Load("pressure_field", [self.wet], value)], pfield_src=src, **k)


def load_error(part, src, exact):
    """Largest error of the nodal load against the exact pressure (Pa at z in mm), 5 mm away from the ends."""
    st = pfield.resolve(part.study(src), part.mesh)
    ids = part.mesh.face_nodes([part.wet])
    z = part.mesh.nodes[ids, 2]
    keep = (z > 5) & (z < 35)
    got = np.asarray(st.pfield, float)[ids][keep] * 1e6
    want = exact(z[keep])
    k = int(np.argmax(np.abs(got / want - 1)))
    return abs(got[k] / want[k] - 1), got[k], want[k]


def main():
    tmp = tempfile.mkdtemp(prefix="flowp_")
    fold = lambda n: os.path.join(tmp, n)                                                        # noqa: E731
    try:
        bar, pipe = Part(tmp), Part(tmp, "tube")
        duct = ff.box([-5, 5, 0], [5, 15, 40], 2.0)                                # the fluid above the wetted face
        liquid = lambda X: 1000.0 + 50.0 * X[:, 2]                                          # noqa: E731
        gas = lambda X: 151325.0 + 500.0 * X[:, 2]                                          # noqa: E731

        def load(tag, src, exact, text, part=bar):
            try:
                e, got, want = load_error(part, src, exact)
                check(tag, e < LIMIT, f"{text}: {got:,.1f} Pa where the flow has {want:,.1f} Pa ({e * 100:.3g} % off, "
                                      f"limit {LIMIT * 100:g} %)")
            except (ValueError, RuntimeError) as err:
                check(tag, False, f"{text}: refused ({err})")

        def refused(tag, src, words, text, part=bar):
            msg = said(pfield.resolve, part.study(src), part.mesh)
            check(tag, msg is not None and all(w in msg for w in words),
                  f"{text}: " + (f"refused: {msg}" if msg else "ACCEPTED"))

        pl = lambda z: 1000.0 + 50.0 * z                                                        # noqa: E731
        air = ff.write(fold("air"), duct, liquid, density=1.204, fluid="Air")
        load("D1", {"kind": "flow", "dir": air, "rho": 998.0}, pl, "air flow, 998 kg/m3 typed")
        oil = ff.write(fold("oil"), duct, liquid, density=870.0, fluid="Oil", record=False)
        load("D2", {"kind": "flow", "dir": oil, "rho": 998.0}, pl, "oil flow run by a script, 998 kg/m3 typed")
        mute = ff.write(fold("mute"), duct, liquid, density=870.0, record=False, case=False)
        refused("D3", {"kind": "flow", "dir": mute}, ["density"], "no density anywhere")
        load("D4", {"kind": "flow", "dir": mute, "rho": 870.0}, pl, "no record, the right density typed")

        pg = lambda z: 151325.0 + 500.0 * z                                                     # noqa: E731
        g1 = ff.write(fold("gas"), duct, gas, gas=101325.0)
        load("G1", {"kind": "flow", "dir": g1, "rho": 998.0}, lambda z: pg(z) - 101325.0, "gas in a duct")
        g2 = ff.write(fold("gas2"), duct, gas, gas=101325.0, record=False)
        load("G2", {"kind": "flow", "dir": g2, "rho": 998.0}, lambda z: pg(z) - 101325.0,
             "gas in a duct, run by a script")
        g3 = ff.write(fold("gas3"), duct, gas, gas=50000.0, kind="external")
        load("G3", {"kind": "flow", "dir": g3, "rho": 998.0}, lambda z: pg(z) - 50000.0,
             "gas around a part, free stream 50 kPa")
        load("G4", {"kind": "flow", "dir": g1, "rho": 998.0, "p_ref": 120000.0}, lambda z: pg(z) - 120000.0,
             "gas, 120 kPa on the other side")

        far = ff.write(fold("far"), ff.box([-5, 17, 0], [5, 27, 40], 2.0), liquid)
        refused("P1", {"kind": "flow", "dir": far, "rho": 998.0}, ["12 mm"], "part 12 mm away from the flow")
        small = ff.write(fold("small"), ff.box([-.005, .005, 0], [.005, .015, .04], .002),
                         lambda X: 1000.0 + 5e4 * X[:, 2])
        refused("P2", {"kind": "flow", "dir": small, "rho": 998.0}, ["1000 times", "units"],
                "flow drawn 1000 times smaller")
        facets = ff.write(fold("tube"), ff.tube(5.0, 40.0, 4, 12, 20), liquid)
        load("P3", {"kind": "flow", "dir": facets, "rho": 998.0}, pl,
             "round wall, 12 flat facets in the flow mesh (0.17 mm apart)", pipe)
        short = ff.write(fold("short"), ff.box([-5, 5, 0], [5, 15, 24], 2.0), liquid)
        refused("P4", {"kind": "flow", "dir": short, "rho": 998.0}, ["mm"], "the flow ends 16 mm before the face does")
        near = ff.write(fold("near"), ff.box([-5, 5.5, 0], [5, 15.5, 40], 2.0), liquid)
        load("P5", {"kind": "flow", "dir": near, "rho": 998.0}, pl, "0.5 mm off, flow cells 2 mm")

        for tag, text, want, kw in (
                ("V1", "Flow study UNVERIFIED (12 % between its solvers)", False, dict(cross="disagree", worst=0.12)),
                ("V2", "Flow study stopped before it settled", False,
                 dict(unsettled="The run stopped at its iteration limit before the goals settled.")),
                ("V3", "Flow study never cross-checked", False, dict(cross=None)),
                ("V4", "Flow study VERIFIED", True, dict(cross="verified")),
                ("V5", "Flow study solved by one solver only", False,
                 dict(cross="unsupported", message="SU2 has no non-Newtonian viscosity models")),
                ("V6", "Flow study not confirmed", False, dict(cross="unconverged", message=COARSE))):
            st = bar.study({"kind": "flow", "dir": ff.write(fold(tag), duct, liquid, **kw), "rho": 998.0})
            r = solvers.run("scikit-fem", st, bar.mesh, fold("run_" + tag))
            r2 = copy.deepcopy(r)       # a second structural solver that agrees to six digits (to the last one: a copy)
            r2.disp, r2.reaction = r2.disp * (1 + 1e-6), np.asarray(r2.reaction) * (1 + 1e-6)
            r2.solver = "second solver"
            v = solvers.verdict(st, [r, r2])[0]
            why = str((getattr(r, "flow", None) or {}).get("why"))
            check(tag, (v == "verified") == want and kw.get("message", "") in why, f"{text}: verdict '{v}', {why}")

        st = bar.study({"kind": "flow", "dir": air, "rho": 1.204}, type="thermal_stress")
        r = types.SimpleNamespace(disp=np.ones((4, 3)), temp=np.full(4, 20.0), reaction=np.array([0.0, -1.0, 0.0]),
                                  solver="x")
        for k in ("joule_w", "current_a", "volt", "coupling", "frames", "times", "fidx", "fracture", "freqs", "factors",
                  "cdamage", "mfg", "harm", "shock", "vibro", "fw", "mag", "peeq", "ceeq"):
            setattr(r, k, None)
        check("T1", "reaction force (N)" in model.key_outputs(st, r),
              "heat and stress, flow pressure only: compared are " + ", ".join(model.key_outputs(st, r)))

        # ---- two-way: the flow is replaced by a written folder (the coupling loop, the density, the mapping are the
        # program's)
        from flowstudio import model as fmodel
        fst = fmodel.Study(name="duct", type="internal")
        fst.fluid = dict(fst.fluid, name="Air", density=1.204)
        fst.boundaries = [fmodel.Boundary("inlet_velocity", [1], 1.0), fmodel.Boundary("outlet_pressure", [2], 0.0)]
        proj = fold("duct.flow")
        fst.save(proj)

        def flow(fs, fdir, deform):
            ff.write(fdir, duct, liquid, density=1.204, fluid="Air")
            return {}, types.SimpleNamespace(goal_table=lambda pl_: [("Pressure drop", 1.0, "Pa")], unsettled="")

        two = {"flow_project": proj, "iterations": 4, "relax": 1.0, "tol": 0.01, "rho": 998.0}
        st = bar.study({"kind": "flow", "dir": air, "rho": 998.0}, fsi=two)
        msg = said(solvers.run, "scikit-fem", st, bar.mesh, fold("oneway"))
        check("S1", msg is not None and "wo-way" in msg, "two-way study solved outside its coupling (mesh check, "
              "design study): " + (f"refused: {msg}" if msg else "ACCEPTED as one-way"))
        c = fsi.couple(st, bar.mesh, fold("couple"), "scikit-fem", run_flow=flow)
        ids = bar.mesh.face_nodes([bar.wet])
        z = bar.mesh.nodes[ids, 2]
        keep = (z > 5) & (z < 35)
        f = np.asarray(c["pfield"])[ids][keep] * 1e6 / pl(z[keep])
        check("W1", np.abs(f - 1).max() < LIMIT, "two-way, air in the .flow file, 998 kg/m3 typed: load / pressure of "
              f"the flow {f.min():.4f} to {f.max():.4f}")
        fst.gas.enabled = True
        fst.save(fold("gas.flow"))
        st.fsi = dict(two, flow_project=fold("gas.flow"))
        msg = said(fsi.couple, st, bar.mesh, fold("couple2"), "scikit-fem", run_flow=flow)
        check("W2", msg is not None and "gas" in msg,
              "two-way with a gas flow: " + (f"refused: {msg}" if msg else "ACCEPTED"))
        st = bar.study({"kind": "flow", "dir": air, "rho": 998.0}, value=2.0, fsi=two)
        msg = said(fsi.couple, st, bar.mesh, fold("couple3"), "scikit-fem", run_flow=flow)
        check("W3", msg is not None and "scale" in msg.lower(), "two-way with scale factor 2: "
              + (f"refused: {msg}" if msg else "ACCEPTED"))
        from flowstudio import fluids
        same = (fluids.Fluid("oil", 1000.0, 0.1), fluids.Fluid("oil", 1000.0, 0.001, model="powerLaw", K=0.1, n=1.0),
                fluids.Fluid("oil", 1000.0, 0.0, model="HerschelBulkley", K=0.1, n=1.0))
        real, solvers.run = solvers.run, lambda *a, **k: types.SimpleNamespace(freqs=[1000.0])
        try:
            need = [fsi.quasi_steady_check(st, bar.mesh, tmp, "scikit-fem", dict(D_in_m=0.04, U=0.1, bbox=[[0, 0, 0], [
                40, 40, 40]]), q, [(0.0, 0.5), (30.0, 1.0)])["need"] for q in same]
        finally:
            solvers.run = real
        check("W4", all(abs(v / 40 - 1) < 1e-6 for v in need), "one liquid described in three ways, shortest time step "
              + ", ".join(f"{v:.4g}" for v in need) + " s (40)")
        import json
        with open(os.path.join(c["flow_dir"], "run_notes.json"), "w", encoding="utf-8") as fh:
            json.dump({"plan": {}, "notes": ["The passage is only 2 cells wide."]}, fh)
        lines = fsi.state(dict(settings=dict(two, flow_project=proj), flow_dir=c["flow_dir"], converged=True,
                               flow_cross=("verified", [], 0.01, "")))["lines"]
        check("W5", any("only 2 cells wide" in s for s in lines), f"under a two-way result: {lines[-1]}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("ALL PASS" if not BAD else f"FAIL: {BAD}")
    return 0 if not BAD else 1


if __name__ == "__main__":
    sys.exit(main())
