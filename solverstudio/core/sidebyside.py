"""Run a study's solvers side by side (close-out C2 "faster turnaround").

Every solver of a study already runs in its own process and writes to its own folder, so they can run at the same
time: each in a thread of the run (runctl.active - its processes, Stop and the hang watchdog stay the run's), with
the threads only waiting on their processes. Memory decides how many run at once: each solver's peak is estimated
from the mesh (estimate_bytes - conservative) and the solvers in flight never need more than SHARE of the memory that
is free when the run starts; what does not fit waits for a slot. The answers are those of one at a time: the same
processes, inputs and folders.

    results = run_all(names, solve_one, est_bytes, log)      # the finished ones, in the order of `names`
    pairs = run_all(names, solve_one, est_bytes, log, named=True)       # [(name, result)] of the finished ones

A solver that fails is left out, so `results` can be shorter than `names`: a caller that needs to know which solver
gave which result takes the pairs (review 2026-12-24: crack growth zipped `names` with the shorter list and ran /
attached the growth to the wrong solver).

SOLVERSTUDIO_SERIAL=1 runs them one after another (as before C2).
"""
import os
import threading

from . import runctl

SHARE = 0.7                    # of the memory free at the start


def free_bytes():
    try:
        import psutil
        return int(psutil.virtual_memory().available)
    except Exception:  # noqa: BLE001
        return 0


def estimate_bytes(n_nodes, base=0.4e9, per_node=60e3):
    """A conservative peak for one solver process on a mesh of n_nodes (quadratic tetrahedra, direct solve): the
    interpreter and libraries plus the factorised matrix (~60 kB a node measured as an upper bound on this PC's runs:
    11 k nodes about 0.3-0.7 GB per solver)."""
    return float(base + per_node * max(int(n_nodes), 0))


def run_all(names, solve_one, est_bytes, log=None, max_parallel=None, named=False):
    """solve_one(name) for every name, side by side as memory allows. Returns the results of the solvers that
    finished, in the order of `names` (named=True: [(name, result)] pairs - the list can be shorter than `names`).
    A solver that fails is left out and named in the others' notes; when none finished (or the run was stopped) the
    first exception by the order of `names` is raised, once every started solver has ended."""
    names = list(names)
    if len(names) <= 1:
        out = [solve_one(n) for n in names]
        return list(zip(names, out)) if named else out
    if os.environ.get("SOLVERSTUDIO_SERIAL", "") == "1" or max_parallel == 1:
        return _serial(names, solve_one, log, named)
    budget = SHARE * free_bytes()
    per = float(est_bytes)
    slots = int(budget // per) if per > 0 else len(names)
    if max_parallel:
        slots = min(slots, int(max_parallel))
    slots = max(1, min(slots, len(names), os.cpu_count() or 1))
    if slots == 1:
        if log:
            log(f"Solvers one after another (estimated {per / 1e9:.1f} GB each, {budget / 1e9:.1f} GB to use)")
        return _serial(names, solve_one, log, named)
    if log:
        log(f"Solvers side by side: {slots} at a time (estimated {per / 1e9:.1f} GB each, {budget / 1e9:.1f} GB to use)")
    run = runctl.current()
    out = [None] * len(names)
    err: list = [None] * len(names)
    sem = threading.Semaphore(slots)
    threads = []

    def body(i, n):
        try:
            with runctl.active(run):
                out[i] = solve_one(n)
        except BaseException as e:  # noqa: BLE001 - handed to the caller (Stopped included)
            err[i] = e
        finally:
            sem.release()

    for i, n in enumerate(names):
        while not sem.acquire(timeout=0.5):
            if run is not None and run.stopped:
                break
        if run is not None and run.stopped:
            # no other solver starts; those at work are waited for below, and then Stopped reaches the caller (until
            # 2026-12-25 it was raised here, while they still wrote into the study's folder: 2.5 s in the test)
            break
        t = threading.Thread(target=body, args=(i, n), name=f"solver {n}", daemon=True)
        threads.append(t)
        t.start()
    for t in threads:
        while t.is_alive():
            t.join(0.5)
    if run is not None:
        run.check()
    return _kept(names, out, err, log, named)


def _serial(names, solve_one, log, named=False):
    out, err = [], []
    for n in names:
        try:
            out.append(solve_one(n))
            err.append(None)
        except Exception as e:  # noqa: BLE001 - runctl.Stopped is let through below
            if isinstance(e, runctl.Stopped):
                raise
            out.append(None)
            err.append(e)
    return _kept(names, out, err, log, named)


def _kept(names, out, err, log, named=False):
    """The results of the solvers that finished (named: with their names). One that failed is named in the others'
    notes, and the verdict then says how many solvers there were (found 2026-12-21: one solver's failure threw away
    the other's finished result). Stopped, or nothing finished: the first error is raised."""
    for e in err:
        if isinstance(e, runctl.Stopped) or (e is not None and not isinstance(e, Exception)):
            raise e
    pairs = [(n, r) for n, r, e in zip(names, out, err) if e is None and r is not None]
    good = [r for _n, r in pairs]
    if not good:
        raise next(e for e in err if e is not None)
    for n, e in zip(names, err):
        if e is None:
            continue
        why = (str(e).strip() or type(e).__name__).splitlines()
        msg = f"{n} did not finish: {why[0] if len(why) == 1 else why[0] + ' ' + why[-1]}"[:400]
        if log:
            log(msg)
        for r in good:
            try:
                r.notes = list(getattr(r, "notes", None) or []) + [msg]
            except AttributeError:
                pass
    return pairs if named else good
