"""Run a study's solvers side by side (close-out C2 "faster turnaround").

Every solver of a study already runs in its own process and writes to its own folder, so they can run at the same
time: each in a thread of the run (runctl.active - its processes, Stop and the hang watchdog stay the run's), with
the threads only waiting on their processes. Memory decides how many run at once: each solver's peak is estimated
from the mesh (estimate_bytes - conservative) and the solvers in flight never need more than SHARE of the memory that
is free when the run starts; what does not fit waits for a slot. The answers are those of one at a time: the same
processes, inputs and folders.

    results = run_all(names, solve_one, est_bytes, log)      # results in the order of `names`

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


def run_all(names, solve_one, est_bytes, log=None, max_parallel=None):
    """solve_one(name) for every name, side by side as memory allows. Returns the results in the order of `names`.
    An exception of any solver (a Stopped run included) is raised once every started solver has ended - the first by
    the order of `names`."""
    names = list(names)
    if len(names) <= 1 or os.environ.get("SOLVERSTUDIO_SERIAL", "") == "1":
        return [solve_one(n) for n in names]
    budget = SHARE * free_bytes()
    per = float(est_bytes)
    slots = int(budget // per) if per > 0 else len(names)
    if max_parallel:
        slots = min(slots, int(max_parallel))
    slots = max(1, min(slots, len(names), os.cpu_count() or 1))
    if slots == 1:
        if log:
            log(f"Solvers one after another (estimated {per / 1e9:.1f} GB each, {budget / 1e9:.1f} GB to use)")
        return [solve_one(n) for n in names]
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
            if run is not None:
                run.check()                      # stopped while waiting for a slot: Stopped reaches the caller
        if run is not None and run.stopped:
            sem.release()
            break
        t = threading.Thread(target=body, args=(i, n), name=f"solver {n}", daemon=True)
        threads.append(t)
        t.start()
    for t in threads:
        while t.is_alive():
            t.join(0.5)
    for e in err:
        if e is not None:
            raise e
    if run is not None:
        run.check()
    return out
