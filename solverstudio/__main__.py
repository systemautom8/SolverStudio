"""Entry point.

In the frozen (.exe) build sys.executable is ImpactStudio.exe, not python.exe, so the
child processes the app starts (mesher, example STEP writer, verification scripts) come
back through here. This dispatcher accepts the same forms python.exe does:
    -m module args...   -c code args...   script.py args...
and anything else starts the GUI.
"""
import runpy
import sys


def _dispatch(argv):
    if len(argv) >= 2 and argv[0] == "-m":
        sys.argv = [argv[1]] + argv[2:]
        runpy.run_module(argv[1], run_name="__main__", alter_sys=True)
        return True
    if len(argv) >= 2 and argv[0] == "-c":
        sys.argv = ["-c"] + argv[2:]
        exec(compile(argv[1], "<string>", "exec"), {"__name__": "__main__"})
        return True
    if argv and argv[0].lower().endswith(".py"):
        sys.argv = list(argv)
        import os
        sys.path.insert(0, os.path.dirname(os.path.abspath(argv[0])))
        runpy.run_path(argv[0], run_name="__main__")
        return True
    return False


def _start_log():
    """The windowed program has no console: whatever goes wrong before the window exists (a missing or quarantined file)
    is written to start.log, which the starter shows (packaging/allinone.cs)."""
    if sys.stderr is not None:
        return
    import os
    try:
        d = os.path.join(os.environ.get("LOCALAPPDATA") or os.path.expanduser("~"), "SolverStudio")
        os.makedirs(d, exist_ok=True)
        sys.stderr = open(os.path.join(d, "start.log"), "w", encoding="utf-8", buffering=1)
        if sys.stdout is None:
            sys.stdout = sys.stderr
    except OSError:
        pass


def run():
    if _dispatch(sys.argv[1:]):
        sys.exit(0)
    _start_log()
    from solverstudio.gui.main import main
    main()


if __name__ == "__main__":
    run()
