You are working on SolverStudio (C:\Users\MMATT\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is close-out item **C3 "Robust GUI"** from
docs/plan_closeout_2026-12-10.md (read section C and the rules at the top first). The owner's words: "Implement ...
Robust GUI".

## Goal ("done when")
* No Python traceback ever reaches the user: one exception hook (sys.excepthook + threading.excepthook + Qt message
  handler) shows a short plain message ("Something went wrong in <action>; your studies are safe; a report was saved
  to <path>") and writes a full report (traceback, app version, study type, last log lines) to a reports folder. The
  app keeps running.
* Open studies are autosaved (every few minutes and before every run) to a recovery folder; after a crash or a forced
  close the next start offers them back (a simple dialog: restore / discard). A clean exit leaves no recovery files.
  Use the existing study save/load code (find it - Study > Save / Open) rather than a new format.
* Every run can be stopped from the GUI (the run dialog's Stop button or the Run All queue): it stops only the
  processes this app started for that run (child process trees by PID - never anything else; never taskkill by image
  name), and the study is marked "stopped". A solver that crashes or hangs (no output for a set time - make the limit
  generous and per solver) marks the study failed with the reason, and the app keeps working.
* A GUI abuse test `tests/gui_abuse_all.py` that, for EVERY workspace type in the New Study catalog (`gui/main.py`
  CATALOG): creates the study (examples where they exist), opens every panel from the toolbar and the tree, sets every
  field to empty / zero / negative / huge / last combo entry / nonsense text where the widget allows text, presses OK
  and Cancel, triggers every toolbar action in each state (geometry still loading, ready, running, results shown),
  closes the tab while a run is going, and checks: no unhandled exception (install a hook that records them), no UI
  pause over 2 s (a QTimer heartbeat), the app still responds at the end. Fix every crash it finds at its cause (not by
  swallowing it). `tests/gui_abuse_param.py` exists already for the parametric studies - follow its style and extend
  the idea to all workspaces. Add the new test to `tests/run_all.py`.
* Write the results into docs/plan_closeout_2026-12-10.md (Status table, row C3: date, what was found and fixed,
  numbers) and a README section.

## Rules (the owner's, binding)
* Work in your git worktree/branch; commit with
  `git -c user.name="SolverStudio (pending author)" -c user.email="pending@localhost" commit` and end every message with
  the two lines:
  Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
  Claude-Session: https://claude.ai/code/session_01BciBz4v63rHt9fUFeUMiXR
* Never kill or touch processes you did not start (the owner may have SOLIDWORKS, Altium etc. open); never touch
  `Documents\SolverStudio_release` or its test processes. Stop buttons must only ever stop this app's own children.
* Do not change solver numerics; only robustness. Keep the GUI simple and consistent with the existing workspaces
  (SOLIDWORKS-Simulation style); no new pop-ups during Run All (the workspaces have a `_quiet` flag).
* Check free RAM / commit before heavy runs (31 GB RAM PC, other jobs run at the same time); at most one heavy solver
  job at a time from you. The C: SSD is failing: no large scratch files.
* After GUI edits: py_compile, import every GUI module, run the GUI smoke tests of the workspaces you touched
  (`tests/gui_smoke_*.py`), and launch the real app (`SolverStudio.bat`) and open every changed dialog.
* Report back: the crashes found (where, why, the fix), the abuse test result, and anything the owner must decide.
