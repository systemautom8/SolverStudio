## Rules (the owner's, binding)
* Read docs/plan_closeout_2026-12-10.md first (rules at the top, sections B and C) and the README chapters of the
  study types you touch. A result is VERIFIED only when two independent solvers agree, or one solver matches an exact
  answer for EVERY scored output; never show a single-solver result as verified (amber "not cross-checked").
* Every new capability: a benchmark in `tests/` against exact answers or published reference data (numbers quoted),
  added to `tests/run_all.py`; GUI changes: a GUI smoke test that opens and applies every changed panel and runs the
  study to its verdict.
* Every constant, formula or published value you rely on: verbatim quote + URL in a `docs/research_*.md` file. No
  archives (web.archive.org), no user-agent tricks, no licensed standards downloaded; if a site refuses automated
  reading, drop it and use another source.
* GUI: simple and consistent with the existing workspaces (SOLIDWORKS-Simulation style: toolbar, tree, one panel at a
  time, results panel with the verdict banner, the value table per solver, views). No pop-ups during Run All (the
  workspaces have a `_quiet` flag).
* Work in your git worktree/branch; commit with
  `git -c user.name="SolverStudio (pending author)" -c user.email="pending@localhost" commit` and end every message with
  the two lines:
  Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
  Claude-Session: https://claude.ai/code/session_01BciBz4v63rHt9fUFeUMiXR
* Never kill or touch processes you did not start (the owner may have SOLIDWORKS, Altium etc. open); never touch
  `Documents\SolverStudio_release` or its test processes. Stop only PIDs you started.
* No admin rights; no system-wide installs; never `pip install` the PyPI package "pychrono"; do not build Elmer from
  source (the owner refused). New Python packages only when needed, into the project's .venv (say which).
* The C: SSD is failing (SMART warning): no large scratch files, delete what you no longer need. The PC has 31 GB RAM
  and other heavy jobs run at the same time: check free RAM / commit before a heavy run (PowerShell:
  Get-CimInstance Win32_OperatingSystem) and run at most one heavy solver job at a time yourself.
* After GUI edits: py_compile, import every GUI module, run the GUI smoke tests you touched, and launch the real app
  (`SolverStudio.bat`) and open every changed dialog.
* Finish means finish: do every part you can yourself; report as "not done" only what needs the owner's hands, money
  or a decision. Write the outcome into the plan's Status table (row for your item: date, tests, numbers) and a README
  section.
* Report back: what was built, the benchmark numbers (each solver against the exact / published value), what was
  tried and dropped and why, the limits that remain, and anything the owner must decide.
