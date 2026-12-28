# How SolverStudio is tested

Every test is one line in the list `CASES` of `tests/run_all.py`: a small program that solves something with a known
answer, or opens the program's window and uses it. A test passes only if it ends without an error and prints no
`FAIL`.

## What runs where

| Where | What | When |
|---|---|---|
| **GitHub's machines** | the short tests: every test recorded at 5 minutes or less, except the few those machines cannot judge | at every push to `main`, at every pull request, and when you start it |
| **GitHub's machines, long tests** | every longer or never timed test, and every test file that is not in `tests/run_all.py` yet: one machine for each, 5 1/2 hours at most | when a pull request gets the label `long tests` |
| **The project's own PC** | the long tests, those that need WSL or a graphics card, those that judge speed, and new ones without a recorded time | overnight, by `tests/night.py` |
| **Any PC** | whatever you name | when you start it |

The split is the file `tests/ci/short_tests.json`. It has three lists: `run` (on GitHub), `skip` (short, but not for
GitHub, each with its reason) and `home` (long, or not timed yet). See it with

    python tests/ci/split.py --show

No test can be forgotten: the run on GitHub starts with a check that fails if a test is on none of the lists.

## Starting the tests

**On GitHub:** they start by themselves. To start them by hand, open the repository's **Actions** page, choose **Short
tests** on the left, then **Run workflow**. A newer push stops the older run of the same branch. A commit message that
contains `[skip ci]` starts none.

**On a PC** with the program's Python environment:

    python tests/run_all.py                    everything (days)
    python tests/run_all.py melting fatigue    the tests with one of these words in their name
    python tests/bench_corrosion.py            one test

**The long tests on GitHub:** give the pull request the label `long tests`. For another run take the label off and put it
on again. They use the parts that the short tests have stored, so the short tests must have run first on the same pull
request. Which tests these are, and which few must stay on the PC and why:

    python tests/ci/long.py --show

## Reading the result on GitHub

Open the run and look at its **Summary**. It shows one table, the worst first:

| Verdict | Meaning |
|---|---|
| **FAILED** | The test ran and found something wrong, or ran into its time limit. The first line that says so is in the table. |
| **DID NOT RUN** | It was planned, but there is no result: the machine could not be set up, the job ended too early, or the test said by itself that something it needs is missing. This counts as a failure of the run - never as a pass. |
| **SKIPPED** | It was not planned here; the reason is in the table. The project's own PC runs it. |
| **PASSED** | It ran to its end with every check inside its limits. A remark says what could not be checked here, for example a second solver that needs WSL. |

The run is green only if every planned test has passed. At the bottom of the page, under **Artifacts**, `job-01`,
`job-02` and so on hold the whole output of every test (`logs`) and what a failed test had drawn (`pictures`). They
stay for 14 days.

If a test failed: read its log, then run it on a PC (`python tests/<name>.py`). If it passes there, the difference is
one of those in the next section. To run only the failed jobs again, use **Re-run jobs** at the top right.

## What is different on GitHub's machines

They have 4 processor cores and 16 GB of memory, no graphics card and nothing of this project. Each run puts these
parts together:

* **The program:** the code of the commit that is tested.
* **Python, its packages, SU2, OpenCourant, Elmer and DualSPHysics:** taken from the published release that
  `tests/ci/prepare.py` names, so the tests use what users get. A package that `requirements.txt` has gained or
  changed since then is installed on top.
* **The Windows solver pack** (CalculiX, FEniCSx, OpenFOAM, Geant4, ...): built there from its public sources, exactly
  as `packaging/pack_lock_win64.txt` lists them. This also proves that the pack can be built on a clean PC.
* **OpenGL:** a software version (Mesa), because the program's windows need OpenGL and there is no graphics card. To be
  quick enough, it draws each pixel once instead of 8 times: edges look a little rougher in its pictures.
* **LLVM:** GitHub's own. Mitsuba needs it for coloured and polarised light when there is no NVIDIA card. The release
  does not contain it.

These parts are kept in GitHub's cache. They are made again when the files they come from change, or when no run has
used them for 7 days. Such a run takes longer, by an estimated hour.

A shared virtual machine cannot judge speed. Tests that ask "does the window answer within a second?" are therefore on
the list `skip`. No time limit was changed for GitHub.

It costs nothing: GitHub's standard machines and 10 GB of cache are free for public repositories.

## When something changes

**A new or renamed test.** Add it to `CASES` in `tests/run_all.py` and run it once with `run_all.py`, so that its time
is recorded. Then, on the same PC:

    python tests/ci/split.py --write

and commit `tests/ci/short_tests.json` with it. If the test is short, the command asks you to read it for three
things: a limit on speed, a program or card that GitHub's machines do not have, and files that another test must make
first. The rules for these are at the top of `tests/ci/split.py`.

**The solver pack.** After a change of its packages in `solverstudio/core/packbuild.py`, build a pack, run the tests
with it, then write the list again from that pack:

    python packaging/build_windows_pack.py <pack folder> --write-lock packaging/pack_lock_win64.txt

**A new release.** Put its tag and the SHA-256 of `SolverStudio-AllInOne.zip` at the top of `tests/ci/prepare.py`.
Until then the tests go on with the older one.

**Sharing the tests out better.** The first runs share them out by the times of the project's own PC. The artifact
`summary` of a finished run holds the times measured on GitHub: `python tests/ci/split.py --write --runner-times
runner_times.json` uses those instead.

**The scripts in `tests/ci`.** `python tests/ci/check_ci.py` checks them, the workflow file and the pack builder's
options in a few seconds, without a solver or a download.
