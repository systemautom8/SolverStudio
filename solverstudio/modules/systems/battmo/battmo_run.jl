# SolverStudio battery study: BattMo.jl as the second solver (close-out B7). Run by the program with the Windows
# solver pack's Julia, never by hand during a study:
#     julia --project=<this folder> --startup-file=no battmo_run.jl job.json out.json
#     julia --project=<this folder> --startup-file=no battmo_run.jl --selftest
using SolverStudioBattMo
exit(SolverStudioBattMo.main(ARGS))
