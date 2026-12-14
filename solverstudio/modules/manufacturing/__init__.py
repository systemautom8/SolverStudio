"""Manufacturing simulation (close-out item C5): casting, welding, additive manufacturing, sheet forming springback.

process.py is the study-level module (settings, checks, the job handed to the solvers, outputs); exact.py holds the
closed-form answers the benchmarks compare with; heat_skfem.py / heat_fenicsx.py are the two independent transient
heat solvers (enthalpy method for melting and solidification, interface heat transfer coefficient, moving heat source,
element activation); mech_*.py the thermo-elastic-plastic stage.
"""
