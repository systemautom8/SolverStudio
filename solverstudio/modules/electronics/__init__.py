"""Electronic thermals (close-out item C8): printed circuit boards with a layer stack, components as heat sources
(optionally the two-resistor compact model), heat sinks with fins, thermal interface material, cooling by natural or
forced convection and radiation (published correlations), or by the air itself solved as a conjugate flow.

closed.py  - closed forms: layer stack -> orthotropic conductivity, vias, fins, spreading resistance, correlations
grid.py    - the rectilinear hexahedral grid every solver uses (all parts are boxes, so the grid fits them exactly)
model.py   - the study's values -> boxes, conductivities, heat sources, cooled faces and the compact-model network
solve.py   - the driver: the outer loop over the temperature-dependent film coefficients and the junction network
back_*.py  - one linear solve (several load cases) on scikit-fem, CalculiX or Elmer, each in its own process
cht.py     - the conjugate option: the air solved by OpenFOAM (chtMultiRegionSimpleFoam) and Elmer
domain.py  - the study type for the parametric workspace (solvers, outputs, verdict)
"""
