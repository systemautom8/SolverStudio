# Granular (DEM): where the particle presets come from

Read 2026-12-25. Presets: `solverstudio/modules/dem/model.py`, `MATERIALS`; the one-line notes in the window: `ABOUT`.
Until 2026-12-25 the presets had no source, and friction was about twice (glass, plastic) to three times (steel) the
measured value.

## Friction and restitution between two particles

| Preset | Restitution | Friction | Measured on | Source |
|---|---|---|---|---|
| Glass beads | 0.97 | 0.18 | used ("spent") glass beads 2.97 mm: 0.972 +/- 0.015 and 0.177 +/- 0.020 | [1] |
| | | | clean soda-lime glass 3.18 mm: 0.97 and 0.092 +/- 0.006; fresh glass 2.97 mm: 0.922 and 0.048 | [1] |
| | | | glass balls 2 mm: friction 0.12 +/- 0.02 | [2] |
| | | | glass beads 3.15 mm: friction 0.27, 7 mm: 0.18 | [3] |
| Steel shot | 0.95 | 0.10 | stainless steel balls 5 mm: 0.95 +/- 0.03 and 0.099 +/- 0.008; chrome steel 3.18 mm: 1.00 and 0.12 | [1] |
| | | | chrome steel balls 2 mm: friction 0.09 +/- 0.02 | [2] |
| Dry sand | 0.75 | 0.5 (not measured) | quartz sand 1.2 to 2.4 mm: friction 0.19 +/- 0.04 | [2] |
| | | | sand, glass and steel grains on granite: restitution 0.75 to 0.95 (read in the abstract only) | [4] |
| Plastic pellets (PP) | 0.87 | 0.19 | polypropylene balls 4 mm: 0.87 +/- 0.06 and 0.19 +/- 0.01 | [1] |
| Wheat / grain | 0.5 | 0.47 | friction of wheat on wheat 0.47 and 0.53, on steel 0.25 to 0.55, on galvanised sheet 0.10 to 0.44 | [5], table 1 |
| | | | single wheat grains on a metal plate: 0.6 at 1 m/s and dry, 0.3 to 0.5 at 4.5 m/s or moist | [6], sections 5.2, 5.3 |

**Glass:** the beads of a real plant are used ones, so the preset takes the used beads. New, clean beads slide more
easily.

**Sand:** the friction between two sand grains is 0.19, but a preset of 0.19 would describe smooth balls. Rough shape
adds resistance: two quartz sands of the same mineral reach a stress ratio of 1.25 (rounded grains, roundness 0.73)
and 1.40 (angular grains, 0.49) in the same triaxial test [7]. This study has neither the shape nor rolling
resistance, so 0.5 stands in for a part of it. It is a model value, not a measured one, and the window says so.

**Walls:** a preset gives the walls the particles' own values. Measured on plates [1]: glass on aluminium 0.83 and
0.125 (new), 0.80 and 0.141 (used); chrome steel on polished steel 0.84 and 0.11; acrylic on glass 0.83 and 0.12.

## What is missing without rolling resistance: heaps are too flat

* Glass beads of 1 mm poured through a slot onto a floor between two glass plates (box 126 x 18 mm): the real heap
  stands at 25.2 +/- 0.8 degrees (six trials). The same experiment simulated with friction 0.16 gives 17.3 degrees
  without rolling resistance (fig. 7, first mark; the drawing's points were read, the mark at 0.09 then gives 25.26,
  the text says 25.3), 25.3 degrees with a rolling resistance of 0.09 [10].
* 40,000 equal spheres without rolling resistance poured between two plates, friction 0.5: 24.8 degrees in a gap of 8
  diameters, 22.7 in one of 18 (Hertz contact; 26.9 and 23.9 with linear springs), fig. 6; in the gap of 8: 18 degrees
  with friction 0.1, 22.5 with 0.3, 25 with 0.5, fig. 10 [11]. More friction therefore replaces only a part of the
  missing resistance.
* Wheat: published angles are 16 degrees when piled and 23.8 to 38.1 degrees when emptied [5], table 1.

## Density, Young's modulus, Poisson's ratio

| Preset | Density (kg/m3) | Source |
|---|---|---|
| Glass beads | 2500 | 2500 [1]; 2500 to 2560 [8], table S1 |
| Steel shot | 7800 | 7790 stainless, 7830 chrome steel [1] |
| Dry sand | 2650 | quartz [9] |
| Plastic pellets (PP) | 947 | [1] |
| Wheat / grain | 1300 | 1290 to 1430 [5], table 1 |

The modulus has no effect on a run while the contact stiffness limit (50 MPa when a study is new) is lower. For
comparison: glass 58 +/- 7, chrome steel 173 +/- 11, quartz sand 52 +/- 12 GPa from the contact of two grains [2];
wheat 0.01 to 2.8 GPa with Poisson's ratio 0.16 to 0.42 [5]. No source was opened for the modulus of polypropylene
(1.5 GPa).

## Sources

1. Cornell University, grain flow research, "Fall 1999 Impact Parameter Chart",
   <https://grainflowresearch.mae.cornell.edu/impact/data/Impact%20Results.html> (two equal balls: "Binary"; ball on a
   plate: "Flat Plate").
2. C. S. Sandeep, K. Senetakis, "Effect of Young's Modulus and Surface Roughness on the Inter-Particle Friction of
   Granular Materials", Materials 11 (2018) 217, table 1 (ten tests per material, 1 to 5 N),
   <https://doi.org/10.3390/ma11020217>
3. T. Pongo, V. Stiga, J. Torok, S. Levay, B. Szabo, R. Stannarius, R. C. Hidalgo, T. Borzsonyi, New Journal of
   Physics 23 (2021) 023001, <https://doi.org/10.1088/1367-2630/abddf5>
4. C. S. Sandeep, K. Senetakis, D. Cheung, C. E. Choi, Y. Wang, M. R. Coop, C. W. W. Ng, "Experimental study on the
   coefficient of restitution of grain against block interfaces for natural and engineered materials", Canadian
   Geotechnical Journal 58 (2021) 35-48, <https://doi.org/10.1139/cgj-2018-0712> (abstract)
5. J. M. Boac, M. E. Casada, R. G. Maghirang, J. P. Harner, "Material and interaction properties of selected grains
   and oilseeds for modeling discrete particles", Transactions of the ASABE 53 (2010) 1201-1216,
   <https://www.ars.usda.gov/ARSUserFiles/30200525/432%20Material%20Interaction%20Properties.pdf>
6. J. Marcinkiewicz, G. W. Slaski, M. Spadlo, "Effect of Moisture Content and Normal Impact Velocity on the
   Coefficient of Restitution of 'Memory' Wheat Grains", Applied Sciences 15 (2025) 6055,
   <https://doi.org/10.3390/app15116055>
7. A. Sharma, A. R. Leib-Day, M. M. Thakur, D. Penumadu, "Effect of Particle Morphology on Stiffness, Strength and
   Volumetric Behavior of Rounded and Angular Natural Sand", Materials 14 (2021) 3023,
   <https://doi.org/10.3390/ma14113023>
8. R. S. Sharma, A. Leonelli, K. Zhao, E. Meiburg, A. Sauret, "Gravity-driven flux of particles through apertures"
   (2025), <https://arxiv.org/abs/2509.14415>
9. M. Banks, N. T. Bridges, M. Benzit, "Measurements of the coefficient of restitution of quartz sand on basalt",
   Lunar and Planetary Science XXXVI (2005) 2116, <https://ntrs.nasa.gov/citations/20050166958>
10. C. Sunday, N. Murdoch, S. Tardivel, S. R. Schwartz, P. Michel, "Validating N-body code Chrono for granular DEM
    simulations in reduced-gravity environments", Monthly Notices of the Royal Astronomical Society (2020), section 5,
    table 2, fig. 7, <https://arxiv.org/abs/2009.10448>
11. H. Maleki, F. Ebrahimi, E. Nedaaee Oskoee, "The angle of repose of spherical grains in granular Hele-Shaw cells: a
    molecular dynamics study" (2007), figs. 6 and 10, <https://arxiv.org/abs/0711.2732>

Not opened: MatWeb and the sand friction paper in Friction 7 (2019) - their pages refuse automated reading.
