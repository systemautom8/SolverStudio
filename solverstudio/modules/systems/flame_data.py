"""What was measured on flames of the study's four fuels in air (2026-12-25): the words under a result and
tests/bench_combustion_ref.py both read it from here. Until then a flame speed was shown with nothing to judge it by.

FACTS: the equivalence ratios between which a flame travelled at room temperature and 1 atm, and the temperature (K) at
which the mixture catches fire by itself at 1 atm.
  Methane, ethane, propane, and hydrogen's ignition: H. C. Barnett, R. R. Hibbard (editors), Basic Considerations in the
  Combustion of Hydrocarbon Fuels with Air, NACA Report 1300 (1957), Table XXXII, pp. 257-258 (46 to 164, 50 to 272, 51
  to 283 % of the stoichiometric amount; 1170, 882, 940 and 1060 degF; tests with slightly lower temperatures exist).
  https://ntrs.nasa.gov/citations/19930091007
  Hydrogen's limits (4.0 % by volume upward, 74 %): I. L. Drell, F. E. Belles, Survey of Hydrogen Combustion Properties,
  NACA RM E57D24 (1957), pp. 15-16. https://ntrs.nasa.gov/citations/19930089867
Heat and pressure widen the limits: they are not a safety limit.

MEASURED: flame speeds, one tuple each: equivalence ratio, temperature (K) and pressure (atm) of the fresh gas, flame
speed and its standard deviation (m/s), source:
  Z  Y. Zhang, W. Dong, L. A. Vandewalle, R. Xu, G. P. Smith, H. Wang, Foundational Fuel Chemistry Model Version 2
     (FFCM-2), 2023: the evaluated flame speeds of its data base, each the mean of up to 16 published measurements; all
     its flames of these fuels in air. https://web.stanford.edu/group/haiwanglab/FFCM2/ (page "ValidationPages", fls_*)
  L  C. Luo, Z. Yu, Y. Wang, Y. Ai, Experimental Investigation of Lean Methane-Air Laminar Premixed Flames at
     Engine-Relevant Temperatures, ACS Omega 6 (2021) 17977, Table A1: of its 281 flames the one nearest to 300, 400
     ... 800 K at equivalence ratio 0.7, 0.8, 0.9 and 1. https://pmc.ncbi.nlm.nih.gov/articles/PMC8296021/
  K  M. Al-Khafaji, J. Yang, A. S. Tomlin, H. M. Thompson, G. de Boer, K. Liu, M. E. Morsy, Laminar burning velocities
     and Markstein numbers for pure hydrogen and methane/hydrogen/air mixtures at elevated pressures, Fuel 354 (2023)
     129331, Table A4 (0.1 and 0.5 MPa). https://eprints.whiterose.ac.uk/202439/
  N  NACA RM E57D24 (above), equation (1) and figure 8, pp. 10 and 62: the fastest hydrogen flame, 0.09908 T^1.413 cm/s
     from 285 to 705 K at 1 atm; deviation 4 %, the scatter of the four investigations in its figure 7.
"""
import math

FACTS = {
    "CH4": {"name": "methane", "limits": (0.46, 1.64), "ignites": 905},
    "H2": {"name": "hydrogen", "limits": (0.10, 6.8), "ignites": 844},
    "C3H8": {"name": "propane", "limits": (0.51, 2.83), "ignites": 778},
    "C2H6": {"name": "ethane", "limits": (0.50, 2.72), "ignites": 745},
}

MEASURED = {
    "CH4": [
        (0.701, 298, 1, 0.1721, 0.0226, "Z"), (0.999, 298, 1, 0.3675, 0.0225, "Z"),
        (1.302, 298, 1, 0.2514, 0.0226, "Z"), (0.702, 298, 2, 0.1283, 0.02, "Z"), (1.002, 298, 2, 0.2866, 0.02, "Z"),
        (1.303, 298, 2, 0.1854, 0.02, "Z"), (0.699, 298, 5, 0.0606, 0.02, "Z"), (1, 298, 5, 0.1853, 0.02, "Z"),
        (1.3, 298, 5, 0.1083, 0.02, "Z"), (0.8, 298, 10, 0.0791, 0.02, "Z"), (1, 298, 10, 0.1442, 0.02, "Z"),
        (1.3, 298, 10, 0.0776, 0.02, "Z"), (0.998, 298, 20, 0.0919, 0.02, "Z"), (0.697, 299, 1, 0.193, 0.00174, "L"),
        (0.792, 302, 1, 0.261, 0.00668, "L"), (0.898, 303, 1, 0.334, 0.01, "L"), (1, 303, 1, 0.348, 0.0113, "L"),
        (0.695, 403, 1, 0.322, 0.0113, "L"), (0.794, 400, 1, 0.478, 0.0112, "L"), (0.895, 400, 1, 0.552, 0.0153, "L"),
        (1, 396, 1, 0.591, 0.0128, "L"), (0.694, 502, 1, 0.567, 0.0162, "L"), (0.795, 500, 1, 0.717, 0.035, "L"),
        (0.897, 500, 1, 0.838, 0.0284, "L"), (1, 498, 1, 0.867, 0.0204, "L"), (0.695, 599, 1, 0.789, 0.0307, "L"),
        (0.793, 600, 1, 1.05, 0.0371, "L"), (0.897, 597, 1, 1.11, 0.033, "L"), (1, 595, 1, 1.22, 0.0268, "L"),
        (0.704, 701, 1, 1.17, 0.0476, "L"), (0.795, 700, 1, 1.4, 0.0663, "L"), (0.895, 698, 1, 1.56, 0.0519, "L"),
        (1, 695, 1, 1.67, 0.0701, "L"), (0.696, 801, 1, 1.82, 0.0769, "L"), (0.795, 799, 1, 2.06, 0.0721, "L"),
        (0.896, 797, 1, 2.24, 0.0742, "L"), (1, 795, 1, 2.26, 0.0547, "L"),
    ],
    "H2": [
        (1, 298, 1, 2.1117, 0.1099, "Z"), (3, 298, 1, 2.1325, 0.1106, "Z"), (0.5, 303, 0.9869, 0.7, 0.06, "K"),
        (0.8, 303, 0.9869, 1.79, 0.12, "K"), (1, 303, 0.9869, 2.3, 0.12, "K"), (1.5, 303, 0.9869, 2.91, 0.06, "K"),
        (1.7, 303, 0.9869, 2.98, 0.06, "K"), (2, 303, 0.9869, 2.83, 0.07, "K"), (2.5, 303, 0.9869, 2.53, 0.06, "K"),
        (0.5, 360, 0.9869, 0.98, 0.07, "K"), (0.8, 360, 0.9869, 2.27, 0.08, "K"), (1, 360, 0.9869, 2.93, 0.12, "K"),
        (1.5, 360, 0.9869, 3.68, 0.08, "K"), (1.7, 360, 0.9869, 3.83, 0.06, "K"), (2, 360, 0.9869, 3.55, 0.06, "K"),
        (2.5, 360, 0.9869, 3.46, 0.06, "K"), (0.5, 303, 4.9346, 0.24, 0.12, "K"), (0.8, 303, 4.9346, 1.28, 0.15, "K"),
        (1, 303, 4.9346, 1.98, 0.24, "K"), (1.5, 303, 4.9346, 3, 0.36, "K"), (1.7, 303, 4.9346, 3.22, 0.36, "K"),
        (2, 303, 4.9346, 2.56, 0.36, "K"), (2.5, 303, 4.9346, 2, 0.3, "K"), (0.5, 360, 4.9346, 0.48, 0.36, "K"),
        (0.8, 360, 4.9346, 1.62, 0.2, "K"), (1, 360, 4.9346, 2.35, 0.3, "K"), (1.5, 360, 4.9346, 3.35, 0.4, "K"),
        (1.7, 360, 4.9346, 3.55, 0.42, "K"), (2, 360, 4.9346, 3.2, 0.36, "K"), (2.5, 360, 4.9346, 2.75, 0.36, "K"),
        (1.95, 300, 1, 3.134, 0.125, "N"), (1.95, 400, 1, 4.706, 0.188, "N"), (1.95, 500, 1, 6.451, 0.258, "N"),
        (1.95, 600, 1, 8.347, 0.334, "N"), (1.95, 700, 1, 10.378, 0.415, "N"),
    ],
    "C2H6": [
        (0.8, 298, 0.5, 0.3439, 0.0201, "Z"), (1.05, 298, 0.5, 0.4781, 0.02, "Z"), (1.3, 298, 0.5, 0.4398, 0.02, "Z"),
        (0.8, 298, 1, 0.2871, 0.02, "Z"), (1.1, 298, 1, 0.4148, 0.02, "Z"), (1.5, 298, 1, 0.2006, 0.02, "Z"),
        (0.8, 298, 2, 0.2348, 0.0213, "Z"), (1.05, 298, 2, 0.3605, 0.0209, "Z"), (1.4, 298, 2, 0.2315, 0.0213, "Z"),
        (0.9, 300, 3, 0.2739, 0.0423, "Z"), (1.1, 300, 3, 0.3351, 0.0412, "Z"), (1.4, 300, 3, 0.2099, 0.0436, "Z"),
        (0.9, 300, 4, 0.2491, 0.0293, "Z"), (1.1, 300, 4, 0.3159, 0.0287, "Z"), (1.4, 300, 4, 0.1714, 0.0309, "Z"),
        (0.8, 300, 5, 0.1789, 0.02, "Z"), (1, 300, 5, 0.2648, 0.02, "Z"), (1.3, 300, 5, 0.2182, 0.02, "Z"),
        (0.8, 307, 1, 0.3151, 0.0315, "Z"), (1, 307, 1, 0.4127, 0.0413, "Z"), (1.2, 307, 1, 0.4184, 0.0418, "Z"),
        (0.81, 325, 5, 0.2119, 0.0212, "Z"), (1.06, 325, 5, 0.3541, 0.0354, "Z"), (0.84, 333, 1, 0.4268, 0.0427, "Z"),
        (1.25, 333, 1, 0.5569, 0.0557, "Z"), (0.8, 343, 1, 0.395, 0.0395, "Z"), (1.1, 343, 1, 0.528, 0.0528, "Z"),
        (1.3, 343, 1, 0.395, 0.0395, "Z"), (0.7, 363, 1, 0.3444, 0.0344, "Z"), (1.13, 363, 1, 0.6866, 0.0687, "Z"),
        (1.36, 363, 1, 0.5214, 0.0521, "Z"), (0.7, 393, 1, 0.3861, 0.0386, "Z"), (1.01, 393, 1, 0.7063, 0.0706, "Z"),
        (1.25, 393, 1, 0.7226, 0.0723, "Z"), (0.7, 423, 1, 0.4576, 0.0458, "Z"), (1.01, 423, 1, 0.8029, 0.0803, "Z"),
        (1.25, 423, 1, 0.7988, 0.0799, "Z"),
    ],
    "C3H8": [
        (0.8, 298, 0.5, 0.3476, 0.0376, "Z"), (1.1, 298, 0.5, 0.486, 0.0368, "Z"),
        (1.3, 298, 0.5, 0.4236, 0.0372, "Z"), (0.8, 298, 1, 0.2935, 0.021, "Z"), (1.1, 298, 1, 0.4164, 0.0209, "Z"),
        (1.3, 298, 1, 0.3328, 0.021, "Z"), (0.8, 298, 2, 0.2321, 0.02, "Z"), (1.1, 298, 2, 0.3416, 0.02, "Z"),
        (1.3, 298, 2, 0.2584, 0.02, "Z"), (0.8, 298, 3, 0.2101, 0.02, "Z"), (1.1, 298, 3, 0.3069, 0.02, "Z"),
        (1.3, 298, 3, 0.2317, 0.02, "Z"), (0.8, 298, 4, 0.1944, 0.024, "Z"), (1.1, 298, 4, 0.2967, 0.0233, "Z"),
        (1.3, 298, 4, 0.2233, 0.0238, "Z"), (0.8, 300, 5, 0.1633, 0.02, "Z"), (1.1, 300, 5, 0.2557, 0.02, "Z"),
        (1.3, 300, 5, 0.2051, 0.02, "Z"), (0.8, 343, 1, 0.388, 0.0388, "Z"), (1.1, 343, 1, 0.508, 0.0508, "Z"),
        (1.3, 343, 1, 0.36, 0.036, "Z"),
    ],
}


def nearest(fuel, phi, T0, P):
    """The measurement most like these values, or None if none is alike: equivalence ratio within 0.15, temperature
    within 12 %, pressure within a factor of 1.6. A flame speed can still change by half over such a step, so whoever
    shows it must show the measurement's own values with it."""
    def far(m):
        d = (abs(m[0] - phi) / 0.15, abs(math.log(m[1] / T0)) / math.log(1.12), abs(math.log(m[2] / P)) / math.log(1.6))
        return max(d), sum(d)
    best = min(MEASURED[fuel], key=far)
    return best if far(best)[0] <= 1.0 else None
