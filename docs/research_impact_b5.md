# B5: sources for the impact cross-check with fixtures, loads, contact between parts and erosion (2026-12-14)

Used by `solverstudio/modules/impact/explicit.py`, `crosscheck.py` and `tests/bench_impact_b5.py`.
Read 2026-12-14. Quotes are verbatim; where a page's math was rendered as an image or garbled, that is said.

## 1. Uniaxial strain: the constrained (P-wave) modulus and the wave speed

The bars in L1-L4 and C1 run with rollers on their long faces (no motion normal to them), so every point is in
uniaxial strain and the 1-D wave answer is exact for the 3-D body, with the constrained modulus.

| # | Value | Quote | Source |
|---|---|---|---|
| 1.1 | M = E (1 - nu) / ((1 + nu)(1 - 2 nu)) | "It is defined as the ratio of axial stress to axial strain in a uniaxial strain state." The (E, nu) entry of the page's conversion table: M = E(1 − ν) / [(1 + ν)(1 − 2ν)] (formula read from the table) | Wikipedia, "P-wave modulus", https://en.wikipedia.org/wiki/P-wave_modulus |
| 1.2 | c = sqrt(M / rho) | the page: M = ρ V_P² ("V_P" the P-wave speed) | same page |

For the library's "Rigid-ish steel (elastic)" (E 210 GPa, nu 0.30, rho 7850 kg/m^3): M = 282.69 GPa,
c = 6001 m/s (my arithmetic, printed by the benchmark). Without the rollers c would be sqrt(E/rho) = 5172 m/s: the
time of the first displacement peak (2L/c) tells the two apart by 14 %, so a roller that did not hold would fail L1-L4.

## 2. End load on a bar with a fixed far end (L1-L4) - derived

1-D wave equation, general solution (d'Alembert): "u(x,t)=F(x+ct)+G(x−ct)" - Wikipedia, "D'Alembert's formula",
https://en.wikipedia.org/wiki/D%27Alembert%27s_formula .

Derivation (mine): bar 0 <= x <= L, u(0, t) = 0, end load p(t) per unit area (compression positive) on x = L. The
load sends a wave of particle velocity p/(rho c) into the bar; it reflects at the fixed end unchanged in stress and
at the loaded end it reflects with the opposite sign of velocity (a stress boundary). Summing the reflections, the
end velocity is (1/(rho c)) [p(t) + 2 sum_k>=1 (-1)^k p(t - 2kL/c)], and the end displacement
    u(L, t) = -(1 / (rho c)) [P(t) + 2 sum_k>=1 (-1)^k P(t - 2kL/c)],   P(t) = integral_0^t p(s) ds.
Check: for a step p the end moves at p/(rho c) until t = 2L/c, reaching 2 p L / M = twice the static shortening
pL/M, then returns to 0 at 4L/c (period 4L/c): the classical dynamic factor 2 of a suddenly applied load.
p(t) is the load on the deck's own time curve (`impactstudio.deck._curve_points` - input, not a constant).

## 3. Two equal elastic bars (C1)

| # | Value | Quote | Source |
|---|---|---|---|
| 3.1 | two identical rods, each at v0 towards the other: contact force v0 sqrt(E rho) A for 2L sqrt(rho/E), then each moves back at -v0 | "Both rods are symmetrical about the plane of impact and are initially separated by a distance of 2g." "Furthermore, they both have an initial velocity of v0." "The analytical solution for this problem is well-defined" "The contact force during the impact is given by" f_contact = v0 √(Eρ) A; "The analytical expressions for these times are" t_imp = t0 + g/v0, t_rel = t_imp + 2L√(ρ/E); the contact point's velocity is v0 before t_imp, 0 during contact and −v0 after t_rel (formulas read from the rendered page, Sect. 5.2 "One-dimensional impact benchmark") | Mota, Koliesnikova, Tezaur, Hoy, "Fundamentally New Coupled Approach to Contact Mechanics via the Dirichlet-Neumann Schwarz Alternating Method", arXiv:2311.05643, https://arxiv.org/html/2311.05643 |

C1 is the same problem seen from the frame moving at v0/2 (my transformation): the striker at v0 = 5 m/s hits the
struck bar at rest; in the centre-of-mass frame each bar comes in at 2.5 m/s and leaves at -2.5 m/s, so in the lab
frame the striker ends at rest and the struck bar leaves at v0 with all the momentum m v0. Contact lasts 2L/c with E
replaced by M (rollers, section 1). At mid-contact both bars move at v0/2: kinetic energy (2m)(v0/2)^2/2 = KE0/2, so
the strain energy is KE0/2.

## 4. Contact stiffness of the deck's interface (the check solver's penalty)

| # | Value | Quote | Source |
|---|---|---|---|
| 4.1 | /INTER/TYPE25 main-segment stiffness Km = Stfac B S^2 / V for a segment on a solid; Stfac default 1.0; default Istf: main-side stiffness only | Stfac: "Interface stiffness scale factor." (Default = 1.0); Istf 1000: "Interface stiffness is only based on the main side stiffness."; Comment 2, "when main segment lies on a solid": K_m = Stfac ⋅ B ⋅ S² / V (formula as extracted from the page's math), with "Segment area" (S), "Volume of the solid" (V), "Bulk modulus" (B) | Altair Radioss Reference Guide, /INTER/TYPE25, https://help.altair.com/hwsolvers/rad/topics/solvers/rad/inter_type25_starter_r.htm (OpenRadioss reads the same card; its own manual was not separately checked) |

ImpactStudio's deck writes Stfac 0 (= the default 1.0). The check solver uses k = 1.0 K A^2 / V of the element under
each surface triangle (K the bulk modulus), applied both ways (every surface node against the other bodies'
triangles), capped at 0.2 m / dt^2 for stability. First written with LS-DYNA's SLSFAC 0.1 (not sourced here): that
softer interface held 4 % of the C1 energy at mid-contact (OpenRadioss 2 %), and the check's peak strain energy was
8.5 % below KE0/2 - outside the 5 % band. With Stfac 1.0 it is 3.9 % below (OpenRadioss 5.0 %).

## 5. Erosion: the deck's /FAIL/JOHNSON, as the check solver evaluates it

The failure strain the deck writes is documented in `docs/research_failure_creep_corrosion.md`; the rows used:

- Row 1.30 (Radioss /FAIL/JOHNSON, https://help.altair.com/hwsolvers/rad/topics/solvers/rad/fail_johnson_starter_r.htm):
  "σ* = σm/σVM = −p/σVM"; Ifail_so default 1: "Solid element is deleted, when D = ∑ Δεp/εf ≥ 1 for one integration
  point."; EPSFmin: "Lower plastic strain failure value."; "T* is computed for all material laws".
- Row 1.7 (Ti-6Al-4V, the published set of E3): FAA DOT/FAA/AR-00/25 Table 6,
  https://rosap.ntl.bts.gov/view/dot/93874/dot_93874_DS1.pdf : "Ti-6Al-4V | 862 | 331 | 0.34 | 0.012 | 0.8 | -0.09 |
  0.25 | -0.5 | 0.014 | 3.87"; "σ* is the mean stress normalized by the effective stress"; LLNL UCRL-JC-134118
  Table 1 agrees.

The check solver: eps_f = max([D1 + D2 exp(D3 sigma*)] [1 + D4 ln max(rate / eps0, 1)], EPSF_MIN) with T* = 0, sigma*
from the element's stress after the return map, rate = its plastic strain rate; damage += d eps_p / eps_f; the element
is deleted at damage 1. Constant failure strain: D1 = eps_f, the rest 0 (as the deck).
- T* = 0: the deck writes no heating for these sets (rho cp = 0, T_melt = 0). Checked on OpenRadioss 2026-12-14: E3
  with D5 = 3.87 and with D5 = 0 gave the same deletion strain bracket (0.1293-0.1303 both), so D5 has no effect there.
- ln max(rate/eps0, 1): as tests/bench_jc_failure.py J4 verified on OpenRadioss.
- Exact deletion strains (benchmark): E1 eps_f(1/3) = 0.1 + 0.6 exp(-0.4) = 0.5022, E2 eps_f(1/sqrt 3) = 0.4001
  (test constants, as bench_jc_failure J1/J2); E3 the damage integral along the run's own rate history (as J4).

## 6. Strain measure (found by B5)

The Johnson-Cook strain in OpenRadioss's law 2 and in the exact answers is the logarithmic (true) strain: in E1 the
homogeneous plastic strain at time t is ln(1 + V t / L0) - sigma / E (bench_jc_failure, exact_rate_failure). The
check solver used the corotational small strain U - I (engineering strain): at t = 0.454 ms its plastic strain was
0.451 against ln(1.454) - 0.0035 = 0.371, and it deleted its first E1 element at 0.504 ms against OpenRadioss's
0.656 ms (exact 0.66). It now uses the Hencky strain ln U of F = R U, with nodal forces from P = R tau U^-1 (tau the
stress from the Hencky strain, Kirchhoff); after the change its plastic strain at 0.455 ms is 0.3717 (exact 0.3716).
The change is second order at small strains (the L and C cases and tests/bench_impact.py I1 are unchanged).
