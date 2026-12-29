# Topology optimization of CAD parts (research, source-checked)

Compiled 2026-12-25 for plan item F2 (docs/PLAN_2026-12-24.md): the density method on a real part, its
filters, optimizers and limits, the way back from a density field to a closed body, and benchmarks with printed
numbers.

**Rules used in this file** (same as docs/research_closeout_structural.md)
- Every number, formula and claim was read from the source URL given next to it, opened on 2026-12-24 or 2026-12-25.
  PDFs were read with pdftotext; formulas and tables that lose their symbols in the text were read on the rendered page
  and are marked "(rendered page)".
- Text in "double quotes" is quoted as the source writes it, with its own typography.
- Values I computed myself are marked **(my calc)** and the formula is shown. Conclusions I drew myself are marked
  "(my reasoning)".
- Anything that could not be confirmed from an opened source is marked **NOT CONFIRMED**. Sources that could not be read
  are listed in Appendix A.
- Only public pages and free documents were used. None of the program's solver programs was started; the small
  calculations of my own (NumPy, SciPy, scikit-fem, pyamg, pyvista, gmsh's geometry kernel) are listed in Appendix B.
- Symbols: ρ density of the design variable, ρ̃ filtered, ρ̄ physical (projected) density, f volume fraction, c = Fᵀu
  compliance (twice the strain energy; smaller is stiffer), p penalty exponent, h element size.

**Short answer** (details in section 10)
1. Optimize in an own Python loop on a **grid of cubes** inside the CAD part: SIMP, density filter, tanh projection, one
   density per cube, optimality criteria for "stiffest part with this mass", MMA for everything else. Tetrahedra of the
   part work, too (sections 6.1 to 6.3), but need about 8.5 times as many elements and 11 times as many unknowns for the
   same smallest wall, and no printed 3-D value tests them. They are used for the proof of the finished body.
2. The second, independent optimizer is already installed: Elmer's `TopoOpt` module works on any mesh, and its own test
   reproduces the 88-line paper to all printed digits (section 8.2). PyTopo3D (MIT, cubes) is a possible third.
3. Two optimizers never agree on the shape, only on the compliance. So VERIFIED is given to the mass, stiffness and
   stress of the finished closed body, solved again by at least two solvers, never to "this is the optimum". How far the
   part is from the best possible one is shown as a computed bound (section 1.8).
4. The stress of the density field is never shown as a result.
5. The formulas were tried in small own calculations before they were recommended: the printed values of the 88-line
   paper, of top3d, of the reference designs and of the exact truss come out again (sections 9.1 to 9.5, Appendix B).

---

## 1. The method and its formulas

### 1.1 The problem and the material law

**Sources**
- "88-line paper": Andreassen, Clausen, Schevenels, Lazarov, Sigmund 2011, accepted manuscript with the compliance
  values: https://lirias.kuleuven.be/retrieve/225946 ; the version without them and the code:
  https://www.topopt.mek.dtu.dk/-/media/subsites/topopt/apps/dokumenter-og-filer-til-apps/topopt88.pdf
- "99-line paper": Sigmund 2001:
  https://www.topopt.mek.dtu.dk/-/media/subsites/topopt/apps/dokumenter-og-filer-til-apps/matlab-1-.pdf

**Definition** (88-line paper)
- Find the densities 0 ≤ x_e ≤ 1 that minimize c = Σ E_e u_eᵀ k0 u_e with K u = F and V(x)/V0 = f.
- Modified SIMP: E_e = Emin + x_eᵖ (E0 − Emin), with E0 = 1, Emin = 1e-9, ν = 0.3 and p = 3 in all its examples.
- Sensitivities: ∂c/∂x_e = −p x_e^(p−1) (E0 − Emin) u_eᵀ k0 u_e (5) and ∂V/∂x_e = 1 (6). On unequal elements the
  second one is the element volume v_e (my reasoning; Elmer's module does it this way, section 8.2).
- The penalty is not arbitrary: SIMP is "physically permissible as long as simple conditions on the power are satisfied
  (e.g. p ≥ 3 for Poisson's ratio equal to 1/3)" (99-line paper).
- Without a restriction the problem has no solution: it is "ill-posed in general, i.e. it does not have minimizers in
  the continuous setting", and naive attempts "often yield checkerboard patterns" (Papadopoulos,
  https://arxiv.org/pdf/2211.04249 ). The restriction used here is the filter.

### 1.2 Filters

**Formulas**
- Weights: H_ei = max(0, rmin − Δ(e,i)) with Δ = distance between element centres (88-line paper (8)).
- Sensitivity filter (88-line paper (7)): ∂c/∂x_e is replaced by Σ_i H_ei x_i ∂c/∂x_i / (max(γ, x_e) Σ_i H_ei),
  γ = 1e-3. It is a heuristic: the filtered value is no longer the derivative of the shown compliance.
- Density filter (9): x̃_e = Σ_i H_ei x_i / Σ_i H_ei, with the chain rule for the derivatives (10). The paper's warning
  goes into the window: "One should therefore always present the filtered density field x̃e rather than the original
  density field xe as the solution to the optimization problem (Sigmund, 2007)."
- **On unequal tetrahedra the weights carry the element volume**: P_ek = w_ek v_k / Σ_j w_ej v_j (PolyStress (26),
  https://par.nsf.gov/servlets/purl/10308918 , rendered page). This is the discrete form of the convolution
  ρ̃(x) = ∫ w(x − y) ρ(y) dy, whose normalization "ensures that the filter preserves as the total volume" [sic]
  (Lazarov, Wang, Sigmund 2016, https://backend.orbit.dtu.dk/ws/files/140201797/main.pdf ).
- PDE filter (88-line paper (15)-(19)): −r² ∇²ρ̃ + ρ̃ = ρ with ∂ρ̃/∂n = 0 and r = rmin/(2√3). It is volume preserving.
  The classical filter's cost and memory grow with rmin² in 2-D and rmin³ in 3-D, the PDE filter's do not.
  - With linear elements the PDE filter needs r ≥ h/√6, that is rmin ≥ √2 h, or the filtered density can leave 0...1
    (my calc in 1-D: the off-diagonal term −r²/h + h/6 must not be positive).
- **Trap on CAD parts (my reasoning):** a plain search by distance also reaches across a narrow slot and couples two
  walls that do not touch; so does a plain convolution on cubes. Elmer's module looks for neighbours only through
  connected elements (read in its source, section 8.2); the PDE filter works inside the material by nature. Own code
  must do one of the two where a slot is narrower than the radius.
- What the filter is for: with it "the checkerboards disappear and the actual computed topology does not change when one
  refines the mesh"; "convergence of discretized solutions only holds when the filter is fixed" (Bourdin 2001,
  https://ms.mcmaster.ca/~bourdinb/downloads/Bourdin-2001a.pdf ). So the radius is a length in mm chosen by the user,
  never a number of elements.

### 1.3 Projection and a real minimum size

**Formulas**
- Plain filter results are grey. The projection used today (Ferrari, Sigmund 2020,
  https://arxiv.org/pdf/2005.05436 ; also Dunning, https://arxiv.org/pdf/2404.14111 (3)):
  ρ̄ = [tanh(βη) + tanh(β(ρ̃ − η))] / [tanh(βη) + tanh(β(1 − η))].
  Ferrari and Sigmund choose η by Newton steps so that the volume does not change (their "ft = 3").
- Grey measure: M_nd = 100 · 4 Σ ρ̄(1 − ρ̄)/m in % (same paper).
- One projection alone gives no minimum size: Guest's Heaviside step "does not prevent the occurrence of very small
  holes", and "the Heaviside projection cannot be directly applied with the PDE filter" (88-line paper).
- The robust formulation does: optimize with an eroded, an intermediate and a dilated field (three thresholds η). For
  minimum compliance the eroded one is always the worst and the dilated one the heaviest, so min c(eroded) with
  V(dilated) ≤ V* needs **one state solve per step**, is "self penalizing" and gives a "clearly defined minimum length
  scale on both the solid and the void regions" for the intermediate field (Lazarov, Wang, Sigmund 2016, section 7.1).
  The mass wish belongs to the intermediate field, so V* of the dilated one is rescaled every few steps (my reasoning).
  - With thresholds 0.75 / 0.50 / 0.25 the filter radius is twice the smallest solid radius and twice the smallest hole
    radius (Fernández et al., https://arxiv.org/pdf/2003.00263 , section 2.5; radius of the smallest disc or sphere that
    fits). So the filter radius equals the smallest wall thickness b that is wanted (my calc: b = 2 r_min,solid =
    r_fil).
  - Printed size of the effect, L-bracket at 50 % volume, R_f = 5.6 L/200: compliance dilated 134.636, intermediate
    151.00, eroded 182.81 with 1.79 / 1.11 / 1.84 % grey (Lazarov et al.).

### 1.4 Optimality criteria (OC)

- Update (88-line paper (3)-(4)): x_new = x_e B_e^η with B_e = (−∂c/∂x_e)/(λ ∂V/∂x_e), damping η = 1/2, move limit
  m = 0.2, limits 0 and 1. The multiplier λ is found by bisection between 0 and 1e9 until
  (l2 − l1)/(l1 + l2) ≤ 1e-3.
- Limits of the method: OC is "only good for a single constraint and it is based on a heuristic fixed point type
  updating scheme" (99-line paper); MMA is named "to enable the solution of problems with more than one constraint"
  (88-line paper).
- With a steep projection the update overshoots: PyTopo3D damps η to min(0.5, 1.5/β) and lowers the design when a rise
  of β would break the volume limit
  (https://github.com/jihoonkim888/PyTopo3D/blob/main/docs/verification/output-quality.md ).
- The bisection rule alone moves the answer: with another one the published 30 x 10 x 2 cantilever changes from
  964.087836 to 972.960024, +0.92 %, and 12 % of the cells differ by more than 0.05 (PyTopo3D's record of the original
  code in GNU Octave, https://github.com/jihoonkim888/PyTopo3D/blob/main/docs/verification/top3d.md ). This fixes the
  tightest limit that makes sense between two OC programs (section 10.2).

### 1.5 The method of moving asymptotes (MMA)

**Sources**
- Duysinx, Bruyneel, Fleury 2009, lecture notes, equations (77)-(82) (rendered page 31):
  https://orbi.uliege.be/bitstream/2268/25613/1/Duysinx_DCAMM09.pdf
- `mmapy`, the Python port of Svanberg's own code, `mmasub`:
  https://raw.githubusercontent.com/arjendeetman/GCMMA-MMA-Python/master/src/mmapy/mma.py
- NLopt manual, "MMA (Method of Moving Asymptotes) and CCSA": https://nlopt.readthedocs.io/en/latest/NLopt_Algorithms/

**Formulas** (iteration k, variable i, function j)
- Convex separable model: g̃_j(x) = r_j + Σ_i p_ij/(U_i − x_i) + Σ_i q_ij/(x_i − L_i) with
  p_ij = (U_i − x_i)² max(0, ∂g_j/∂x_i) and q_ij = (x_i − L_i)² max(0, −∂g_j/∂x_i); r_j makes it exact at the present
  point.
- Asymptotes: for k = 1, 2: L = x − s0 (x̄ − x̲), U = x + s0 (x̄ − x̲), "with s0 = 0.5 is suggested by Svanberg". After
  that L = x − s (x_old − L_old), U = x + s (U_old − x_old) with s = 1.2 when the last two changes of a variable have
  the same sign and s = 0.7 when they alternate. "When the problem is difficult, for instance when a p-norm of the local
  stress constraints is considered", the notes recommend s = 1.05 and 0.65.
- Defaults read in `mmapy`: asyinit 0.5, asyincr 1.2, asydecr 0.7, albefa 0.1, raa0 1e-5, move 0.5; asymptotes kept
  between 0.01 and 10 times the range; bounds α = max(x̲, L + 0.1 (x − L), x − move (x̄ − x̲)), β likewise;
  regularization 0.001 (p + q) + raa0/(x̄ − x̲).
- **Trap:** a fixed raa0 fails on fine meshes, because the derivative of one element falls with the number of elements.
  With raa0 = 1e-5 neither of TOF3D's two force inverters formed a mechanism on 33.5 million elements; with raa0 divided
  by the ratio of the element volumes, 151.7, both did (https://arxiv.org/pdf/2611.12027 ). Scale the derivatives to a
  size that does not depend on the mesh (my reasoning).
- With one limit only, the step needs no inner solver (my calc): x_i(λ) = (L_i √a_i + U_i √b_i)/(√a_i + √b_i), cut to
  [α_i, β_i], with a_i = p_i0 + λ p_i1 and b_i = q_i0 + λ q_i1; the multiplier λ ≥ 0 follows by bisection from g̃_1 = 0.
- Problem form there: minimize f0 + a0 z + Σ(c_i y_i + ½ d_i y_i²) subject to f_i − a_i z − y_i ≤ 0. The y_i keep the
  step solvable while a constraint is still violated.

**Which implementation**

| Name | Licence | Read 2026-12-25 |
|---|---|---|
| `mmapy` 0.3.1 | GPL-3.0-or-later | pure Python, last commit 2025-09-13; derived from Svanberg's MATLAB files |
| Svanberg's own files, http://www.smoptit.se/ | "freely available under the GNU General Public License ( GPLv3 )" | MATLAB |
| `nlopt` 2.11.0 (already in requirements.txt) | MIT parts and, by default, LGPL-2.1+ ("luksan"): https://raw.githubusercontent.com/stevengj/nlopt/HEAD/COPYING | "completely independent of Svanberg's, whose code we have not examined" |
| `pyMMAopt` | LICENSE file is GPL-2.0 text, PyPI says MIT | do not use: contradictory, last commit 2023-04 |

- All three usable ones fit a GPL-3.0 program. NLopt's version is globally convergent, but its manual warns that this
  "does not mean that this algorithm converges to the global optimum".
- NLopt calls the user's function itself and has no hook between steps, so a rule that changes the problem at every step
  (the stress scaling in section 2, continuation in β) means a restart that forgets the asymptotes (my reasoning).
  For those the program needs its own step: `mmapy`, or own code from the formulas above.
- **Tried on the beam of section 9.1 (my calc):** an own MMA step from the formulas above (one constraint, its
  multiplier by bisection) ends at 233.49 after 60 steps, OC at 233.71 after 144; both stop at max |Δx| ≤ 0.01.

### 1.6 SiMPL: fewer solves for the plain task

**Source:** Kim, Lazarov, Surowiec, Keith 2025, https://arxiv.org/pdf/2411.19421 (formulas read on the rendered pages 6
to 8); the authors' code is example 37 of MFEM.

- The density is ρ = σ(ψ) = 1/(1 + e^(−ψ)), so it stays between 0 and 1 by itself. Update (16): ψ_new = ψ − α (g + μ)
  with g = derivative of c **divided by the element volume** and μ ≥ 0 from the volume limit (one scalar root).
- Step length (19), (20): α = √(α_GBB α_old), α_GBB = (Δψ·Δρ)/|Δg·Δρ| with volume-weighted products, first α = 1/max|g|.
  Halve α until c_new ≤ c + 1e-4 g·(ρ_new − ρ) (18a). So c never rises, and "Under relatively mild assumptions" this
  leads to a stationary point.
- Printed comparison, one MBB beam on 768 x 256 squares (Table 1): SiMPL-A 50 iterations with 56 solves, final
  compliance 1.2078e-3; SiMPL-B 46 with 58, 1.2079e-3; OC 1.2234e-3 and MMA 1.2129e-3 after 300 iterations each, both
  still short of the same stationarity.
- Limit: one volume limit, no stress limit. For the plain task it could save most of the solves.
- **A lesson for tetrahedra from the same paper:** iteration counts grow with the mesh for "any other algorithm
  implemented without the correct derivative-to-gradient transformation". Elements of different size need their
  derivatives divided by the element volume, or an optimizer sees large elements as important ones. OC does this through
  ∂V/∂x_e = v_e; for MMA it has to be done by scaling the variables (my reasoning).
- **Tried on the beam of section 9.1 (my calc):** 233.62 after 110 steps with 130 solves (237.1 after 25 steps, 234.8
  after 50). On so small a mesh that saves nothing against MMA (60 solves) and little against OC (144). The printed
  advantage belongs to a fine mesh; it must be measured in 3-D before SiMPL replaces anything.

### 1.7 Several load cases

- The 88-line paper's extension: one displacement field per load case, the objective is the sum of the compliances. All
  load cases share one factorization, so with a direct solver a further load case is cheap (my reasoning).
- Why it matters: "Designs optimized for only one loading condition often perform poorly under other scenarios, and a
  worst-case formulation may result in invalid solutions that completely ignore other loading conditions" (STORX,
  https://arxiv.org/pdf/2606.17291 , section 7.1).
- A weighted sum hides the worst case: "at the optimal solution, the compliance can still be very high for some probable
  load scenarios even if the mean compliance is minimized" (Tarek, Ray, https://arxiv.org/pdf/2103.04594 ). The window
  shows the compliance of every load case, not only the sum.
- Weights: the sum is dominated by the case with the largest forces, because c grows with F² (my reasoning). Default:
  each case divided by its compliance in the full design space, so every case starts with the same say.

### 1.8 A bound: how good is this part?

With p = 1 the problem is the variable-thickness sheet: "the variable thickness sheet problem is indeed a convex problem
and hence convergence to global optima can in this case be guaranteed" (Sigmund, Aage, Andreassen 2016,
https://backend.orbit.dtu.dk/ws/files/140300672/Michell_plain.pdf ). That gives every run a number to compare with.

- Derivation **(my calc)**. Take any displacement field v that respects the supports. For any design with densities
  0...1 and volume ≤ V*, minimum potential energy gives c ≥ (Fᵀv)² / (vᵀ K v). Because ρᵖ ≤ ρ, vᵀ K v ≤ Emin Σ w_e + (E0
  − Emin) S, where w_e is the energy of element e for modulus 1 and S is the largest value Σ ρ_e w_e can take. S is
  found by sorting: kept pads first, then the elements with the highest w_e per volume until V* is used up.
- So **c_bound = (Fᵀv)² / (Emin Σ w_e + (E0 − Emin) S)** holds for every density field with this volume, whatever
  penalty, filter, projection or optimizer produced it. How sharp it is depends on v alone.
- **Not from the finished design (my calc, beam of section 9.1):** with the displacements of the SIMP result the bound
  is 29.2, worthless, because empty cells may be strained at will. A separate run with p = 1 and no filter gives 161.3
  after 5, 163.6 after 10 and 164.07 after 20 steps, where its own compliance is 164.41: the best possible value is
  known to 0.2 %. On the sheet of section 9.4 the two meet within 0.2 % after 20 to 42 steps.
- So the price is 10 to 20 more solves, and well-conditioned ones, because p = 1 leaves few empty cells.
- What the distance means on that beam (my calc): the density-filter design, 233.71, lies 42 % above the bound, mostly
  because of its grey material; the projected one, 189.14, lies 15 % above.
- **It also holds for every real body** of volume ≤ V* inside the design space, not only for densities on this mesh: v
  is admissible for the body too, and its strain energy cannot exceed that of the best-placed volume V*. For this the
  energy density of v must be sorted point by point (a few points per cube), not cube by cube. A body solved by finite
  elements looks slightly too stiff, so allow 1 % there.
- Several load cases with weights a_k: replace Fᵀv by Σ a_k F_kᵀ v_k and w_e by Σ a_k w_e(v_k).
- What to expect: Table 1 of the same paper gives for its 1 by 2 cantilever at volume fractions 0.125 / 0.25 / 0.50 /
  0.75 the sheet 42.11 / 44.95 / 51.88 / 61.52, the best microstructure 50.88 / 52.40 / 56.73 / 63.56 and SIMP with p =
  4 54.71 / 54.55 / 58.14 / 64.28. So even the theoretical best lies 21 / 17 / 9 / 3 % above the bound and SIMP 30 / 21
  / 12 / 4.5 % (my calc). The window must say this, or the user takes the distance for a fault.
- Compare the **finished body** with the bound, not the grey field.
- A result **below** the bound is always an error in the program.

---

## 2. A stress limit

**Sources**
- Norato, Smith, Deaton, Kolonay 2022 (formulas and tables read on the rendered pages):
  https://par.nsf.gov/servlets/purl/10432280
- PolyStress: Giraldo-Londoño, Paulino 2021: https://par.nsf.gov/servlets/purl/10308918
- Deng, Vulimiri, To, 146 lines: https://arxiv.org/pdf/2104.01210
- TOF3D: Pedrini, Andrade, Ferro 2026: https://arxiv.org/pdf/2611.12027
- Salazar de Troya, Tortorelli: https://www.osti.gov/servlets/purl/1481053

### 2.1 Formulas (Norato et al.; one inequality for all elements e and load cases)
- Stiffness ρ̂ = ρmin + (1 − ρmin) ρ̄ᵖ (3). Stress of the solid material at the same strain: s_e = von Mises of C0 B_e
  u_e (8), (9).
- Relaxed stress σ̃_e = ρ̄^(p−q) s_e with 0 < p − q < 1 (10), (11). The reason is the "singular optimum problem":
  without the relaxation a member may not vanish, because its stress stays finite while its density goes to zero. With
  it the stress of empty elements goes to zero. Used values: p = 3, q = 2.5, so σ̃ = ρ̄^0.5 s. Deng et al. and TOF3D use
  the same 0.5.
- P-norm of h_e = σ̃_e/σ* : ‖h‖_P = (Σ h_e^P)^(1/P) (25); constraint γ ‖h‖_P − 1 ≤ 0 (24).
- The P-norm is not the maximum: over N equally stressed elements it is N^(1/P) times too large (my calc: 25 000
  elements, P = 8: factor 3.55). The scaling γ closes that gap ("adaptive constraint scaling" of Le et al. 2010, as
  printed by Norato (26), (27)): γ_I = α max(h)/‖h‖_P + (1 − α) γ_(I−1), α = 1, or 0.8 when the last two changes of γ
  have opposite signs. "The parameter γ is ignored in the sensitivity analysis".
- Derivative: one additional (adjoint) solve per load case with the same matrix (28), (29). Written out (my calc) with
  w_e = (h_e/‖h‖_P)^(P−1), M the von Mises matrix and σ_e = C0 B_e u_e:
  K λ = Σ_e w_e ρ̄_e^(p−q)/(σ* s_e) B_eᵀ C0 M σ_e and
  ∂‖h‖_P/∂ρ̄_e = w_e (p − q) ρ̄_e^(p−q−1) s_e/σ* − p (1 − ρmin) ρ̄_e^(p−1) λ_eᵀ k0 u_e.
- **Tried (my calc):** on the L-bracket of section 9.7 with 1,600 elements and a random field this derivative agrees
  with central differences (step 1e-4) to 7e-9 along a random direction, and to 7e-10 of the largest entry in single
  elements.
- With p − q < 1 the derivative is infinite at ρ̄ = 0: keep the variables above a small value (the paper: ρmin² = 1e-6).
- P: "no clear guideline as to how to choose a good value of P a priori" (Norato). P > 30 is ill-conditioned (Deng et
  al.). The papers use 6 to 10.
- **The same paper's own method needs no scaling** ("maximum rectifier function", formulas (13)-(22) and Table 1,
  rendered pages 4 to 8): x_e = σ̃_e/σ* − 1; smooth ramp h_e = (1/κ) ln(1 + e^(κ(x_e + x_s))) with x_s = (1/κ) ln(e^(κε)
  − 1); φ_e = e^(h_e); one limit (1/β) ln((1/n) Σ_e e^(βφ_e)) − 1 ≤ 0. ε = 1e-3, κ = 2β; β starts at 6 and grows by 0.2
  per step to 16 once the largest stress is below twice the limit. Its answers hardly depend on β: volume fraction 0.260
  to 0.268 on the mesh where the scaled P-norm gives 0.311 to 0.386 (section 9.7).
- The alternative without a norm: one constraint per element in an augmented Lagrangian (PolyStress (19)):
  g = m_E Λ (Λ² + 1), Λ = σv/σlim − 1. It costs many more iterations (up to 150 outer steps of 5) but finds the same
  shape on 50 176 to 501 264 elements.

### 2.2 How far these results can be trusted
- **The published answers for one and the same L-bracket scatter by a factor 1.8**: volume fraction 0.228 to 0.409,
  depending on P, the scaling rule and the mesh (Norato Table 2, section 9.7). The scaling "can occasionally end up
  violating the constraint significantly".
- The way there matters: with other tolerances of the linear solver the same stress-limited 3-D bracket ended at +24 to
  +26 % compliance instead of +12 %, while five plain compliance runs differed by less than 0.01 % (TOF3D).
- The stress of a density field is not the stress of a part. The boundary is "defined by an interphase of "partially
  filled" finite elements which renders useless stress computations"; "stress fields are not accurately resolved with
  the density method due to the blurred boundary region" (Salazar de Troya, Tortorelli).
- Elements next to loads and supports must be left out of the stress measure (TOF3D leaves out three element sizes),
  otherwise the limit is governed by the point where the load is applied.

### 2.3 What follows for the program (my reasoning)
- The stress limit steers the optimizer. It is never reported as fulfilled from the density field. The reported safety
  factor comes from the closed body in two solvers (section 7).
- If the body misses the limit, the program says so with the number. It may offer one more round with a limit lowered by
  the measured ratio; it does not do that silently.
- First version: minimum compliance with a mass limit, stress checked on the body. Second version: least mass with a
  stress limit, after benchmark T8 has passed. Try the rectifier form of Norato et al. first (less scatter), the scaled
  P-norm second.

---

## 3. Manufacturing wishes

### 3.1 Regions that stay
- "For density-based methods, retained elements are forced to full material" (STORX, section 6.5.3); their derivatives
  are set to zero.
- This is not optional. In PyTopo3D's study of ten 3-D parts the plain density filter lost loaded nodes in **7 of 10**
  thresholded results, staged projection still in 6 of 10; with solid pads under all loads and supports 3 of 3 were
  complete, single bodies
  (https://github.com/jihoonkim888/PyTopo3D/blob/main/docs/verification/output-quality.md ).
- The filter must know the pads. PyTopo3D sets ρ = 1 in the pad and leaves the pad's columns out of the row sum of the
  filter, so that a pad does not smear material into its neighbours (same page).
- Rule: every face with a load, support or contact keeps a layer of at least one minimum wall thickness; the user can
  add faces and thicknesses. The pads count as mass. If they need more than the mass allowed, the run is refused.

### 3.2 Minimum member size
- The robust formulation of section 1.3 with thresholds 0.75 / 0.50 / 0.25: filter radius = wanted wall thickness b.
- Elements: at least three across b. OptiStruct's own default with a draw direction is "three times the average mesh
  size of the relevant components"
  (https://2025.help.altair.com/2025/hwsolvers/altair_help/topics/solvers/os/mfg_topology_draw_direction_constraints_r.htm
  ). Fernández et al. use four elements for the radius.
- The size control in established programs is a wish, too: OptiStruct writes "results that contain members significantly
  under the specified minimum member size can still be obtained"
  (https://help.altair.com/hwsolvers/os/topics/solvers/os/mfg_topology_opt_intro_c.htm ). So the finished body is
  measured (section 5, line 7) and the smallest wall is shown.

### 3.3 Symmetry
- In the filter: P(η) = (P_F ∘ P_s)(η), P_s maps the design function to its mirror image, for example η(x1, |x2|)
  (PolyStress appendix B, rendered page 2088). On cubes, with the mirror plane on a grid plane, it is the average of the
  field and its mirrored array. On a tetrahedral mesh, which is never symmetric itself, it becomes weights with the
  mirrored position added: w(x_e, x_k) + w(x_e, m(x_k)) (my reasoning).
- The wish may be useful although loads are not symmetric: PolyStress shows a corbel whose material makes the free
  optimum unsymmetric. It always costs stiffness or mass, because "imposing symmetry adds additional constraints".
- The program checks loads and supports and says when they are not symmetric.

### 3.4 One pull direction (casting, moulding, milling from one side)
- What it means: "machinability means that the density field must be monotonically increasing in the insertion direction
  without any internal holes" (Deng, To, https://arxiv.org/pdf/2107.04017 ). For moulds the part "should not have
  concave geometry and any interior voids" (Lazarov, Wang, Sigmund 2016).
- Formula (Deng, To (1), (2), (5), rendered pages 4, 5): ρ_p = H2( Σ_{f∈M} H1(ρ_f) ), summed over the elements M on the
  line against the pull direction (distance to the line below d0), with H1(x) = (tanh(10x − 3) + 1)/2 and
  H2(x) = (tanh(6x − 3) + 1)/2. Several directions: the product of the fields (6).
- What it costs, their 144 x 48 x 48 cantilever at 30 %: compliance 10.43 free, 10.77 to 13.64 with two directions.
- Their warning: "we do not recommend applying uniform density distribution to initialize the design domain"; start from
  the result without the wish.
- Another known form is "an explicit parametrization for casting constraints based on a Heaviside projection" (Gersborg,
  Andreasen 2011, in the words of Lazarov, Wang, Sigmund 2016; the paper itself could not be read, Appendix A).
- On cubes the sum runs along the columns of the grid, so one grid axis is laid along the pull direction. On tetrahedra
  the elements are sorted into the columns of a background grid first; storing M element by element would need about
  N^(4/3) entries (my reasoning).
- Check on the body, exact and independent of the formula: along every line in the pull direction the closed surface is
  crossed exactly twice (once in, once out). More crossings = undercut = refused, with the place shown.

### 3.5 What a commercial study asks its user
SOLIDWORKS' topology study: goals "minimize the mass or displacement of your part, or to maximize its stiffness (best
stiffness-to-weight ratio)"; controls "Preserved Regions", "Thickness Control", model symmetry and "De-Mold Pull
Direction"; several load cases; output as a "smoothened mesh"
(https://blogs.solidworks.com/products/solidworks/highlights-solidworks-simulation-2018-new-toplogy-study ). The input
list in section 10.3 covers the same set.

---

## 4. Continuation and stopping

### 4.1 Continuation
| Quantity | Printed schedules |
|---|---|
| p | from 1 in steps of 0.2 every 50 iterations (Sigmund, Aage, Andreassen 2016); 1 to 4 in steps of 0.25, 20 iterations each (Peetz, Elbanna, https://arxiv.org/pdf/2001.01655 ); 2 to 3 in steps of 0.05 (STORX) |
| β | 1 to 512, doubled every 50 iterations or when the change is below 0.01 (88-line paper) |
| β, automatic | Δβ = max(−(γ/2)(f_k + f_(k−1))/(f_k − f_(k−1)), 0), γ = 1e-4, at most 0.2 β per step, only while the grey measure is above 0.01 (Dunning (6), (7), rendered page 5, https://arxiv.org/pdf/2404.14111 ) |

- "starting the optimization with a large value of β can cause convergence problems and limits design exploration"
  (Dunning). PyTopo3D saw the same: fixed β = 16 reached its tolerance in 5 of 10 cases, staged β in 9 of 10.
- Both p = 1 at the start and the staged β make the result less dependent on the start field, but not independent
  (section 5, line 8).

### 4.2 Stopping
- The 1 % rule of the 99- and 88-line codes is by their author's word "a rather "sloppy" convergence criterion and could
  be decreased if needed".
- Better measured on the physical field: ‖Δρ̄‖₂/√m < 1e-6 is "less affected by local oscillations" (Ferrari, Sigmund).
- Small changes do not prove an optimum. "the optimization rapidly finds a fairly good design but requires a very large
  number of iterations for just slight improvements in objective function but rather large changes in geometry"; one
  example improved by 5.5 % between iteration 100 and 1,562 (Rojas-Labanda, Sigmund, Stolpe 2017,
  https://backend.orbit.dtu.dk/ws/files/140107812/Slow_moving_boundaries_forum.pdf ).
- PyTopo3D asks for three consecutive updates below 0.01 at the final p and β; its twelve benchmarks then needed 42 to
  1,238 updates (docs/verification/stopping.md of the same repository).
- **Rule for the program (my reasoning):** stop only in the last stage of p and β, after three consecutive steps with
  max |Δρ̄| ≤ 0.01 **and** relative change of c ≤ 1e-4, with the volume met to 1e-4. At the iteration limit the run ends
  as "not converged"; the body may still be built and solved, but the window says that the shape was still moving.

---

## 5. Known failures and how the program finds them

| # | Failure | What is known (source) | Test in the program |
|---|---|---|---|
| 1 | Checkerboards | "unusually low compliance ... artificially high stiffness"; such values are not "admissible values" (Bourdin 2001) | cannot pass the filter with rmin ≥ 2 h; runs without a filter are not offered |
| 2 | Mesh-dependent shape | results converge only "when the filter is fixed" (Bourdin) | radius in mm; second run on a mesh 1.5 times finer, compliance compared |
| 3 | Grey material | plain filter: median 23.4 % grey cells in ten 3-D parts, staged projection 3.5 % (PyTopo3D) | share of cells with 0.1 < ρ̄ < 0.9 below 5 % and M_nd shown |
| 4 | Solid islands | "Solid islands consist of different agglomerations of solid materials which are not connected" (Cool, Aage, Sigmund, https://arxiv.org/pdf/2501.09402 ) | connected components over shared faces; every load and support on the same one; others are removed and their mass is named |
| 5 | Closed cavities | matter for powder removal and casting (same review) | components of the empty region that do not reach the outside; shown, refused with a pull direction |
| 6 | Load or fixture face lost | 7 of 10 (section 3.1) | loaded / fixed face area of the body against the CAD part |
| 7 | Members thinner than wanted, one-node hinges | section 3.2 | erode the body by b/2: the component count must not rise; smallest wall shown |
| 8 | Local minimum, start field | six runs of one two-bar problem ended between 11.247 and 12.034, 7.0 % apart (Rojas-Labanda et al. 2017, my calc); 3-D runs started from another finished design ended 10.6 % below to 9.2 % above the even start (PyTopo3D, docs/limitations.md) | second start field on request; both compliances shown; distance of the body to the bound of section 1.8 always shown |
| 9 | Shape fits one load only | "extremely sensitive to variations in the load angle" (Senhora, Menezes, Paulino 2023, https://par.nsf.gov/servlets/purl/10434896 ) | vulnerability, section 5.1 |
| 10 | Threshold decides the topology | at 0.6 instead of 0.5 a part lost four loaded nodes (PyTopo3D) | body at levels ±0.1: same number of bodies, or a warning |
| 11 | Element too stiff | section 6.1 | second solve with better elements, section 7.4 |
| 12 | Rounding | matrix entries in single precision gave up to 5.4 % compliance error, growing with the mesh (TOF3D) | double precision throughout; Fᵀu against twice the strain energy ≤ 1e-6 |
| 13 | Self-weight, spin | "non-monotonous behaviour of the compliance, possible unconstrained character of the optimum and parasitic effect for low densities" (Bruyneel, Duysinx, https://orbi.uliege.be/bitstream/2268/574/1/smo1199_revfinal.pdf ) | refused at first (section 10.4); later their modified law: linear below ρ = 0.25, and GCMMA |

### 5.1 Vulnerability: the test for load-dependent results
- An engineer quoted by Kočvara: "When we use off-the-shelf topology optimization software, we always consider not only
  the nominal loads but also their angular perturbations by up to 30 degrees."
  (https://arxiv.org/pdf/1307.7547 , rendered page 4)
- Definition there: V = c_rob/c*, the largest compliance over the perturbed loads divided by the nominal one; "almost
  robust" if V ≤ 1.05. His single horizontal bar under a horizontal load "is extremely unstable with respect to any
  vertical perturbation of the load and its vulnerability approaches infinity"; adding the worst load as a second load
  case and repeating cures it in two rounds.
- For the program (my reasoning): the final body is linear, so three solves per loaded face (unit force in x, y, z) give
  a 3 x 3 flexibility matrix S. The compliance for any direction d of a force of size F is F² dᵀ S d, and the worst
  direction within a cone of 30° is found by scanning d. The window shows "tilting this load by 30° makes the part N
  times softer" and offers the worst direction as a further load case. It is information, not a reason to refuse.

---

## 6. On a real part: tetrahedra or cubes

### 6.1 Which element
- Linear tetrahedra are too stiff: "while linear tetrahedral elements perform poorly, quadratic tetrahedral elements
  perform equally well or outperform hexahedral elements" (Schneider et al., https://arxiv.org/pdf/1903.09332 ).
- Printed size of the error in topology optimization: hollow cylinder in torsion, linear tetrahedra, 9,977 elements J =
  1.1397, 451,584 elements J = 1.2064 (https://arxiv.org/pdf/1312.7016 , Figure 10): the coarse mesh looks 5.5 % too
  good (my calc; the designs differ a little, too). PyTopo3D re-meshed one finished body with linear tetrahedra: 303
  elements 0.530 N mm, the same surface with 2,424 elements 0.688 N mm, +29.7 %
  (https://github.com/jihoonkim888/PyTopo3D/blob/main/docs/verification/independent-fem.md ).
- **Trap:** under given loads a displacement element always shows too little compliance. So "lowest compliance" never
  proves the better design unless both designs are evaluated with the same fine mesh and element (my reasoning).
- If tetrahedra: straight-sided quadratic ones (10 nodes), **one density per element**. The element matrix is then
  exactly E(ρ̄_e) times a fixed matrix, so compliance and derivatives need no extra integration. Linear tetrahedra only
  for a preview that carries no numbers.
- **Own check (my calc: scikit-fem and an own assembly agree in all digits; cantilever 4 x 1 x 1 with a shear load at
  its end; compliance against 12,288 quadratic elements):**

  | Elements | Unknowns quadratic / linear | Quadratic | Linear |
  |---|---|---|---|
  | 192 | 1,275 / 243 | −1.0 % | −48 % |
  | 1,536 | 8,019 / 1,275 | −0.2 % | −21 % |
  | 12,288 | 56,355 / 8,019 | 0 | −6.5 % |
  | 24,000 | - / 14,883 | | −4.3 % |

  Two quadratic elements over the depth of a member are better than ten linear ones.

### 6.2 What one iteration costs (printed numbers)

| Mesh | Method and machine | Time per iteration | Memory | Source |
|---|---|---|---|---|
| 60 x 20 / 150 x 50 / 300 x 100 squares | MATLAB, direct, Core2 Duo | 0.15 / 0.72 / 1.85 s | | 88-line paper |
| 48 x 24 x 24 H8 | MATLAB, direct | 17.4 s (1741 s per 100; 96 % state solve) | | Ferrari, Sigmund |
| 48 x 24 x 24 / 96 x 48 x 48 H8 | multigrid CG | 1.79 / 14.20 s | | Ferrari, Sigmund |
| 10,240 H8 | SciPy direct / PyPardiso 4 threads / matrix-free multigrid 1 thread, Ryzen 7 7800X3D | 5.33 / 0.486 / 0.072 s (one solve, filter, gradient) | 917 / 766 / 179 MiB | PyTopo3D (a) |
| 36,000 / 170,000 H8 | matrix-free multigrid, 1 thread, Apple M3 | 0.233 / 1.27 s | 228 MiB / - (Ryzen) | PyTopo3D (a) |
| 60,000 to 164,000 H8, ten 3-D parts | the same, whole runs of 422 to 1,237 steps, 1 thread | 5 to 59 min per run | 531 MiB at 200,000 | PyTopo3D (a) |
| 6 million linear tetrahedra | FEniCS, 1 core / 16 cores | 10 min 50 s / 1 min 40 s | | https://arxiv.org/pdf/2012.08208 |
| 0.5 / 5.2 million H8 | GPU RTX 3060, matrix-free, single precision | 0.46 / 2.5 s, with stress 4.6 s | 1.6 GiB (5.2 M) | TOF3D |

(a) https://github.com/jihoonkim888/PyTopo3D/blob/main/docs/verification/cpu-matrix-free.md

- A direct solver is only good for previews: at 27,648 H8 elements it already takes 96 % of the time.
- Iterations needed: 42 to 1,238 in PyTopo3D's twelve benchmarks, 928 for the 3-D MBB beam of TopOpt in PETSc ("1800
  cores ... 4 hours and 32 minutes",
  https://www.topopt.mek.dtu.dk/-/media/subsites/topopt/apps/dokumenter-og-filer-til-apps/petsc-1-.pdf ). Plan for 100
  to 300 iterations and let the user see a usable shape early (my reasoning).

### 6.3 The state solve on tetrahedra in this program
- Conjugate gradients with algebraic multigrid (AMG): no hierarchy of meshes is needed, which geometric multigrid would
  require. "AMG preconditioners offer improved robustness over GMG preconditioners as topologies evolve, albeit with a
  higher overhead cost"; iterations "almost never exceed 100" (Peetz, Elbanna, https://arxiv.org/pdf/2001.01655 ).
  Their settings: block strength of connection with θ = 0.003, six rigid-body modes, weighted Jacobi, relative residual
  1e-7 or 1e-8, start from the last displacements.
- Their verdict for 3-D is sober: AMG is "much less competitive, mainly due to the high cost of assembly" of the denser
  coarse levels, and they recommend a mix of geometric and algebraic levels. On the body-fitted tetrahedra of a CAD part
  there is no geometric hierarchy, so AMG is the only choice and its set-up time will count (my reasoning).
- `pyamg` 5.4.1 (MIT) is already in requirements.txt. It has smoothed aggregation with near-null-space vectors, single
  threaded. The rigid body modes must be given; without them AMG is slow on elasticity.
- A second AMG is already in the pack: Kratos contains the AMGCL library with "transparent acceleration of the solution
  phase with help of OpenCL, CUDA, or OpenMP technologies"
  (https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/kratos/linear_solvers/amgcl_solver.h ). The static
  study uses Kratos' direct solver today (`run_kratos.py`, line 160). If `pyamg` on one thread is too slow, try this
  first; the two then check each other.
- Start each solve from the last displacement. Tolerance 1e-6 relative is enough for the compliance, whose error is of
  second order in the displacement error (my reasoning); 1e-8 when a stress limit is on (section 2.2, second point).
- The other solvers of the program: Kratos sets one Young's modulus per element in its own SIMP control
  ("CreateEntitySpecificPropertiesForContainer",
  https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/applications/OptimizationApplication/python_scripts/controls/material/simp_control.py
  ); CalculiX takes one material per element set, so the density must be put into bins (64 to 256 levels, the **same
  bins in both solvers**); Elmer takes an element field as matrix multiplier (section 8.2); FEniCSx takes a cell-wise
  constant modulus but has no PETSc in the pack, so only small meshes.
- **Measured on quadratic tetrahedra (my calc: own NumPy assembly, `pyamg`, CG to 1e-6, one thread, processor time;
  design field of bars with a stiffness of 1e-6 in the empty cells):**

  | Tetrahedra | Unknowns | Matrix from stored element matrices | AMG set-up | CG | One step |
  |---|---|---|---|---|---|
  | 3,000 | 14,520 | 0.05 to 0.08 s | 0.3 to 0.4 s | 40 to 56 steps, 1.1 to 1.4 s | 1.5 to 1.9 s |
  | 12,288 | 55,488 | 0.3 s | 1.1 to 1.7 s | 41 to 48 steps, 4.8 to 9.0 s | 6 to 11 s |

- Details of that test: the threshold θ = 0.003 helped on the small mesh (40 instead of 56 steps) and not on the larger
  one (48 instead of 43). Keeping the multigrid hierarchy of the last design cost more than it saved (70 steps instead
  of 41 after the members had moved by 1 % of the depth). The last displacements as start saved one step in seven (35
  instead of 41).
- Make the element matrices once and only scale them: a fresh assembly of the 3,000 elements by scikit-fem took about 50
  times as long as scaling and adding stored element matrices (my calc).
- How large the task becomes: with elements of edge b/3 a design space of volume V has about 6·√2·(3/b)³·V tetrahedra
  (my calc: volume of a regular tetrahedron of edge a = a³/(6√2)). For a design space of 100 x 60 x 40 mm and b = 6 mm:
  2 mm elements, 255,000 tetrahedra, about 1.1 million unknowns with quadratic elements (my calc: 1.4 nodes per
  tetrahedron) and about 1.1 GB for the matrix alone (my calc: 84 entries of 12 bytes per row). The estimate is shown
  before the run starts, with the memory needed and the free memory.

### 6.4 The other grid: cubes for the optimizer, tetrahedra only for the proof
- **Size.** A cube holds as much as 8.5 regular tetrahedra of the same edge (my calc: 6√2). The part above needs 30,000
  cubes and 100,000 unknowns instead of 255,000 tetrahedra and 1.1 million unknowns.
- **Time.** PyTopo3D's NumPy solver takes 0.23 s for 36,000 cubes on one thread, and its ten 3-D parts with 60,000 to
  164,000 cubes ran to full convergence in 5 to 59 minutes, also on one thread (table in 6.2).
- **How the solver works** (PyTopo3D, MIT, https://github.com/jihoonkim888/PyTopo3D/blob/main/docs/matrix-free.md ;
  newer than its package 0.6.1): conjugate gradients with one multigrid V-cycle, trilinear transfer, Galerkin coarse
  matrices, two damped Jacobi steps on each side, the coarsest matrix factorized, double precision. "A displacement
  counts only when the residual, recomputed from the fine operator, is at most 1e-10 of the load". TOF3D works the same
  way with damping 0.6. For a part inside its box TOF3D builds the coarse levels from an operator in which the cells
  outside keep the modulus Emin; that "cut the iterations per solution of the L-bracket example" from 214 to 26.
- **What becomes simpler** (my reasoning): all cells weigh the same, so the filter is a plain convolution; mirror
  symmetry is exact; a pull direction is a column of cells; pieces and cavities are found by labelling a picture; the
  contour has no sliver triangles from irregular cells.
- **What becomes provable** (my reasoning): the printed 3-D values of sections 9.2 and 9.3 were made with this very
  element and filter, so they test the code that the user runs, not a second version of it. scikit-fem, Kratos and Elmer
  have the same 8-node element, so a second solver must give the same compliance to solver accuracy, not to a few per
  cent. And Elmer's distance filter without volume weights (section 8.2) is then exactly the own one.
- **What it costs** (my reasoning): faces that are not parallel to the grid become steps, and thin members look too
  stiff. A square bar of 1 / 2 / 3 / 4 / 6 such cubes over its depth is 54 / 13.5 / 6.0 / 3.4 / 1.5 % too stiff in
  bending (my calc: energy of one slice under pure curvature, section free to deform, ν = 0.3). So three cubes for the
  smallest wall are the least, and the numbers of the body, not of the field, count. What to do about the faces:
  1. Loads: sample the triangles of the loaded CAD face and give the force of every sample to the eight nodes of its
     cube with the trilinear shape functions. Force and moment stay exact, because these functions reproduce 1 and x.
     PyTopo3D takes only planar and cylindrical faces and splits each sample equally over four nodes; its moments "use
     the **mapped** nodes" (docs/cad.md of the same repository).
  2. Kept pads: all cubes within one wall thickness of a loaded or fixed face; the nodes of the cubes that a fixed face
     crosses are fixed.
  3. The exact CAD faces come back by boolean operations on the finished surface. PyTopo3D's guide does this with
     `manifold3d` (Apache-2.0): "The first step removes everything outside the original part, holes included. The second
     adds the exact plate and eye."
     (https://github.com/jihoonkim888/PyTopo3D/blob/main/docs/lighten-a-part.md ). Continue the density by one layer of
     cubes beyond the part before the contour is cut, otherwise the surface "can end half a cell further in" than the
     design space (its docs/limitations.md).
- PyTopo3D is a check and a source of MIT code, not the finished feature: one load case, no stress limit, no minimum
  member size (its docs/limitations.md and docs/verification/output-quality.md).

### 6.5 Which grid (my conclusion)
- **Cubes for the optimizer, tetrahedra for the proof.** For the part of section 6.3 the measured times on tetrahedra
  mean, in proportion to the unknowns, 2 to 3.5 minutes per step and 7 to 12 hours for 200 steps on one thread (my
  calc). At PyTopo3D's printed speed 200 steps on 30,000 cubes take about one minute per load case.
- Nothing is lost in the result: the density field only has to find the shape. Every number shown comes from the
  finished body on tetrahedra, solved twice (section 7.4).
- Tetrahedra as design grid stay the second choice, for parts whose walls would need too many cubes. The formulas are
  the same, with element volumes in the filter (section 1.2) and in the derivatives (sections 1.1 and 1.6).

---

## 7. From the density field to a closed body and its proof

### 7.1 What printed comparisons say

| Case | Density field | Body cut at the level that keeps the volume | Smooth body | Source |
|---|---|---|---|---|
| Cantilever 20 mm, 1 mm elements | V 0.4007, 3.411 J | level 0.5186, V 0.4017, 2.832 J, 0.3010 MPa | V 0.3942, 3.075 J, 0.2543 MPa | https://arxiv.org/pdf/2512.06976 |
| Robot gripper | V 0.3000, 115.6 kJ | level 0.5007, V 0.3001, 94.8 kJ | V 0.3001, 102.1 kJ | same |
| Three cases with pads, projection | 0.12041 / 0.6316 / 3.1513 | 0.11803 / 0.58862 / 2.8247 | | PyTopo3D, output-quality.md |
| Top3d 30 x 10 x 2, no projection | 964.09 | 801.50 (binary cells; 4 pieces) | | PyTopo3D, independent-fem.md |

- The finished body is **stiffer** than its density field, by 10 to 18 % here (my calc: 3.075/3.411, 2.832/3.411,
  102.1/115.6, 94.8/115.6), 2 to 10 % with projection. The reason is printed: extraction "already improves the
  compliance, mainly because inefficient intermediate density regions are removed while maintaining the maximum volume"
  (Swierstra, Gupta, Langelaar, https://arxiv.org/pdf/2004.05448 ).
- A body that is much **softer** than its field is a warning: a member has been cut.
- The peak stress depends on the smoothing: 0.3010 against 0.2543 MPa, 15.5 % lower on the smooth surface.
- Volume errors of 0.03 to 1.6 % are printed; the largest is explained by the re-meshing.

### 7.2 Steps
1. Field. Cubes: the density at the cell centres, continued by one layer beyond the part, then one layer of zeros.
   Tetrahedra: average of the element densities around a node, weighted with their volumes. Use the filtered field
   **before** projection where possible: with nearly black-and-white values "the isosurface will tend to cross through
   the midpoints of the volume elements' edges", which gives ripples (Elder, Quadros,
   https://www.osti.gov/servlets/purl/1393787 ).
2. Cut at the level t, starting with the projection threshold η. Cubes: a contour is a closed surface already.
   Tetrahedra: cut the elements themselves ("clip", `clip_scalar` in pyvista), so that the outer CAD faces remain and
   close the body.
3. Keep only the piece that carries loads and supports; name the mass of what is removed. List closed cavities.
4. Smooth. Cubes: the whole surface, because step 5 brings the CAD faces back. Tetrahedra: only the new surface,
   vertices on CAD faces stay fixed. The windowed-sinc filter of VTK is made for this: "Ten or twenty iterations is all
   the is usually necessary" [sic], "good default value for the PassBand is 0.1", while the plain Laplacian filter "can
   cause the geometry to shrink as the amount of smoothing increases"
   (https://vtk.org/doc/nightly/html/classvtkWindowedSincPolyDataFilter.html ).
   - Do not smooth more to hide ripples: "The ripples are removed, but so is meaningful geometry!" (Elder, Quadros).
5. Cubes: cut off what lies outside the CAD part and add the exact pads (`manifold3d`, section 6.4).
6. Measure the volume of the closed surface and move t by a secant search until it meets the wish; repeat 2 to 5. The
   level shift for the volume is also what Swierstra et al. (9) do.
- **Tried on a voxel result without projection (my calc, 20 x 10 x 10 cubes, wished volume 400, M_nd 27 %):** the level
  0.5 gives 15.4 % too little volume. Smoothing changes the volume by −0.4 %. The search ends at level 0.421 and meets
  the wish after smoothing; the surface is closed and one piece. So a fixed level of 0.5 is only right after a
  projection.
- Volume change by smoothing alone on the same surface: windowed sinc (pass band 0.1) +0.1 % after 10 to 20 passes and
  −4.2 % after 100; Laplacian (factor 0.1) −18.8 % after 20 and −60 % after 100 (my calc).

### 7.3 Files
- STL is the natural output, and the program can already mesh it: `solverstudio/core/mesher.py` classifies the triangles
  into surfaces and fills the closed shell with body-fitted tetrahedra. So the finished shape needs no new import path.
- Before that the triangles must be coarsened to the element size, or the mesher works on every small triangle (VTK's
  quadric decimation is in the pack; not tested here).
- STEP: what comes out is a body of flat triangles. "optimal topologies generated by TO are faceted (triangulated)
  models" that "lack feature/parametric control"; for methods that split the shape into volumes, "we are not aware of
  robust implementations of 3D methods" (Subedi, Verma, Suresh, https://par.nsf.gov/servlets/purl/10191733 ). So the
  program offers a faceted STEP and says that it is one, for measuring and for building over it in CAD.
- gmsh's OpenCASCADE kernel writes the faceted STEP without another package (my calc, balls of flat triangles): 240 /
  1,056 / 2,448 triangles take 1.1 / 2.4 / 4.3 s and 0.5 / 2.4 / 5.7 MB, and are read back as one solid with the same
  volume to 1e-13. That is 2.3 kB per triangle: 20,000 triangles would make 47 MB (my calc). Coarsen the surface first.
- A better mesh from the density field directly: Mmg's level-set mode ("Level-set discretization, extract isosurfaces
  from implicit functions", https://raw.githubusercontent.com/kmarchais/mmgpy/HEAD/README.md ) returns body-fitted
  tetrahedra with the cut as a clean surface. The `mmgpy` wheel for Windows and Python 3.12 exists (MIT, Mmg itself
  LGPL). Worth a trial if the STL way gives poor elements, and the natural partner of a design grid of tetrahedra.

### 7.4 The proof
1. The body goes through the ordinary static study: same material, fixtures, loads and load cases, quadratic elements,
   at least two of Kratos, Elmer, scikit-fem (all three in the single-file program) and CalculiX, one mesh refinement.
   The program's usual static limits decide; nothing is relaxed because the shape came from an optimizer.
2. Loads and supports are found again by position: the kept pads still lie in the CAD faces, so their area must equal
   the CAD face area to 1 %.
3. Shown as result: mass, largest displacement, compliance of every load case, stress and safety factor of the **body**;
   next to it the compliance of the density field, marked "design field, not a result".
4. Red cells: body more than 10 % softer than its field, wrong volume, more than one piece, surface not closed, a wall
   below the minimum, the two solvers apart.
5. Comparison that every user understands: the same numbers for the uncut design space (upper limit of stiffness) and
   the bound of section 1.8 for the wanted mass.

---

## 8. Open programs

### 8.1 Licence, state, Windows (read 2026-12-25)

| Program | Method | Licence | State | Windows | Use here |
|---|---|---|---|---|---|
| **Elmer `TopoOpt`** (https://raw.githubusercontent.com/ElmerCSC/elmerfem/devel/fem/src/modules/TopoOpt.F90 ) | SIMP, density / sensitivity / PDE filter, OC, any mesh | LGPL-2.1+ | in the development branch, tests from 2024 | the module is in the program's Elmer 26.1 | **second optimizer**, section 8.2 |
| **PyTopo3D** 0.6.1 (https://github.com/jihoonkim888/PyTopo3D ) | SIMP on voxels, OC, projection, keep regions, STL and simple STEP in | MIT | 2026-12-24 | pure Python | third optimizer; MIT code for the multigrid solver; test cases |
| `mmapy` 0.3.1 (https://raw.githubusercontent.com/arjendeetman/GCMMA-MMA-Python/master/src/mmapy/mma.py ) | MMA, GCMMA | GPL-3.0-or-later | 2025-09-13 | pure Python | optimizer for stress and several limits |
| `nlopt` 2.11.0 | CCSA-MMA, CCSAQ | MIT + LGPL-2.1+ part | in the pack | yes | check of the own optimizer |
| KratosOptimizationApplication 10.4.4 (https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/applications/OptimizationApplication/README.md ) | "shape, thickness and material/topology optimization" | BSD-4-Clause | wheel for Python 3.12, 1.6 MB | yes | possible later; no example with printed values found |
| BESO for CalculiX (https://github.com/calculix/beso ) | evolutionary, element switching; filters, casting, failure index | LGPL-3.0 | 2025-04-03; needs FreeCAD ≥ 0.18, CalculiX ≥ 2.17 | yes | comparison by hand; no density field, no bound |
| topoptlab 1.0.0 (https://topoptlab.readthedocs.io/en/stable/getting_started.html ) | SIMP, RAMP, filters, projections, OC, MMA | LICENSE is the GPL v3 text; PyPI states none | 2026-05-30 | Python, needs cvxopt | cross-reading of formulas |
| TOF3D (https://doi.org/10.5281/zenodo.24050327 ) | voxels on a GPU, MMA, stress, robust | MIT | 2026-11 | Python + Taichi, CUDA | test cases for the stress limit; needs an NVIDIA card |
| FEniTop (https://github.com/missionlab/fenitop ) | SIMP, PDE filter, OC, MMA | GPL-3.0 | 2024-11-01, FEniCSx 0.7.3 with PETSc | WSL or Docker only | not needed |
| TopOpt in PETSc (https://github.com/topopt/TopOpt_in_PETSc ) | SIMP on boxes of H8, very large | no licence file: **NOT CONFIRMED** | 2026-10-17 | no | not usable (licence, boxes only) |
| ToPy (https://github.com/williamhunter/topy ) | SIMP on boxes | MIT | last release for Python 2.7 | | too old |
| TopOpt.jl 0.18.2 (https://github.com/JuliaTopOpt/TopOpt.jl ) | SIMP, stress, Julia | MIT | 2026-12-25 | needs Julia | not needed |
| SU2 (https://raw.githubusercontent.com/su2code/SU2/master/config_template.cfg ) | element densities, filters, projection, derivatives | LGPL-2.1 (as in THIRD_PARTY_NOTICES.md) | in the pack | optimizer must be added; adjoint build not checked | later, for flow |
| 99-, 88-line codes, top3d (MATLAB) | the reference codes | "The authors reserves all rights" [sic]; top3d "may be distributed and used for educational purposes" | | | **read the papers, write own code; do not copy** |
| FormOpt (https://arxiv.org/pdf/2601.05709 ) | level set, FEniCSx + PETSc | not checked | 2026 | no | not needed |

### 8.2 Elmer's TopoOpt in detail
- What it does (read in the source): the element field `topo mult` = emin + (1 − emin) ρᵖ multiplies the stored element
  matrices of the linear elasticity solver; the module filters, updates by OC and bisection and repeats. It is "based
  heavily" on the 165-line code of Aage and Johansen (2013), not on the 99-line family (header of the source).
- **Its own test case is the 88-line paper's beam** (60 x 20 squares, f = 0.5, p = 3, distance density filter 0.04 L,
  plane stress, E = 1, ν = 0.3) and stores "After 145 SS iterations ... Solver 2 :: Reference Norm = 2.33711676E+02"
  (https://raw.githubusercontent.com/ElmerCSC/elmerfem/devel/fem/tests/TopoOptElast2DCompMin/case.sif ). The paper
  prints 233.71. After 5 iterations the test stores 3.42364262E+02, which makes a quick check of the installed module.
- It accepts tetrahedra, because it only scales the matrices of the ordinary solver. Volume and OC use the element
  volumes, but **the distance filter's weights are rmin − distance without the element volume**, and the run ends with
  "Too many neighbours!" above 1000 elements within the radius. On the program's meshes this is close to, not equal to,
  the filter of section 1.2. Use the PDE filter there, or compare only the finished bodies.
- Not found in its keywords: kept regions, several load cases, stress limit, projection, symmetry, pull direction. It
  can write a "0/1 presentation that conserves volume" and, with the PDE filter, a zero level set with the same volume.
- So it can check the plain task (stiffest part, one load case, one mass) from start to finish, and any density field of
  the own loop through its elasticity solver with the same field as `topo mult`.
- `TopoOpt.dll` lies in the installed Elmer 26.1 (looked up, not run), and `packaging/build_allinone.ps1`, lines 51 to
  53, copies the whole Elmer folder except its compiler, so the users' package should have it, too.

### 8.3 Packages for meshes and geometry
Versions and licences as stated on https://pypi.org/project/NAME/ and in the LICENSE files of the repositories.

| Package | Licence | Remark |
|---|---|---|
| gmsh 4.15.2 (in the pack) | GPL-2.0-or-later | keep the pin: gmsh 5.0.0 (2026-12-18) is AGPL-3.0-or-later |
| VTK 9.7.2, pyvista 0.49.3 (in the pack) | BSD-3-Clause, MIT | clip, windowed-sinc smoothing, decimation |
| mmgpy 0.18.0 | MIT, Mmg LGPL-3.0 | level-set meshing; the plan's note "No ready Windows build found: ... Mmg/ParMmg" is outdated |
| pytetwild 0.4.2 | MPL-2.0 | robust tetrahedra from bad surfaces |
| **manifold3d** 4.0.0 | Apache-2.0 | booleans on closed meshes: brings the exact CAD faces back (section 6.4) |
| `tetgen` 0.8.4 (https://raw.githubusercontent.com/pyvista/tetgen/HEAD/README.rst ) | wrapper MIT, the TetGen library "licensed under AGPL" | not needed, gmsh does the job; see the remark below |
| pymeshfix 0.18.1 | repository GPL-3.0, PyPI AGPL-3 | contradictory, do not use |
| pymeshlab | GPL-3.0 | 55 MB; not needed |
| cadquery-ocp 8.0 | Apache-2.0 | pins VTK 9.6.2, conflicts with the pack |
| slugdev/stltostp v1.0.3 (https://github.com/slugdev/stltostp ) | BSD-3-Clause (LICENSE.txt read) | faceted STEP from STL, Windows program; only if gmsh's own STEP export fails |

- MIT, BSD-3, Apache-2.0, MPL-2.0, LGPL and GPL-3.0-or-later may go into a GPL-3.0 program. AGPL-3.0 may be combined
  with it too, but its network clause then covers the combination. The pack already carries one AGPL program,
  OpenCourant, as a separate executable; a Python module loaded into the program itself is a new decision for the
  project. (My reading, no legal advice; the FSF's compatibility page could not be opened, Appendix A.)

---

## 9. Benchmarks with complete data

The pass limits are in section 10.2. T1 to T14 are the names used there.

### 9.1 T1: MBB half beam (88-line paper)

**Definition**
- Rectangle of nx x ny unit squares (4-node, plane stress), E0 = 1, Emin = 1e-9, ν = 0.3, p = 3, f = 0.5.
- Left edge: ux = 0. Lower right corner: uy = 0. Load −1 in y at the upper left corner.
- Start x = 0.5; OC with move 0.2, damping 0.5, bisection to 1e-3; stop when max |Δx| ≤ 0.01.
- Filter radius "0.04 times the width of the design domain, i.e. 2.4, 6, and 16 for the different meshes".
  **Contradiction in the paper:** 0.04 x 300 = 12, not 16 (my calc). So 300 x 100 is information only.

**Targets** (compliance, page 7 of https://lirias.kuleuven.be/retrieve/225946 , read in the text and on the picture)
| Filter | 60 x 20 | 150 x 50 | 300 x 100 |
|---|---|---|---|
| Sensitivity | **216.81** | **219.52** | 222.29 |
| Density | **233.71** | **235.73** | 238.31 |
| PDE, sensitivity | 218.79 | 217.88 | 219.44 |
| PDE, density | 237.60 | 235.36 | 236.62 |
| Heaviside projection, radius 0.03 x width | 189.14 | 191.49 | 193.24 |

- Mesh effect 60 x 20 to 300 x 100: +2.5 % and +2.0 % (my calc).
- **Repeated with own code from the printed formulas (my calc):** sensitivity filter 216.814 after 106 steps, density
  filter 233.715 after 144. Both equal the printed values in every printed digit.
- The 99-line paper prints the calls `top(60,20,0.5,3.0,1.5)`, `top(32,20,0.4,3.0,1.2)` and others, but **no compliance
  values**.
- Later runs of the same beam, 300 x 100, radius 8.75, 2500 iterations (Ferrari, Sigmund, Table 2): density filter
  252.7, with projection β = 2 246.1, with continuation of p and β 199.6, and 191.8 on 600 x 200. Information only: the
  last run is described as "As T2" (no continuation), but the text also says that "both continuations have finished" in
  it, and none of these runs reached its tolerance of 1e-6.
- Another MBB beam solved by four optimizers on one mesh is in docs/research_tools_frameworks.md, case M-2 (final values
  1.2078e-3, 1.2079e-3, OC 1.2234e-3, MMA 1.2129e-3, https://arxiv.org/pdf/2411.19421 , Table 1).

### 9.2 T2, T3: public reference designs with full density fields

**Source:** Yang, Wang 2026, https://arxiv.org/pdf/2612.08264 ; data (statements and reference designs CC BY 4.0, code
MIT), file `references/full/reference.json` in
https://github.com/nbbllxx0/Evaluating-language-agents-on-exact-restatements-of-structural-optimization-benchmarks

**Definition:** unit squares / cubes, density filter max(0, R − distance), p = 3, E0 = 1, Emin = 1e-9, ν = 0.3, OC with
move 0.2 and damping 0.5, stop at max change < 0.01 or 200 iterations; total force 1 in −y shared equally by the listed
nodes; y upwards.

| Case | Domain, f, R | Supports and load | Compliance | Iterations |
|---|---|---|---|---|
| H1 | MBB half 60 x 20, 0.5, 1.5 | as T1 | **218.80050830797** | 126 |
| H2 | cantilever 80 x 40, 0.4, 2 | left edge fixed, load at (80, 20) | **87.28188645519** | 200 |
| H3 | cantilever 60 x 30, 0.5, 1.5 | left edge fixed, load at (60, 0) | **75.96779833374** | 135 |
| H4 | L 100 x 100 without (40...100, 40...100), 0.4 of the rest, 2 | top edge x ≤ 40 fixed, load at (100, 40) | **243.02329813113** | 200 |
| H9 | 3-D cantilever 80 x 40 x 40, 0.12, 1.5 | x = 0 fixed, load on the line x = 80, y = 20 | **9.10595159274** | 200 |

- T2 evaluates the stored fields once more; T3 repeats the optimization. The authors accept a design with compliance
  ≤ 1.02 x reference.
- Warning by the authors: "The distance from the global optimum is unknown for continuum designs." Designs made without
  the filter reached 0.659 x the reference: **only fields that obey the same filter may be compared.**
- **Repeated (my calc):** own stiffness matrix and SciPy's direct solver give H1, H2, H3 and H4 to 6e-12, 1.5e-12,
  1.5e-12 and 2e-11 relative. The first row of the stored arrays is the **top** of the domain. An own optimization of H1
  ends at 218.803 after 127 steps (+0.001 %).
- Trap found on the way: in H4 the nodes inside the removed corner must stay free (cells there keep Emin). Holding them
  at zero made the part 5.9e-6 too stiff, which the limit of T2 detects.

### 9.3 T4: 3-D cantilevers of the top3d code

**Source:** code https://github.com/kliu99/Top3d/releases/download/1.0/top3d.m ; values from the original code run in
GNU Octave: https://github.com/jihoonkim888/PyTopo3D/blob/main/docs/verification/top3d.md . The paper (Liu, Tovar 2014)
could not be read, so its printed values are **NOT CONFIRMED**.

**Definition:** nelx x nely x nelz unit cubes (8-node), E0 = 1, Emin = 1e-9, ν = 0.3, p = 3; face x = 0 fixed; load −1
in y at **every** node of the edge x = nelx, y = 0 (so the total is nelz + 1); density filter; OC as in T1; at most 200
iterations, change 0.01.

| Grid | f | rmin | Iterations | Compliance of the final field |
|---|---|---|---|---|
| 30 x 10 x 2 | 0.5 | 1.2 | 119 | **964.087836** |
| 12 x 6 x 8 | 0.3 | 3.0 | 98 | **4547.399297** |

- With another bisection rule: 972.960024 after 67 iterations (first grid).
- **Repeated with own code (my calc):** 964.087835 after 119 and 4547.399297 after 98 steps, the printed digits and the
  printed numbers of steps. Trap: a program that prints the compliance before its last update shows 964.077 and
  4547.234.
- Not usable as a test: the 48 x 24 x 24 cantilever of Ferrari and Sigmund (f = 0.12, rmin = √3, 3993.7 and 4074.3 for
  two filter boundary conditions), because β, η and the move limit of that run are not printed.

### 9.4 T5: variable thickness sheet, a convex problem with a bound

**Source:** Sigmund, Aage, Andreassen 2016, Table 1:
https://backend.orbit.dtu.dk/ws/files/140300672/Michell_plain.pdf

**Definition:** "a 1 by 2 cantilever fixed at its bottom" and "loaded with a unit horizontal load distributed over the
central 20% of the top edge"; 100 x 200 squares, E0 = 1, **ν = 0**, Emin = 0.001, p = 1. Printed quantity Φ = C·f·a with
a = 2 (the domain area). The paper prints C/(f a); beam theory shows that it must be the product: solid cantilever
C = 8/(3/12) + 1.2·2/0.5 = 36.8, Φ(f = 1) = 73.6, in line with the series below (my calc).

| f | 0.125 | 0.25 | 0.50 | 0.75 |
|---|---|---|---|---|
| **p = 1 sheet** | **42.11** | **44.95** | **51.88** | **61.52** |
| rank-2 microstructure | 50.88 | 52.40 | 56.73 | 63.56 |
| SIMP p = 4 (with continuation) | 54.71 | 54.55 | 58.14 | 64.28 |
| Trusses with 8 / 18 / 392 bars | 52.04 / 50.31 / 49.39 | | | |

- Chan's exact truss for vanishing volume: 49.35 = 7.024707829² (my calc confirms the square: 49.3465).
- A Michell truss value bounds only truss-like designs with vanishing volume. Closed-walled 3-D designs beat it: torsion
  ball 142 T² (shell) against 255 T² (Michell). So a Michell number is **not** a bound for a 3-D part.
- **Repeated with own code (my calc):** Φ = 44.698 at f = 0.25 and 51.512 at f = 0.50 on 50 x 100 squares, 51.517 on 100
  x 200. The bound of section 1.8 proves that these are within 0.2 % of the optimum. The printed values lie 0.56 and
  0.71 % higher, so they are not the last word; the 1 % limit of T5 has only 0.3 % left, and the own distance to the
  bound is the sharper test.

### 9.5 T6: least-volume truss with an exact answer

**Source:** He, Gilbert, Song 2019: https://eprints.whiterose.ac.uk/142746/1/trussPython.pdf

**Definition:** domain length 2, depth 1; nodes on a grid; left edge fully supported; unit point load at mid-height of
the right edge, vertical; equal strength σ in tension and compression. Minimize Σ l_i a_i with B q = f, a_i ≥ |q_i|/σ (a
linear program).

**Targets:** exact **7.024707829** P L0/σ. Printed for 20 x 10 divisions (231 nodes, 16,290 members) **7.0747**; 40 x 20
7.0454; 60 x 30 7.0376; 80 x 40 7.0337; 100 x 50 7.0312; 200 x 100 7.0275.
- **Repeated (my calc, SciPy's HiGHS, 8 s):** 231 nodes, 16,290 members, volume 7.0747, that is 0.71 % above the exact
  value.
- Use in the program: the same LP gives a starting truss and, squared, the stiffness limit for slender 2-D designs. The
  paper's script says "The authors reserve all rights"; the LP is five lines with SciPy's HiGHS.

### 9.6 T7: derivatives

- Compliance, volume, P-norm, each through filter and projection, against central differences in at least 20 randomly
  chosen elements of a random field between 0.2 and 0.9. TOF3D does this on 6 x 4 x 3 cubes with step 1e-6 in double
  precision; its criterion is a relative difference of 1e-5, the worst one found is 8.8e-7. Keep the mesh that small: on
  a large one a single element changes the result too little for differences to resolve (my reasoning).

### 9.7 T8: L-bracket with a stress limit (complete data)

**Source:** Norato et al. 2022, sections 5 and 6, Tables 1 and 2 (rendered pages):
https://par.nsf.gov/servlets/purl/10432280

**Definition**
- Square 100 x 100 without its upper right part, arms 40 wide; top edge fixed; force 3 downwards spread over a length of
  5 at the upper end of the right edge. E = 1, ν = 0.3, plane stress, 4-node squares, stress limit 2.4 (von Mises,
  relaxed).
- Minimize the volume. Filter radius 2.5 h, p = 3, q = 2.5, ρmin = 1e-3, MMA, move limit 0.02 (0.04 once the largest
  stress is below 1.2 x the limit), start 0.5, stop at relative volume change 1e-5 (at most 500 iterations) once the
  grey measure of the **unfiltered** variables, (4/n) Σ ρ_e (1 − ρ_e), is ≤ 0.1 (43).

**Targets** (volume fraction / largest relaxed stress / iterations, adaptive scaling)
| h | P = 6 | P = 8 | P = 10 |
|---|---|---|---|
| 2 (1,600 elements) | 0.368 / 2.399 / 133 | 0.337 / 2.400 / 159 | 0.337 / 2.400 / 206 |
| 1 (6,400) | 0.386 / 2.400 / 157 | 0.338 / 2.402 / 155 | 0.311 / 2.399 / 184 |
| 0.5 (25,600) | 0.409 / 2.523 / 500 | 0.321 / 2.753 / 500 | 0.232 / 2.399 / 199 |

- With the paper's own method (section 2.1), β up to 12 / 16 / 20: 0.303 / 0.301 / 0.299 (h = 2), 0.264 / 0.260 / 0.268
  (h = 1), 0.235 / 0.230 / 0.231 (h = 0.5), and 0.228 at h = 0.25 (β 16); largest stress 4.8 % below to 1.9 % above the
  limit; 223 to 500 iterations.
- What the pictures show (Fig. 3 and 7, rendered pages 9 and 10): the paper's own method leaves the inner corner empty
  at h = 1 and 0.5 for all three β. The scaled P-norm keeps a bar **at the corner** at h = 2 and h = 1 for every P and
  leaves it only at h = 0.5 with P = 10, although its largest relaxed stress is at the limit everywhere.
- **Tried with own code (my calc), h = 2, scaled P-norm, 300 steps:** volume fraction 0.3366 for P = 10 (published
  0.337) and 0.3497 for P = 8 (0.337), both with a largest relaxed stress of 2.400. The three elements at the inner
  corner are full, as in the published pictures for this mesh, and the filtered field is still 41 % grey. So a density
  field that keeps the stress limit can still have the sharp corner: only the finished body tells (section 2.3).

**Second case, information only:** PolyStress L-bracket (L = 1 m, arms 0.4 m, P = 2 over 0.06 m, E = 70 GPa, ν = 0.25,
limit 100 MPa, filter 0.05 m): volume fraction 0.33 and 0.34 with two constraint types, 50,176 elements
(https://par.nsf.gov/servlets/purl/10308918 ). The unit of P is not printed; 2 MN per metre of thickness fits
(my calc: 2/(0.06) = 33 MPa mean pressure).

### 9.8 T9: the test case inside Elmer

Section 8.2: MBB 60 x 20 with the module `TopoOpt`; stored objective 342.364262 after 5 and **233.711676** after 145
iterations. It checks that the installed module does what its authors saw, and it links Elmer to T1.

### 9.9 T10 to T12: load cases and load direction

- **T10**, 88-line paper: `top88(150,150,0.4,3,6,1)` with two load cases, forces up and down at the right corners, sum
  of both compliances. No value is printed. The problem is its own mirror image, so both compliances must be equal.
- **T12**, exact answer from beam theory (my calc): prismatic bar with square section h, length L = 10 h, clamped at one
  end, axial load at the other. Turning the load by 30° gives V = cos²30° + sin²30° [4 (L/h)² + 2.4 (1 + ν)] = **101.5**
  for ν = 0.3 (bending L³/3EI, shear 1.2 L/GA, both divided by L/EA). A design optimized only for the axial load is
  exactly this bar, so the window must warn.

### 9.10 T11: from the field to the body

- Exact answer: a ball of radius R = 5 h; every cube (or tetrahedron) gets the share of its volume inside the ball as
  density. Volume 4πR³/3, distance of the surface from the centre R.
- **Tried on 16 x 16 x 16 cubes (my calc):** the level 0.5 gives −3.2 % volume, −3.5 % after 20 smoothing passes. The
  level found by the volume search, 0.447, gives the right volume with the surface −0.05 to +0.11 h from the true
  radius, closed. The limits of T11 can be met.
- Published comparison: table in section 7.1. The beam's height is not printed in the source, so the numbers show
  ranges, not a target.

### 9.11 T13: manufacturing wishes
Only exact geometric tests, because printed compliances under such wishes come without complete data, and restricted
designs were sometimes better than free ones (10.21 against 10.72, Deng and To, MBB with two directions), which shows
local minima, not an effect of the wish.

### 9.12 T14: loads on the grid of cubes
Exact resultants (my calc: force F, moment about the origin r × F with r = centre of the face), cubes of 2 mm:
- Bore of radius 5 mm and length 20 mm, axis along y, centre (50, 10, 20) mm; force (0, 0, −1000) N spread evenly over
  its wall: moment (−10,000, 50,000, 0) N mm.
- Flat face 40 x 20 mm, normal (0.5, 0, 0.866), centre (30, 10, 40) mm, pressure 1 MPa: force (−400, 0, −692.8) N,
  moment (−6,928, 4,785, 4,000) N mm.

---

## 10. Recommendation

### 10.1 Approach for this program

**What runs**
1. **Design space:** the user's CAD part on a grid of cubes, edge h ≤ b/3 (b = smallest wall wanted); a cube counts when
   its centre lies in the part. Faces with loads and supports get kept pads (section 6.4).
2. **Own optimizer** (new module, own code from the printed formulas): modified SIMP, p from 1 to 3, density filter with
   radius b, projection with thresholds 0.75 / 0.50 / 0.25 (one state solve per load case), OC for "stiffest part with
   this mass", compliance per load case. State solve: conjugate gradients with multigrid; start with `pyamg` on the
   assembled matrix, then the matrix-free V-cycle of section 6.4 for large grids.
3. **Body:** cut at the level that keeps the mass, smoothed, CAD faces and pads put back, one closed piece, STL and
   faceted STEP (section 7).
4. **Proof:** the body on body-fitted tetrahedra in two solvers of the ordinary static study with a mesh refinement
   (section 7.4).
5. Later, in this order: symmetry and pull direction (after T13), stress limit with MMA (after T8), tetrahedra as design
   grid for thin-walled parts (sections 6.1 to 6.3). SiMPL (section 1.6) only if a 3-D measurement shows fewer solves.

**Which checks, and why they are independent**

| Question | Check | Why independent |
|---|---|---|
| Is the compliance of the design field right? | the final field once more on the same grid in Kratos (one modulus per element), Elmer (its element field) or scikit-fem | other element code, other assembly, other equation solver; the same 8-node element, so they must agree to solver accuracy |
| Are the derivatives right? | central differences (T7), in the tests | uses only the solve, not the adjoint formulas |
| Does the optimizer work? | printed values T1 to T4; Elmer's `TopoOpt` as second optimizer on the same grid; NLopt's CCSA on small cases | other authors, other language, other update code; NLopt is "completely independent of Svanberg's" |
| How good is the design? | the bound of section 1.8, from 10 to 20 extra solves with p = 1 in every run | a mathematical statement about all designs; does not depend on the optimizer |
| Are mass, stiffness and stress of the part right? | closed body, new body-fitted mesh, two of CalculiX / Kratos / Elmer / scikit-fem, one refinement | nothing of the density method is left in this calculation |

- What stays common to all: the user's loads, supports and material, and the CAD part. A wrong load gives a perfectly
  verified wrong part. That is why the load-direction test (section 5.1) is part of the result.
- **Words in the window:** VERIFIED belongs to the numbers of the body. For the shape the window says "x % softer than a
  limit that no shape of this mass can beat", never "optimal". A help line adds that even perfect designs stay above
  it, 9 to 21 % in the printed comparison of section 1.8.
- **Why not a second optimizer in every run:** two correct optimizers give different shapes (7 % spread between methods
  and start fields, section 5; 1.3 % between four methods on one beam, section 9.1). A disagreement would say nothing
  about the user's part. The bound does, for 10 to 20 well-conditioned solves.

### 10.2 Benchmarks and pass limits, fixed now

| # | Benchmark | Reference | Pass limit | Reason for the limit |
|---|---|---|---|---|
| T1a | MBB 60 x 20 and 150 x 50, own code with the paper's rules and squares, sensitivity and density filter | 216.81, 219.52; 233.71, 235.73 | 0.1 % each | same algorithm, element and mesh: only rounding may differ; the bisection rule alone would show up with 0.92 % |
| T1b | only if triangles / tetrahedra become a design grid: the same beam with six-node triangles of the same size, PDE or weighted density filter | 233.71 / 235.73 | 5 % | printed: +2.0 to 2.5 % from mesh, +1.7 % from the PDE filter instead of the density filter at 60 x 20 |
| T2 | stored fields H1 to H4 evaluated again (own solver and Kratos or Elmer) | 218.80050830797; 87.28188645519; 75.96779833374; 243.02329813113 | 1e-6 relative | same field, same element, direct solver: rounding only |
| T3 | H1, H2, H3 optimized | the same values | ≤ 1.02 x reference; below 0.98 only if the field is shown to come out of the same filter | the authors' own rule; designs without the filter reached 0.659 x |
| T4 | top3d 30 x 10 x 2 and 12 x 6 x 8; long test: H9 | 964.087836; 4547.399297; 9.10595159274 | with the published rules 1e-5 and the same number of steps; with the program's own bisection and stop rule 1 %; H9 2 % | own small code met all printed digits (9.3); another correct bisection rule changes the first by 0.92 %; H9 as T3 |
| T5 | sheet p = 1, f = 0.125 / 0.25 / 0.50 / 0.75 | Φ = 42.11 / 44.95 / 51.88 / 61.52 | 1 %; own distance to the bound ≤ 0.5 %; every SIMP result above the bound | convex problem, one optimum; 1 % for the unknown stopping rule and the filter at the end; below the bound is impossible |
| T6 | truss 20 x 10 divisions | 7.0747; exact 7.024707829 | ± 0.0001; never below the exact value | linear program: the optimum value is unique |
| T7 | derivatives of compliance, volume, P-norm | central differences | 1e-5 relative | criterion of TOF3D, which reaches 8.8e-7 |
| T8 | L-bracket, h = 1: (a) scaled P-norm, P = 8 and 10; (b) rectifier method, β up to 16 | tables in 9.7 | both: largest relaxed stress ≤ 1.005 x 2.4; (a) volume fraction 0.228 to 0.386; (b) 0.228 to 0.281, and the elements that touch the inner corner point are empty (ρ̄ < 0.5) | 0.386 is the worst published P-norm value on this mesh; 0.281 the worst published rectifier value, 0.268, plus 5 % for details of the optimizer; 0.228 the best on any mesh, better than all published values points to an error; only (b) leaves the corner in the published pictures |
| T9 | Elmer's `TopoOpt` in the pack | 342.364262 (5 iterations), 233.711676 (145) | 1e-4 relative | same program, same input; only compiler and version differ |
| T9b | own loop against Elmer on the same 24 x 12 x 12 cubes (cantilever, f = 0.3, distance filter 2 h, no projection), both fields evaluated by a third solver | each other | 1 % in compliance; on tetrahedra (PDE filter) 3 % | same grid and filter: only the update rule may differ (T4); on tetrahedra 2 % (T3) more, because the filters differ in detail |
| T10 | two mirrored load cases, 60 x 60 squares | equal compliances | 1e-3 relative | exact symmetry; rounding grows over the iterations, so not tighter |
| T11 | ball from a density field on the design grid; then T9b's field | volume 4πR³/3; wished volume | volume 1 %; surface within 0.25 h of R; closed, one piece; two solvers within the program's static limits; compliance of the body between 0.80 and 1.10 x field | printed volume errors 0.03 to 1.6 %, the program controls the volume itself; bodies were 2 to 18 % stiffer than their fields; 10 % is PyTopo3D's goal |
| T12 | bar with axial load, L/h = 10 | V = 101.5 at 30° | 2 %, and the warning appears | beam theory leaves out the stiffening by the clamped end |
| T13 | wishes: pads, pull direction, symmetry, wall | exact geometry | pad faces 100 ± 1 % of the CAD faces; no line in the pull direction with more than two crossings and an undercut deeper than 0.5 h; volume of the difference to the mirror image ≤ 1 %; erosion by 0.45 b changes neither the number of pieces nor the load paths | yes / no properties; the tolerances are fractions of the element size, below which the surface position has no meaning |
| T14 | loads on the grid: force on a bore, pressure on a face inclined by 30° | exact force and moment (9.12) | 0.1 % | the shape functions reproduce 1 and x (6.4); only the triangles of the face are left as a source of error |

Rules for all: the limits are not changed after a run. A test that fails stays red and blocks the feature it belongs to
(T8: stress limit, T13: that wish, T11 and T14: the whole output).

One condition was corrected while this file was written, before any run of the new module: the empty inner corner of T8
was first asked of the scaled P-norm, too. The source's own pictures show a bar at the corner for that method on this
mesh (section 9.7), so the condition now stands with the rectifier method only.

### 10.3 What the user must give

| Input | Default | Remark |
|---|---|---|
| CAD part = design space | - | the largest shape allowed, not the finished part |
| Material: E, ν, density; yield or allowed stress | from the library | the stress only for the check of the body |
| Supports, loads, load cases with weights | - | at least one of each; weight 1 after scaling (section 1.7) |
| Goal | stiffest part at a given mass | later: lightest part below a stress limit |
| Mass to keep, in % or kg | 40 % | must exceed the pads |
| Kept regions | pads under all loads and supports, one wall thickness deep | faces plus depth; whole bodies in assemblies later |
| Empty regions | none | room for screws, tools |
| Smallest wall b | 3 cubes | in mm; sets filter radius and cube size |
| Symmetry planes; pull direction | none | checked on the body |
| Closed cavities allowed? | no | they cannot be cast or milled, and powder stays inside |
| How far the load may tilt | 30° | only for the warning |

### 10.4 What is refused, with the reason shown
- No support, or a part that can still move; no load.
- **Own weight, acceleration, rotation, thermal expansion:** the load would depend on the density. Known trouble:
  non-monotonous compliance and parasitic low-density regions (section 5, line 13).
- Pressure on faces that are not kept: the loaded face could vanish.
- Prescribed displacement as the only load: with it the stiffest part is the one with the *highest* reaction, minimizing
  Fᵀu would remove the part (my reasoning).
- Contact, plasticity, large deflection, shells, beams, laminates, several parts, vibration and buckling as goal.
- Wall b below 3 cubes, or a grid that does not fit into the free memory: the estimate is shown with the smallest wall
  that would fit.
- A part whose own walls are thinner than b, or a loaded face that is not found again on the grid (transferred area or
  moment off by more than 1 %).
- Mass below pads plus 5 % of the design space, or above 95 % (my choice: nothing is left to shape).
- A stress limit when the stress is governed by a sharp inner corner of a **kept** region or by a point load.
- After the run, no verified result if: not converged; more than 5 % grey; loads and supports not on one piece;
  forbidden cavities; undercut; surface not closed; the two solvers apart. The shape may be looked at; the numbers stay
  marked.

### 10.5 Licences of everything proposed

| Part | Licence | In the pack |
|---|---|---|
| Own optimizer, filter, bound, body extraction | GPL-3.0-or-later (the program) | new code from printed formulas; nothing copied from the MATLAB codes |
| scikit-fem, SciPy, NumPy, numba | BSD; HiGHS inside SciPy MIT (https://raw.githubusercontent.com/ERGO-Code/HiGHS/master/LICENSE.txt ) | yes |
| pyamg | MIT | yes |
| VTK / pyvista | BSD-3-Clause / MIT | yes |
| gmsh 4.15.2 | GPL-2.0-or-later | yes; do not move to 5.x without a decision (AGPL-3.0-or-later) |
| Elmer with `TopoOpt` | LGPL-2.1+ (module header) | yes |
| Kratos | BSD-4-Clause (as listed in THIRD_PARTY_NOTICES.md) | yes |
| NLopt | MIT with an LGPL-2.1+ part | yes, but unused so far; **THIRD_PARTY_NOTICES.md, line 113, names only MIT** |
| manifold3d (CAD faces back on the body) | Apache-2.0 | no, new package |
| PyTopo3D's multigrid as source of code, or the package as third check | MIT, notice to be kept | no |
| mmapy (only with the stress limit) | GPL-3.0-or-later | no, 1 small pure Python package |
| mmgpy (only if the STL way gives poor meshes) | MIT; Mmg LGPL-3.0-or-later | no, wheel 4.9 MB |
| Reference designs of T2, T3 | CC BY 4.0 | small extract with authors, link and licence next to the file |

Not proposed because of the licence: gmsh 5 and `tetgen` (AGPL-3.0, section 8.3), TopOpt in PETSc (no licence file),
pyMMAopt and pymeshfix (contradictory statements), the MATLAB originals (all rights reserved).

### 10.6 Open questions
1. **Time.** On tetrahedra it was measured with `pyamg` (section 6.3) and is too slow on one thread. The matrix-free
   solver on cubes was read, not run here. First measurement of the new module: 36,000 cubes, one thread; more than 2 s
   per step means that something is wrong (printed: 0.23 s).
2. Elmer's `TopoOpt` was only read and found in the installed build, not run. T9 is therefore the first thing to do.
3. Kratos' AMGCL with several threads could make tetrahedra usable as design grid. Not tried.
4. Booleans with `manifold3d`: how well does it take pads whose faces lie exactly in the CAD faces, and does gmsh still
   recognize the CAD faces on the resulting STL, so that loads and supports find them again? Not tried.
5. Which gives the better body mesh: STL through gmsh, or Mmg's level set?
6. Faceted STEP: writing works (section 7.3); how CAD programs like files of 10 to 50 MB was not tried.
7. Is the stress limit wanted at all, when the published answers scatter by a factor 1.8? Plain compliance plus the
   stress check on the body may be the more honest feature.
8. For minimum mass with a stiffness limit ("lightest part that bends less than 0.2 mm") OC still works, because it is
   one constraint: probably the more useful second goal (my reasoning).

---

## Appendix A: sources that could not be read
- Liu, Tovar 2014 (top3d paper); Le et al. 2010 (P-norm scaling, DOI 10.1007/s00158-009-0440-y); da Silva, Aage, Beck,
  Sigmund 2021 (DOI 10.1002/nme.6781); Sigmund, Petersson 1998; Sigmund 2022 (note on benchmarking, DOI
  10.1007/s00158-022-03427-2); Rojas-Labanda, Stolpe 2015 (225 problems on continuation); Gersborg, Andreasen 2011 (DOI
  10.1007/s00158-011-0632-0); Guest, Zhu 2012; Langelaar 2017 and 2019 (overhang): paywall, 403, 404 or no
  free copy found.
- Svanberg's lecture notes on MMA: link dead; his formulas were read in Duysinx et al. and in the code of `mmapy`.
- GNU's licence compatibility list: the site did not answer (three attempts on 2026-12-25).
- SOLIDWORKS help pages: only navigation text without scripts; the public blog was read instead.
- Mmg's tutorial pages: 404. gmsh's GitLab: bot check, not circumvented.
- Elmer Models Manual: no chapter on `TopoOpt`; its source code and test cases were read instead.

## Appendix B: own calculations
All of them ran on 2026-12-25 with at most 0.5 GB each, from own scripts written after the printed formulas. The scripts
were scratch and are not kept; the formulas in this file are complete.

| What | Size | Result | Section |
|---|---|---|---|
| 88-line beam and H1, optimality criteria | 60 x 20 squares, three filters | 216.814 / 233.715 / 218.803 after 106 / 144 / 127 steps, 16 s together | 9.1, 9.2 |
| the same beam, MMA and SiMPL | 60 x 20 | 233.49 after 60 steps; 233.62 after 110 steps, 130 solves; 4 s | 1.5, 1.6 |
| stored fields H1 to H4 | up to 10,000 squares | 6e-12 to 2e-11 relative | 9.2 |
| top3d, two grids | 600 and 576 cubes | 964.087835 and 4547.399297, 40 s | 9.3 |
| sheet with bound, p = 1 | 5,000 and 20,000 squares | distance 0.2 %, 16 s | 9.4 |
| bound for the beam | 60 x 20 | 164.07 against 164.41, 14 s | 1.8 |
| truss, linear program | 16,290 members | 7.0747, 8 s | 9.5 |
| P-norm derivative and L-bracket | 1,600 squares, 2 x 300 steps | 7e-9; volume fractions 0.3497 and 0.3366, 73 s | 2.1, 9.7 |
| field to closed surface | 2,000 cubes; ball in 4,096 cubes | volume met, closed, one piece | 7.2, 9.10 |
| faceted STEP | 240 to 2,448 triangles | one solid, same volume | 7.3 |
| linear against quadratic tetrahedra | 192 to 24,000 elements | table in 6.1 | 6.1 |
| time of one step | 3,000 and 12,288 quadratic tetrahedra | table in 6.3 | 6.3 |
| bending of a bar of cubes | 1 to 36 cubes | 54 to 1.5 % too stiff | 6.4 |

- **Not run:** the 150 x 50 beam, the optimization of H2, H3 and H9, T8 at h = 1, the rectifier method, projection and
  the robust formulation, any optimization on tetrahedra, matrix-free multigrid, booleans, Elmer, Kratos, CalculiX.
- Everything else marked (my calc) is arithmetic on printed numbers and stands with its formula where it is used.
