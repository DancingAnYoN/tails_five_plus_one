# Consistency of `EINSTEIN_KELIN_GORDON_SYSTEM-4.pdf` with the 5+1 simulation

Reference: *Wonders of Self-Gravitating Scalar Fields* (P. Rykała, 12.11.2026), equation
numbers as in the PDF. Code: `src/` on this branch. All checks below are symbolic
(SymPy) unless stated; reproduce with `python3 scripts/check_pdf_equations.py`
(every residual prints `0`).

## Verdict

**Every equation the code implements agrees with the PDF, with no sign, factor or
convention differences.** The coupling constant maps as `κ₆ = 8πG₆`, so
`κ₆/4 = 2πG₆`, `κ₆/8 = πG₆`, `κ₆/12 = 2πG₆/3`. The PDF's own chain of reductions
(general ADM → spherical → MMIEF general D → D = 6) is also internally consistent.
The PDF's open item "Derivation TBD" for the horizon-locking law (60)/(95) is now
derived and confirmed (see below).

## Conventions

| Item | PDF | Code | Status |
|---|---|---|---|
| Spacetime dim. | D = 6, sphere S⁴, `D−2 = 4` | `Types.jl:5-6` (`D_SPACIAL=5`, `SPHERE_DIM=4`) | ✅ |
| Extrinsic curvature sign | `K_ij = −½ L_n γ_ij` (3), MTW | implied by `∂_t J = −αJB + β` (39) used in `lapse_shift` | ✅ |
| Variables | `A=K^r_r, B=K^θ_θ, Φ=∂_rφ, Π=(a/α)(∂_tφ−β∂_rφ)` (72),(74) | `IA=a, IB=B, IPHI=Φ, IPI=Π, IFIELD=φ` (`Types.jl:32`) | ✅ (A is not stored, see (120)) |
| Coupling | `κ_D = 8πG_D` (4) | `G6` in `Config`, factors `2πG6`, `πG6`, `2πG6/3` | ✅ |
| Gauge | `J=r+f(t)`, `α=a(1−β)` (113) | `J=r+f` (`Evolution.jl:73`), `alpha=a*(1-beta)` (`Geometry.jl:28`) | ✅ |
| Horizon coordinate | `r = r_h` | grid starts at `r[1]=rh0` (`Grid.jl:27`), `J_h = rh0+f` (`Geometry.jl:22`) | ✅ |

## Equation-by-equation

| PDF eq. | Content | Code | Status |
|---|---|---|---|
| (116) | `β = (∂_t f + Q)/(1+Q)`, `Q = aJB` | `Geometry.jl:25-27`, `Evolution.jl:80-82`, `Evolution.jl:163-164`, `BoundaryConditions.jl:14-16` | ✅ identical |
| (117) | `α = a(1−∂_t f)/(1+Q)` | `Geometry.jl:28` uses `α=a(1−β)` (equivalent); `α>0 ⇔ ∂_t f<1` checked at `Evolution.jl:71,187` | ✅ |
| (118) | Hamiltonian constraint `∂_r a = −3(a³−a)/(2J) − (a³J/2)B(2A+3B) + (κ₆aJ/8)(Π²+Φ²)` | residual `Constraints.jl:15`; used in integrated (Misner–Sharp) form `Constraints.jl:19-26`, `32-64` | ✅ residual ≡ `∂_r a − RHS(118)`; `mass_rhs` ≡ `dμ/dJ` obtained from (118)+(119) |
| (119) | Momentum constraint `∂_r B = (A−B)/J + (κ₆/4a)ΠΦ` | `InitialData.jl:31` | ✅ |
| (120) | `A = B + J∂_r B − (κ₆J/4a)ΠΦ` | `Constraints.jl:6-11` (`reconstruct_A!`) | ✅ (A is reconstructed, never evolved) |
| (121) | `∂_t a = −a²(1−β)A + ∂_r(aβ)` | `EinsteinEquations.jl:8` | ✅ |
| (122) | `∂_t A` evolution | not used (A from (120)) | — n/a; (86) itself verified against (32) |
| (123) | `∂_t B = β∂_rB + a(1−β)B(A+4B) + 3(1−β)(a−1/a)/J² + ∂_rβ/(aJ)` | `EinsteinEquations.jl:9-10` | ✅ term by term |
| (124) | `∂_t φ = βΦ + (1−β)Π` | `Evolution.jl:85`, `ScalarField.jl:31` | ✅ |
| (125) | `∂_t Φ = ∂_r[βΦ + (1−β)Π]` | `Evolution.jl:85,90`, `ScalarField.jl:29` | ✅ |
| (126)/(127) | `∂_t(J⁴Π) = ∂_r[J⁴(βΠ+(1−β)Φ)]` | `Evolution.jl:86,91`, `ScalarField.jl:30`: `∂_tΠ = ∂_r[J⁴F]/J⁴ − 4ḟΠ/J` | ✅ exact expansion of (126) with `∂_tJ = ḟ`; equals (127) after using (115) |
| (128)-(129) | MOTS `Q = aJB = 1` | pre-projection residual `Evolution.jl:129`, `Diagnostics.jl:34` | ✅ |
| (131) | `∂_t f = (κ₆J²/12a²)(Π+Φ)²|_{r_h}` | `Geometry.jl:39-45` (`(2πG6/3)(J/a)²(Φ+Π)²` at index 1) | ✅ |
| Misner–Sharp (5.3.6, empty in PDF) | — | `μ = (J³/2)(1 − 1/a² + J²B²)` (`Geometry.jl:34`), `M = 4πμ/(3G6)` (`Geometry.jl:36`) | ✅ consistent with `∇J·∇J = 1/a² − J²B²` and `Ω₄ = 8π²/3`; `μ_h = J_h³/2` at `Q=1` |

Background (`Geometry.jl:9-20`): the Tangherlini fields `a=√(1+q)`, `B=q/(Ja)`,
`A=−3q(1+q/2)/(Ja³)`, `β=q/(1+q)`, `q=(r_h/J)³` satisfy (118), (119), `∂_t a = 0`
(121) and `∂_t B = 0` (123) exactly with `ḟ=0`, and `schwarzschild_Bprime` is
exactly `dB/dJ`.

## Derivation directly from the metric

`scripts/derive_from_metric.py` starts only from the metric ansatz (26)/(71),
`ds² = −α²dt² + a²(dr+βdt)² + J²dΩ²_{D−2}` written with explicit angles on S^{D−2},
computes Christoffels and the Ricci tensor, and imposes the field equations
`R_μν = κ ∂_μφ ∂_νφ` (trace-reversed `G = κT` for a massless scalar) and `□φ = 0`.
The only other inputs are the definitions `K_ij = −½ L_n γ_ij`, `A = K^r_r`, `B = K^θ_θ`,
`Φ = ∂_rφ`, `Π = (a/α)(∂_tφ − β∂_rφ)`. Second time derivatives are eliminated with the
`rr` and `θθ` components, the constraints are the `nn` and `nr` projections of `G − κT`.

Result, explicitly for **D = 4, 5 and 6** (all residuals identically 0):

* general gauge: (29) = 2(G_nn − κT_nn), (30) = (G_nr − κT_nr)/(D−2), (31), (32), (33), (34);
* MMIEF gauge (α = a(1−β), J = r + f(t) substituted into the metric itself):
  (78), (80), (81), (82), (83), (85), (86), (87), (88), (89), (90), (91).

Since the D = 6 equations used by the code are these with D = 6, and the horizon-locking
law follows from (82), (83), (85), (87), every equation in the simulation follows directly
from the metric.

## Checks of the PDF's internal derivations

* (29) = `R + K² − K_ijK^ij − 2κρ` for `a²dr² + J²dΩ²_{D−2}` with `ρ = (Π²+Φ²)/(2a²)`;
  (30) from (20) with `j_r = −PΦ`; matter term in (9) reduces to `κΦ_iΦ_j` in (22). ✅
* (82) from (29) with `∂_rJ = 1`. ✅
* (85), (86), (87) from (31), (32), (33) with `α = a(1−β)`, `∂_rJ = 1` (SymPy, general D). ✅
* (91) from (90) using (78), for D = 4, 5, 6, 7. ✅
* D=4 specialisations (101)-(111) and D=6 specialisations (115)-(131) follow from the general-D equations. ✅

### Horizon-locking law (fills "Derivation TBD" under (60))

At `r = r_h` set `Q = 1`, so `β = (1+ḟ)/2`, `1−β = (1−ḟ)/2`,
`∂_rβ = (1−ḟ)∂_rQ/4`, `∂_rQ = J B∂_ra + aB + aJ∂_rB`. Insert (85) and (87) into
`∂_tQ = JB ∂_ta + aB ḟ + aJ ∂_tB`, then eliminate `∂_ra` with (82) and `∂_rB`
with (83). `A` cancels identically and

```
∂_t Q |_{r_h} = κ_D J (Π+Φ)² / (2(D−2))  −  (D−3) a² ḟ / (2J)
```

so `∂_tQ|_{r_h} = 0` gives exactly (95): `ḟ = κ_D J²(Π+Φ)² / ((D−2)(D−3)a²)`.

## Things in the code that are *not* in the PDF (not mismatches)

These are numerical/modelling choices with no counterpart in the notes; worth
documenting there if the notes are meant to describe the code fully.

1. **Constrained evolution.** `a` is evolved with (121) inside RK stages but is
   overwritten after every stage by integrating the Misner–Sharp mass outward from
   `μ_h = J_h³/2` (`Constraints.jl:32-64`, called from `Integrators.jl:59,66,73,82`).
   This assumes `Q = 1` exactly at the first grid point.
2. **Vacuum well-balancing.** The discrete RHS of the exact Tangherlini background at
   `f=0` is subtracted from `∂_t a`, `∂_t B` (`Evolution.jl:46-57,102-106`). It is not
   updated as `f` changes.
3. **Outer boundary.** Approximate outgoing conditions for `a, B, Φ, Π`
   (`BoundaryConditions.jl:10-37`) are heuristic and not constraint preserving.
4. **Initial data.** Ingoing-wave ansatz `Π = Φ + 2(1+aJB)φ/J` and vacuum-shaped `A(μ,J)`
   (`InitialData.jl:12-33`), with `μ, B` integrated from (118)-(119).
5. **Kreiss–Oliger dissipation** (`FiniteDifferences.jl:51-59`, `Evolution.jl:97`).

## Minor issues in the PDF itself

* Before (116): the sentence "The angular metric evolution equation gives" is
  repeated; the second should read "Combining with the null slicing condition gives".
* (6) writes `⁽ᵈ⁾R`, (19)/(22) write `⁽ᴰ⁻¹⁾R` for the same object (fine since d = D−1, just notation).
* Empty sections: 1.3, 4.2.3 (momentum constraint derivation), and the three Misner–Sharp
  subsections 5.1.6, 5.2.5, 5.3.6. The code's Misner–Sharp definition above could fill 5.3.6.
