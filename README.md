# EWRC2L-single-massive-fermion

Two-loop on-shell electroweak and mixed O(αα_s) renormalization constants (RCs) of the Standard Model with the top quark as the only massive fermion, accompanying

> L. Chen, X. Chen, A. Freitas, H.-Y. Han, Z. Li, Y.-Q. Ma, A. Tan, *Electroweak Renormalization to Two Loops*.

The RCs are given as formulas in scalar one- and two-loop integrals (reduction as in hep-ph/9310358, integrals in the notation of TVID 2, arXiv:1908.09887; section 4 of the paper), together with the integral values at a benchmark point and the RCs obtained from them.

## Run

```
WolframKernel -script evaluate_RCs.wl
```

or open `evaluate_RCs.wl` in Mathematica and choose *Evaluation → Evaluate Notebook* (about 10 s; tested with Mathematica 14.0). The script evaluates all formulas at the benchmark point, compares the result with the stored values (`rcComparison`) and prints an example. Afterwards the kernel holds

| Variable | Content | File |
|---|---|---|
| `rcExpressions` | RC formulas | `rcs/analytic.wl` |
| `rcValues` | formulas evaluated at the benchmark point | – |
| `rcReference` | stored values of `rcValues`, for validation | `rcs/reference.wl` |
| `masterIntegralDefinitions[f]` | momentum-space definition of an integral `f` | `master-integrals/definitions.wl` |
| `masterIntegralValues` | Laurent series of the 694 integrals at the benchmark point | `master-integrals/values.wl` |
| `benchmarkPoint` | benchmark point | `inputs/point.wl` |

## Contents

`rcExpressions`, `rcValues` and `rcReference` have the same keys: order, RC, sector, e.g. `rcValues["TwoLoop"]["dZe2"]["2f"]` (`"MixedEWQCD"` and `"SubloopExpressions"` have no sector level; one-loop fermion keys are strings such as `"dZfL1[3,3,3]"`). A value is the RC as a Laurent series in `eps` (D = 4 − 2ε), including couplings and loop factors: one-loop RCs through ε², two-loop and mixed RCs through ε⁰.

| Order | Sectors | RCs |
|---|---|---|
| `"OneLoop"` | `"bos"`, `"ferm"`: without, with a closed fermion loop | `dMWsq1 dMZsq1 dMHsq1 dSW1 dCW1 dZe1 dTad1 dZW1 dZZZ1 dZAA1 dZAZ1 dZZA1 dZH1 dZG01 dZGp1 dMf1[3,3] dZfL1[i,g,g] dZfR1[i,g,g]` |
| `"TwoLoop"` | `"2b"`, `"fb"`, `"2f"`: zero, one, two closed fermion loops | `dMW2 dMZ2 dMH2 dSW2 dZe2 dZZZ2 dZZA2 dZH2 dZll2 dZlr2` (all sectors); `dZAZ2` (`"fb"`, `"2f"`); `dMt2 dZtL2 dZtR2` (`"2b"`, `"fb"`); `dZW2` (`"2f"`) |
| `"MixedEWQCD"` | – | `dMW2 dMZ2 dMH2 dSW2 dZe2 dZW2 dZZZ2 dZAZ2 dMt2` |
| `"SubloopExpressions"` | – | `SubstRec[dMf1[3,3], qcd]`: one-loop QCD top-mass counterterm, inserted in the mixed RCs |

Sectors not listed are not included; the `"2f"` sectors of `dMt2`, `dZtL2`, `dZtR2` vanish.

* `dMWsq1`, `dMW2`, … : mass-squared counterterms δM²; `dMf1[3,3]`, `dMt2`: top-mass counterterm δm_t; `dTad1`: tadpole counterterm (GeV³).
* `dSW1`, `dCW1`, `dSW2`: absolute counterterms δs_W, δc_W; `dZe1`, `dZe2`: charge; `dZW1`, `dZZZ1`, `dZAA1`, `dZAZ1`, `dZZA1`, `dZH1`, `dZG01`, `dZGp1`: field constants of W, Z, photon, photon–Z mixing, H, G⁰, G^±.
* `dZfL1[i,g,g]`, `dZfR1[i,g,g]`: left- and right-handed field constants of the fermion of type i (1 neutrino, 2 charged lepton, 3 up-type quark, 4 down-type quark) and generation g; `[i,2,2]` applies to every massless fermion except the b quark (including τ and ν_τ), `[4,3,3]` is the b quark, `[3,3,3]` the top quark. `dZll2`, `dZlr2`: those of a massless charged lepton; `dZtL2`, `dZtR2`: those of the top quark.
* Two-loop sectors count an inserted one-loop RC with its fermion loops, and Δα as a fermion loop. Mixed RCs keep the factor C_F g_s² N_c (C_F g_s² for `dMt2`); `mixedQCDRules` in `evaluate_RCs.wl` (C_F = 4/3, N_c = 3, g_s² = 4πα_s) gives α_s.
* In the formulas, `SubstRec[RC, sector]` is a one-loop RC inserted into a two-loop formula.

## Other parameter points

`EvaluateRCs[rcExpressions, <|"Point" -> point, "Integrals" -> values|>]` (in `kernel/RCFunctions.wl`) evaluates all formulas at a point given in exact numbers. The Re and Im of the integrals in the formulas correspond to the absorptive parts present for m_b = 0 and M_W < M_Z < M_H < 2M_W < m_t, as for the Standard-Model masses; other points return a `Failure`. `RequiredIntegrals[rcExpressions, point]` lists the integrals needed there (694 at the benchmark point), with exact squared masses as arguments. Supply their Laurent series in ε, for example from TVID, in the format of `master-integrals/values.wl`: one-loop integrals through ε², two-loop integrals through ε⁰ (the vacuum integrals `T3[0, MT^2, 0]` and `T3[MT^2, 0, 0]` through ε¹). An entry with a missing or malformed integral, or with a result that is not real, is returned as `Missing[reason, item]`.

## Conventions

* On-shell scheme of section 2 of the paper in the 't Hooft–Feynman gauge; tadpoles in the parameter-renormalized tadpole scheme (PRTS, appendix A). M_W², M_Z², M_H² are the real parts of the complex poles s_p = M² − iMΓ (section 2.3), m_t is the real part of the complex pole μ_t = m_t − iΓ_t/2 (section 2.4), c_W = M_W/M_Z. Neutrinos and the light quarks and leptons are massless; no quark mixing.
* Self-energies follow D(s) = 1/(s − M² + Σ(s)), so δM² = Re Σ(M²) + … and δZ = −Re Σ′(M²) + … .
* Charge: Thomson limit, α(0); the light-fermion vacuum polarization at zero momentum is replaced by Re Π_light(M_Z²) + Δα(M_Z²) (section 3.1; counterterms in appendix B).
* Unstable fields, prescription (II) of sections 2.3 and 2.4: Re R_p = 1 for H, W and Z (for the Z with the photon–Z mixing of Σ^eff), Re R_L = Re R_R = 1 for the top quark.
* Each loop has the measure μ^{2ε} d^Dq/(iπ^{D/2}) with μ = 1 GeV. For the measure μ^{2ε} d^Dq/(2π)^D, multiply every L-loop integral by (4π)^{Lε} (μ² → 4πμ²); Δα(M_Z²) is not rescaled.

## Benchmark point

M_W = 80.358, M_Z = 91.1535, M_H = 125.1, m_t = 173.2, m_b = 0 (GeV), μ = 1 GeV, α(0) = 1/137.037, Δα(M_Z²) = 0.059. The integral values run through ε² (one loop) and ε¹ (two loops). `rcReference` holds the RCs obtained there from the formulas and these integral values (at most 20 significant digits); they serve to check one's own evaluation.

## Citation

Please cite the paper above when using these data.
