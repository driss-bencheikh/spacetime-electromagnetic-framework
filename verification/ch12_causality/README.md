# Chapter 12 checks — Three Temporal Directions and Causal Reduction

```bash
python3 verification/ch12_causality/c1_selector_types.py
```

```bash
python3 verification/ch12_causality/c2_dynamics_brackets.py
```

| script | checks | runtime | content |
|---|---|---|---|
| `c1_selector_types.py` | c1-1 … c1-12 | ~40 s | thm:selector; the pairing ω_S; thm:cone; thm:selector3 (512×512, exact; random spinors of S⁺, product-state currents); prop:types; thm:degree; thm:flat; prop:kineticB; prop:positivealt; the null centraliser of thm:selector (iii) (c1-12, v1.0.1) |
| `c2_dynamics_brackets.py` | c2-1 … c2-9 | ~10 s | prop:toy; prop:orient; ex:tachyons and the mode content of the constraints; prop:constraints and thm:wlgauge (brackets, Jacobi, weak preservation, gauge invariance); prop:wltau, with the mass shell derived by varying the lapse (v1.0.1); prop:isometryonly |
| `rt1_radial_reduction.py` | rt1-1, rt1-2 | ~30 s | §12.7: prop:radial-reduction, prop:radial-light-cone(i) |
| `rt2_spherical_means.py` | rt2-1 … rt2-6 | ~5 s | prop:radial-light-cone, prop:radial-modes (Asgeirsson's mean-value equality; numerical) |
| `rt3_isotropic_spinors.py` | rt3-1 … rt3-7 | ~5 s | prop:radial-no-cone, prop:radial-spinor-n1 |
| `rt4_null_directions.py` | rt4-1, rt4-2 | <1 s | principal null directions and the reflection X → −X (numerical) |
| `rt5_locking.py` | rt5-1 … rt5-26 | ~2 s | thm:radial-locking on one constituent and on the tower at n = 3 |
| `rt6_locked_dynamics.py` | rt6-1 … rt6-13 | ~2 s | thm:radial-dynamics: the locked left-handed sector in the turning block P_*(t) |
| `rt7_chapter4_remarks.py` | rt7-1 … rt7-6 | <1 s | the Chapter 4 remarks that follow from §12.7, rem:G-not-isotropic |

The radial-time scripts rt1–rt7 (version 1.0.2) share `radial_tower.py`; 12 of their 62 checks are numerical.

Uses `verification/common/clifford8.py`. Exact symbolic or integer arithmetic, except the random-spinor samples of c1-4 and c1-5
(numerical, seed printed). Claim-level manifest: `CLAIMS.tsv`. The checks establish algebraic and kinematic statements and the bracket
algebra of a test worldline; they do not establish a causal, stable or consistently interacting theory.
