# Research status (version 1.0.3)

**Status: preprint.** Version 1.0.3, prepared 22 December 2026 (DOI [10.5281/zenodo.25557942](https://doi.org/10.5281/zenodo.25557942)), corrects version 1.0.2 (DOI [10.5281/zenodo.24233257](https://doi.org/10.5281/zenodo.24233257)). Earlier versions: 1.0.1 (DOI [10.5281/zenodo.24087606](https://doi.org/10.5281/zenodo.24087606)) and 1.0.0 (DOI [10.5281/zenodo.23900465](https://doi.org/10.5281/zenodo.23900465)). The corrections are listed in [`errata.md`](errata.md) and [`../release/README.md`](../release/README.md). This is a mathematical research
manuscript; it is **not** a completed unified physical theory, and it claims no experimental confirmation.

## What the manuscript establishes (mathematically)

- At one constituent, the joint commutant of the interior Lorentz algebra and the internal bivectors fixes the imaginary unit up to sign,
  and real Dirac theory on Cl(3,3) is ordinary complex Dirac theory; charge conjugation is the surplus plane (Chapter 2).
- One vector of R^{3,3} has two readings, a displacement and an electromagnetic field strength with the binding root G as Hodge star;
  they share the metric and the Clifford action (Chapter 3).
- At three constituents an axial projector of rank 64 carries one chiral Pati–Salam family with a right-handed neutrino; the electric
  charge is identified among its compact generators at selected vacua (Chapters 6–8).
- Curvature identities of the split frame reproduce the Einstein tensor of a given metric; the selector, light-cone and constraint
  algebras are computed exactly (Chapters 11–12).
- A list of proved obstructions: see [`known-obstructions.md`](known-obstructions.md).

## Evidence classes

Every labelled statement of the manuscript is mapped to its evidence in `verification/THEOREM_CODE.tsv` (described in Appendix D).

| class | meaning | count (471 labelled statements) |
|---|---|---|
| exact | at least one exact check (integer, rational or symbolic arithmetic, exact modular ranks, blade parity) | 305 |
| exact + numerical | exact and floating-point checks | 46 |
| numerical | floating-point checks only (stated tolerances, spectral gaps, sampled inputs, minimisations) | 27 |
| proof in text | a written proof, no check | 77 |
| argument in text | an argument given where the statement is made, no check | 13 |
| inherited | a result of the literature, used with its hypotheses | 2 |
| conjecture | stated as a conjecture | 1 |

The verification suite has 74 scripts and 1473 checks (1290 exact, 183 numerical); all pass in `reproducibility/selected-results/v1.0.3/`.
A passing check certifies the coded assertion, and a statement only to the extent that the assertion is the statement. Numerical checks
do not prove what they test.

Partial evidence that remains: the electroweak-stage statements of Chapter 7 (Propositions 7.22, 7.35, 7.38, 7.43 and the structural part
of Theorem 7.44) are recomputed numerically, not certified exactly (the isomorphism ι of Proposition 7.22 with its spectral identity, and
the constant 3/8 of Theorem 7.23(ii), are certified exactly by a13, and the second variation on the whole kernel space with the
blocks of Table 7.5 by a14); the one-loop formula of Proposition 7.21 is inherited; Example 7.15 has no check.

## Conjectures

- Global minimality of the selected vacuum below the crossing value x_* (Proposition 7.33 records the numerical searches that support it).
- A transmuted binding length (Conjecture 9.17 [bf:transmute]).

## Unresolved physical questions

- No gravitational dynamics, matter coupling or low-energy limit is derived; the gravitational action is adopted (Chapter 11).
- The photon is identified only under an adopted potential; the W/Z/photon mass splitting is not obtained (Chapter 8).
- The chiral projector P_* and the clock reduction are chosen, not derived.
- Causality is algebraic; constraint closure is shown for a test worldline only; no interacting multi-time theory and no local clock
  symmetry are constructed; a universal evolution parameter, prior art in the theory of Horwitz and Piron, is an open hypothesis in this
  arena (Chapter 12).
- An axion-like direction remains at the generic electroweak vacuum (Theorem 7.42); it is excluded experimentally only if its couplings
  are the standard Peccei–Quinn–Weinberg–Wilczek ones, which are not derived, and the explicit breaking it would then require is open.
- The radial time on the temporal triple (Section 12.7) is exploratory: it gives a light cone and a locked dynamics on the stated model,
  not a derived time.
- Quantisation of the field-strength reading is not addressed.
- The open problems of Section 16.3 and the hypotheses listed in [`mathematical-assumptions.md`](mathematical-assumptions.md).

## AI assistance

The manuscript and its verification package were prepared with substantial assistance from AI systems, under the author's direction.
Chapter 15 describes how: which steps were assisted, how claims were classified, how the executable checks were written and run, and
what a passing check does and does not show. All results are the author's responsibility.
