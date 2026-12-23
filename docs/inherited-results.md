# Inherited results and independent derivations

This note explains the label *inherited* used in the manuscript (version 1.0.3) and lists, for each inherited result, whether it was
taken from the literature from the outset or derived inside this programme before its prior source was identified.

## What "inherited" means

The manuscript sorts every statement into classes (Introduction, §I.1.2):

- **fixed by the algebra**: an identity or theorem proved from explicitly stated hypotheses;
- **constructed**: exhibited in the algebra, without anything selecting it among alternatives;
- **obstructed**: impossible under hypotheses that are stated as part of the result;
- **open**: neither established nor refuted.

Three further labels say where a statement comes from:

- **inherited**: a known result of the literature, used with its hypotheses;
- **restated**: a result proved earlier in this programme and re-verified;
- **interpretive**: a physical reading of a fixed statement, which the mathematics does not decide.

*Inherited* is a statement about provenance, not about quality or correctness. It says that the result exists in the literature, so this
work does not claim it as new. It does **not** say that the result was copied. Many inherited results were derived here from the
programme's own starting points and only later recognised as known. Those cases are listed in Part 2.

**Derived independently** means, in this note: obtained within this programme by its own derivation or computation in the real
realisation of Cl(3,3) and Cl(3n,3n), without using the prior source, which was identified afterwards by a literature audit or an external
review and recorded in `docs/errata.md`. It is not a priority claim. The work was carried out with AI assistance (Chapter 15), so
"within this programme" covers the author and the tools together; the record does not show what the author had read beforehand.

## Part 1. The author's starting points

These are the hypotheses from which the programme began (Introduction, §§I.1 and I.2, "Historical motivation"). They are proposals,
not results.

| Starting point | Status | Related prior work found later |
|---|---|---|
| A six-dimensional space of signature (3,3), with three directions read as temporal and paired with three spatial ones | adopted prototype (axiom) | Two-time physics in signature (d,2) (Bars et al.); three-dimensional time (quant-ph/0510010); a split-signature six-dimensional Dirac model with local selection of a time direction (Dartora and Cabrera 2010); an SO(3,3) BF theory (arXiv:2602.19151); electromagnetic fields and charges from symmetry in a 3+3 spacetime (Carroll, arXiv:math-ph/0404033, 2004); Cl(3,3) with time a three-vector (Oliveira, Authorea preprint, 2026). The overlap is in the setting more than in the results (Chapter 14). |
| The electric and magnetic field components assigned to the octants of three commuting pole operators | constructed interpretation | none recorded |
| The rest-energy hypothesis: E = mc² read as a symmetric part c² and a symmetry-breaking part m arising through the Yang–Mills b-field | interpretive; tested in Chapters 3–5 and 9, no mass derived | E = mc² itself is inherited |
| The b-field between two or more manifolds as the mechanism of an energy cascade along Cl(3,3), Cl(6,6), … | hypothesis; tested in Chapters 5 and 9 | none recorded |

## Part 2. Results derived in the programme whose prior source was identified afterwards

Each row was first presented in the manuscript as derived here (in several cases as new). A later audit or review identified the prior
source, and the errata item records the reattribution. The derivation in this work stands as an independent derivation; the result is
inherited.

| Result (manuscript) | Prior source | Errata item | What remains specific to this work |
|---|---|---|---|
| Casimir identity C_cop + C_Δ = ½n(n+2), the constant 3n(n+4)/4 and the general form nd(d+n−2)/8 (Thms 5.11, 5.68(iii)) | Neergård, *J. Math. Phys.* 60 (2019) 081705, eq. (73) | 33 | The Clifford-algebra proof, an independent derivation in the real realisation (stated in Chapter 14). The claim that 3n(n+4)/4 is new was withdrawn. |
| The reductive dual pair of the copy and diagonal algebras (Cor. 5.12) | Howe, *Trans. AMS* 313 (1989) | 152 | Its explicit realisation and joint spectrum in Cl(9,9) |
| A complex structure anti-isometric for η forces neutral signature; its complex-orthogonal centraliser (Thms 4.8, 4.34) | Norden (anti-Hermitian) geometry, e.g. Borowiec, Francaviglia and Volovich, *Differential Geom. Appl.* 12 (2000) 281 | 31 | Its use as the binding root G of the interior dynamics and as the Hodge star of the field-strength reading |
| The local invariant u₀ = ½\|z·z\| of a field point with its rest-energy and inertia reading, energy-flow velocity, standing waves (§3.9) | Kaiser, *J. Phys. A* 44 (2011) 345206 | 21, 143 | The reading inside the (3,3) arena |
| The conserved total momentum J_s of the rotor closure (after Thm 4.53) | Holm, Marsden and Ratiu (1998), momentum map of semidirect-product mechanics | 172 | Its computation for this closure ("new" became "computed here") |
| The density law f(t) = 2t of the rest-energy fraction of a Gaussian field (Prop. 10.3) | Życzkowski and Sommers, *J. Phys. A* 34 (2001) 7111, eq. (4.5), real Wishart eigenvalue law | 106 | The electromagnetic reading |
| A universal evolution parameter τ_U (§12.6), first presented as an original proposal | Horwitz and Piron (1973); Horwitz, *Entropy* 22 (2020) 804 | 118, 167 | Its relation to the clock reduction of this framework, and the requirements listed |
| One chiral Pati–Salam family with a right-handed neutrino on a 64-dimensional real block (Thm 6.10, Cor. 6.12) | Krasnov, *Nucl. Phys. B* 936 (2018) 36 (SO(7,7)); the spectral Pati–Salam model of Chamseddine, Connes and van Suijlekom (2013, 2015); Maraner (2004); Nesti and Percacci (2010) | 166 and Chapter 14 | The projector P\* built from three commuting involutions in Cl(9,9), its 23-dimensional effective algebra, the 272 mass kernels with the complex structure JMΓ, and the comparison of Chapter 14 |
| A time–time bivector as the imaginary unit, or as the charge, of relativistic field equations (Remark 2.18; the selection is Thm 2.17) | Carroll, arXiv:math-ph/0404033 (2004); Arcodía and Bellini, *Eur. Phys. J. C* 79 (2019) 796 | 194 | The selection of the imaginary unit by the joint commutant under the stated commutation requirements (Thm 2.17) and the identification with ordinary complex Dirac theory (Thm 2.19) |
| The pair invariant M_pair (Thm 5.57(ii),(iv)) | possibly Kaiser (2011) and Thompson (1979); priority not established | 183 and the related-work list | Undecided |

## Part 3. Standard results used from the outset

These were known and cited from the start; the manuscript uses them with their hypotheses. Where the manuscript also re-derives or
recomputes one inside the realisation, the last column says so.

| Result | Source (as cited in the manuscript) | Re-derived or recomputed here |
|---|---|---|
| Classification of real Clifford algebras, Cl(3,3) ≅ M₈(ℝ), the graded tensor-product identity behind the tower | Lawson–Michelsohn, Lounesto, Porteous | realised explicitly by signed-permutation matrices |
| The Chevalley realisation and the Dirac–Kähler construction | classical | used |
| Real form of Dirac theory | Hestenes (1967) | yes: Thm 2.19 proves that the real Maxwell–Dirac system on Cl(3,3) is ordinary complex Maxwell–Dirac theory |
| Maxwell's equations, their duality rotations, the Lagrange and Rainich identities of the field energy | textbook | yes, in the field-strength reading (Chapter 3) |
| Λ²ℝ^{1,3} ≅ ℂ³ with the Hodge star; the Riemann–Silberstein vector | classical | yes: Thm 3.3 |
| Schur's lemma; Roth's theorem | classical | used |
| Pati–Salam and SO(10) matter content, its anomaly freedom, and the count 2 dim_ℂ Sym²(ℂ¹⁶) = 272 | Pati and Salam (1974); Witten (1982) | yes: the anomaly coefficients (Prop. 6.14) and the 272 kernels (Thm 7.17) are computed in the realisation |
| Kaluza–Klein reduction, O'Neill's formulas, Lanczos's identity, the Holst action | classical | used in Chapters 11–12 |
| Reparametrisation invariance of a worldline | classical | used in Chapter 12 |

## Part 4. What is not inherited

The manuscript's own classification (Chapter 14, "What is inherited and what is new") lists as constructed, fixed or obstructed, relative to
the sources read and without a priority claim:

- the tower Cl(3n,3n) as a common setting for these structures;
- the chiral projector P\* from three commuting involutions;
- the field-strength reading with G as the Hodge star, and the duality phase of the curvature as a Barbero–Immirzi angle;
- the interior dynamics, its closure within the stated ansatz, and its rigid-body realisation;
- the worldline gauge symmetry for a test worldline;
- the selection of the imaginary unit under the stated commutation requirements (given the chosen four-plane); the use of a temporal
  bivector as the complex unit is prior art (Carroll 2004; Arcodía and Bellini 2019), the selection is what is fixed here;
- the internal centralisers along the tower;
- the 272-dimensional kernel space with its complex structure;
- the obstructions: no Lorentz-equivariant intertwiner between the two readings; hypercharge not fixed by anomaly cancellation in the class
  of three involutions; no colour on the axial members of the five-projector family; the normal U(1) is not the photon; no clean causal
  type selection by an unconstrained adjoint scalar (Chapter 12).

Any novelty in this list rests on a targeted search, not on a survey of the literature.
