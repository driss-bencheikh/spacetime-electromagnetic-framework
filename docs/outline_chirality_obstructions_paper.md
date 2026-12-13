# Outline: chirality obstructions paper

**Status:** planning draft, 13 December 2026
**Sources:** Part I ch. 6 (`manuscript/chapters/06_chiral_matter.tex`), Part II ch. 8 (`08_every_rung.tex`),
Part III ch. 9 (`09_gravity.tex`, Thm "Tetrad generators"), ch. 11 (`11_parent.tex`, Thm "Nesting"), ch. 12 (`12_beyond.tex`).

---

## 0. Working title (pick one)

1. **Where chirality can come from in the Lorentz commutant of Cl(3n,3n)**
2. **Chirality obstructions, a period of four, and the tetrad in split-signature Clifford algebras**
3. **Chiral gauge matter in the Clifford tower Cl(3n,3n): obstructions, a parity rule, and a tetrad exclusion**

Recommendation: title 2, which names the three results. Do not put the framework's name in the title. Mention it once in the
introduction, with a citation of the three Zenodo records.

**Target:** 25–30 pages. Possible journals: J. Math. Phys., J. Phys. A, Adv. Appl. Clifford Algebras.
**Audience:** mathematical physicists who work on Clifford-algebraic and spinorial unification (Krasnov, Nesti–Percacci,
Furey, Gresnigt, Distler–Garibaldi readers). The paper must be readable with no knowledge of Parts I–III.

---

## 1. The one-paragraph thesis

In the real Clifford algebra Cl(3n,3n) acting on its spinor module R^{8^n}, fix a Lorentz algebra on four generators and ask
which internal gauge algebras that commute with it act chirally on the fermions. We prove three things:

- **(A)** Undressed grade-two internal algebras are always vector-like. Chirality needs either a projection or a "dressing" by the
  chirality operator, and the possible dressings are classified.
- **(B)** For the natural rung-n gauge algebra g_n ⊕ s_n = so(3n) ⊕ s_n, the matter is chiral exactly when n is even. The reality
  type cycles quaternionic, complex, real, complex with period four.
- **(C)** A tetrad generator inside the gauge connection is incompatible with chiral matter, and where one exists, the reality
  type of the matter fixes the sign of the cosmological constant.

Examples at n = 2 and n = 3 show the obstructions are sharp. At n = 2 there is one chiral Pati–Salam family with no projector.
At n = 3 there is a chiral block with a projector.

**New contribution beyond Parts I–III:** a proof of (B) for **all n**. The manuscripts verify it only for n ≤ 8 and call the
extension "an expectation, not a theorem" (Part III §12.2). Without that proof, the paper is a repackaging of existing results.
With it, the paper has an independent mathematical result. See §9.

---

## 2. Draft abstract (≈170 words)

> We study chiral gauge matter in the real Clifford algebra Cl(3n,3n) and its spinor module R^{8^n}, with a Lorentz algebra
> fixed on four generators. The commutant of the Lorentz algebra is a Clifford algebra Cl(3n,3n−3). We show that every gauge
> algebra built from undressed internal bivectors acts vector-like, that the axial class contains no nonabelian algebra, and that
> the only scalar dressings closing on the same structure constants are the chiral projectors. For the gauge algebra
> so(3n) ⊕ s_n, where so(3n) acts on the temporal directions with the clock replaced by a volume element and s_n is the
> antisymmetric part of the spatial Clifford algebra of the remaining constituents, we prove that the fermion representation is
> quaternionic, complex, real or complex as n ≡ 1, 2, 3, 0 (mod 4). It is therefore chiral exactly for even n. We further show
> that a Lorentz-vector generator inside the connection cannot commute with a chiral gauge algebra, and that for real or
> quaternionic matter its sign is anti-de Sitter or de Sitter respectively. At n = 2 the construction gives one Pati–Salam family
> with a right-handed neutrino, without a projector.

---

## 3. Section-by-section outline

### §1 Introduction (3 pp)
- The question: where does chirality come from when spacetime and internal symmetries share one Clifford algebra? Known no-go
  results: Distler–Garibaldi (E8); the Nesti–Percacci, Maraner and Krasnov embeddings of one family with the Lorentz group in
  SO(p,q); Furey and Gresnigt's division-algebra and Clifford approaches.
- Statement of the three main theorems, informally, plus one sentence on the examples.
- What is *not* claimed: no derivation of the Standard Model, no selection of a vacuum, no three families. The family count is
  deliberately left out (that is the separate three-generation paper).
- Relation to the author's longer manuscripts: one paragraph, cited, with the AI-assistance disclosure.

### §2 Setup and conventions (3 pp)
- Cl(p,q) conventions (first index counts generators of square +1), blades E_A, symmetric/antisymmetric with respect to the
  standard inner product.
- **Lemma 2.1 (blades over F_2).** Two blades commute iff c(A,B) = |A||B| + |A∩B| ≡ 0 (mod 2), and c is F_2-bilinear.
  *Source: Part III Lemma "Blades over F_2".* This is the engine for most of the proofs, so it goes first.
- The spectator Lorentz algebra l_int on four generators; the complex structure Ω; Weyl multiplicity space L.
- Definitions: *vector-like*, *axial*, *chiral* (complex type and not self-conjugate, so no invariant Majorana or Dirac mass),
  and the reality type (R/C/H) of L under a compact algebra k.

### §3 The commutant (2 pp)
- **Theorem 3.1.** The commutant of l_int in End(R^{8^n}) is the Clifford algebra Cl(3n,3n−3) ≅ M_{2^{3n−2}}(C), generated by Γ_n,
  the 3n−1 remaining temporal directions P and the 3n−3 spatial directions N of constituents 2..n. Its volume element is central.
  *Source: Part II Thm "The commutant is a Clifford algebra". The proof is already general in n; just tidy it.*
- **Corollary 3.2.** The commutant of so(3n) ⊕ l_int is C_Ω ⊗ Cl(0,3n−3). *Source: Part II Thm "The hypothesis at rung n" (vi).*
  Check the proof is valid for all n (the manuscript checks n = 1,2,3 numerically).

### §4 Obstruction A: undressed internal algebras are vector-like (3 pp)
- **Proposition 4.1 (vector-like).** Every grade-two internal algebra lies in the vector class Cl^0(W); γ_μ is an invertible,
  gauge-equivariant map between chirality sectors. *Source: Part I Prop "Unprojected matter is vector-like".*
- **Proposition 4.2 (axial class is a Lie triple system).** [a,a] ⊆ v, so no nonabelian algebra is purely axial.
  *Source: Part I Prop "axialtriple".*
- **Proposition 4.3 (classification of scalar dressings).** f(Γ) t_a with f = a + bΓ closes on the same structure constants iff
  f ∈ {0, 1, P_L, P_R}. *Source: Part I §6.1, currently an unnumbered computation. Promote it to a proposition with a proof.*
- **Theorem 4.4 (conjugate pairing).** Three commuting traceless involutions q_a: on the anomaly-free locus abc = 0, the weight
  multiset of u = aq_1 + bq_2 + cq_3 is symmetric. Include the counterexample showing the hypotheses are needed.
  *Source: Part I Thm "Conjugate pairing" and Example "Vanishing traces do not imply pairing".*
- Short remark: the escape is dressing (Part I Prop "The escape"). This motivates §5.

### §5 Obstruction B: the parity rule (main theorem, 6–7 pp)
- Define g_n = so(3n) (rotations of (Γ_n; P)) and s_n = antisymmetric part of Cl(0,3n−3) on N. Its type follows Bott periodicity
  in m = 3(n−1) (Part III Prop "The algebras of rung n"; Atiyah–Bott–Shapiro).
- **Theorem 5.1 (main).** For every n ≥ 1, the Weyl multiplicity space L under g_n ⊕ s_n has reality type
  H, C, R, C for n ≡ 1, 2, 3, 0 (mod 4). Hence it is chiral iff n is even. The invariant Lorentz-scalar masses are none, none,
  one complex, none.
  - Currently proved: n ≤ 8 by exact F_2 enumeration (Part III Thm "The period of four", checks bn-2, bn-3).
  - Proved for all n: the sign of G_n² = −(−1)^{m(m+1)/2}.
  - **To prove for all n: the full type statement.** Proof plan in §9.
- **Proposition 5.2 (anomalies).** Perturbative anomaly freedom of g_n ⊕ s_n on L. Proved at n = 2 by hand (Part II Thm
  "A Pati–Salam gauge theory" (ii)), checked numerically at n = 2..5. Either prove a general statement (e.g. via real/pseudo-real
  type of each simple factor) or state it only for n = 2, 4.
- **Corollary 5.3.** Odd rungs are never chiral under their full algebra. At n = 3, so(9) ⊕ so(8) acts on the irreducible real
  (16,8), with an invariant mass M = G_3 ω_S of full rank. *Source: Part II Prop "The third rung under (A4)".*
- Table: n, dim L, g_n, s_n, type, invariant masses, for n = 1..9 (Part III Table "algebras").

### §6 Obstruction C: chirality excludes an internal tetrad (3–4 pp)
- **Theorem 6.1.** A Lorentz-vector element of Cl(3n,3n) has the form V_a = ½γ_a Z with Z in the commutant. It acts on L as an
  antilinear map A. It commutes with k iff XA = AX̄ on k, and closure requires AĀ = c·1. Consequences:
  - quaternionic matter gives de Sitter;
  - real matter gives anti-de Sitter;
  - complex (chiral) matter admits no tetrad inside the connection.
  *Source: Part III Thm "Tetrad generators in the Clifford algebra" (i)–(ii).*
- **Corollary 6.2.** Combining with Thm 5.1: a tetrad inside the connection and a chiral interaction never occur at the same
  rung. The cosmological sign alternates dS (n ≡ 1) / AdS (n ≡ 3). This is the Cl(3n,3n) form of the Distler–Garibaldi-type
  tension. State carefully what is and is not analogous.
- Note: keep this section strictly algebraic. The constrained-BF / Palatini–Holst material belongs in the separate gravity paper.

### §7 The obstructions are sharp: two chiral constructions (4 pp)
- **Example 7.1, n = 2, no projector.** Under so(6) ⊕ su(2) ⊕ su(2), L = (4,2,1) ⊕ (4̄,1,2): one Pati–Salam family with ν_R.
  The mass space is 272-dimensional and contains no gauge-invariant element. *Source: Part II Thms "One Pati–Salam family" and
  "A Pati–Salam gauge theory".* This is the cleanest illustration of Thm 5.1 for n ≡ 2.
- **Example 7.2, n = 3, with a projector.** The axial block P_* = ⅛(1+Γχ_W)(1−Jχ_C)(1−Jq_A), rank 64, carries
  su(4) ⊕ su(2)_L ⊕ su(2)_R ⊕ u(1)², the same family; the two central u(1)s cannot be gauged.
  *Source: Part I Thm "A chiral projector carrying colour", Thm "effective algebra", Prop "two central factors".*
  This shows how a projection evades Corollary 5.3 at an odd rung, and what it costs (chirality is imposed, not derived).
- Be explicit that the *representation content* is prior art (Pati–Salam; Maraner; Nesti–Percacci; Krasnov;
  Chamseddine–Connes–van Suijlekom). What is new is the realisation and the obstruction context.

### §8 Discussion and open problems (2 pp)
- Summary table: mechanism vs. where it works and what it costs.

  | Mechanism | Chirality? | Cost |
  |---|---|---|
  | Undressed internal bivectors | Never | — |
  | Rung algebra g_n ⊕ s_n | Exactly at even n | Fixed by n |
  | Projection (odd n) | Yes | Projector is chosen |
  | Dressing by Γ | Yes | Leaves grade-two setting |

- Open problems: a classification of *all* chiral projectors (the five-projector table of Part I is explicitly "not a law"); the
  relation of P_* to Krasnov's SO(7,7) module (an intertwiner is known to exist but has not been written down); and global
  anomalies for quotient gauge groups.

### Appendix A: computational verification (1–2 pp)
- Exact (integer / F_2) certificates for Thm 5.1 at n ≤ 8, Prop 4.x and Example 7.2. Point to a **small, dedicated** script
  subset, not the full 151-script suite. List the check IDs used: bn-1..bn-4, a4-4, a10-1..a10-3, ps-1..ps-10, ho-7, ho-8,
  cf-n*, er-n*.

---

## 4. What to leave out

- The five-projector family table (Part I Thm "The projector family"). The manuscript itself says the pattern "is not a law of
  the arena", so it reads as a weak no-go. Mention it in one remark at most.
- The hypercharge anomaly variety and charge quantisation (Part I §6.3.3). These are model-independent and largely classical
  (Foot–Lew–Volkas, Geng–Marshak). A referee will see them as known.
- Everything about three families, the clock-selection argument, masses, the electroweak split and the parent action.
- The physical "readings" of the variables (displacement vs. field). Use neutral algebraic language throughout.

---

## 5. Notation to rename for an outside reader

| Manuscript term | Suggested term in the paper |
|---|---|
| rung n | level n, or simply "Cl(3n,3n)" |
| constituent | factor (R^{8^n} = (R^8)^{⊗n}) |
| clock E_1 / clock image Γ_n | distinguished temporal generator / its volume replacement |
| generator of mass | the element G_n |
| transported algebra | g_n = so(3n) |
| (A1)–(A4) | state each hypothesis in full where it is used |

---

## 6. Risks a referee will raise

1. **"Is the choice of g_n ⊕ s_n natural, or engineered to give the answer?"** Justify it as the largest compact algebra of a
   stated form inside the commutant of Thm 3.1, or present Thm 5.1 as a statement about that specific algebra and say so.
2. **"n ≤ 8 by computer is not a theorem."** Hence §9.
3. **"The Pati–Salam content is known."** Agree up front. Claim only the realisation and the obstruction structure.
4. **"Lorentz algebra placement."** The spectator action on four fixed generators is a choice. State that results are for that
   embedding, and comment on the conjugate (displacement) embedding of Part II Remark "Conditional on the reading".

---

## 7. Comparison literature to cite (verify each before citing)

Already cited in the manuscripts:
- K. Krasnov, SO(9) / SO(7,7) one-generation constructions (Krasnov18)
- F. Nesti, R. Percacci, Chirality in unified theories of gravity, Phys. Rev. D 81 (2010)
- P. Maraner (2004)
- J. Distler, S. Garibaldi, There is no "Theory of Everything" inside E8 (2010)
- C. Furey; N. Gresnigt (division-algebra and Clifford approaches)
- A. Chamseddine, A. Connes, W. van Suijlekom, spectral Pati–Salam (2013)
- M. Atiyah, R. Bott, A. Shapiro, Clifford modules (1964); H. B. Lawson, M.-L. Michelsohn, Spin Geometry (1989)
- E. Witten, An SU(2) anomaly (1982)

Worth adding (check relevance first):
- A. B. Gillard, N. Gresnigt, arXiv:1906.05102 (first author is Gillard)
- N. Gresnigt, arXiv:2609.10569 (2026 review)
- I. Todorov and M. Dubois-Violette, on Clifford algebras and Standard Model internal symmetries

---

## 8. Production plan

| Step | Output | Effort |
|---|---|---|
| 1 | Attempt the all-n proof of Thm 5.1 (§9). Decide go/no-go. | Largest |
| 2 | Extract and rewrite §§2–4 from Parts I/II with unified notation | Moderate |
| 3 | Write §6 from Part III ch. 9 | Small |
| 4 | Write examples §7 | Small |
| 5 | Minimal verification script bundle plus README | Small |
| 6 | Intro, discussion, related work | Moderate |

**Go/no-go:** if the all-n proof fails, the paper still stands with Thm 5.1 stated for n ≤ 8 plus a precise conjecture. In that
case lead with Obstructions A and C instead, and expect a weaker reception.

---

## 9. Proof plan for the all-n parity rule (Thm 5.1)

Part III §12.2 notes that the matter type agrees with the *product* of two periodic types, the spinor type of so(3n) (period 8
in 3n) and the type of s_n (Bott, period 8 in m = 3(n−1)), up to n = 8. A general proof needs:

1. **Decomposition.** Show that L, as a module of g_n ⊕ s_n, is the outer tensor product of an irreducible spinor module of
   so(3n) and an irreducible module of s_n, each with multiplicity one, or identify the correct multiplicity space. Use Thm 3.1 and
   Cor 3.2. The (Γ_n; P) and N generators anticommute, so the commutant is a *graded* tensor product Cl(3n,0) ⊗̂ Cl(0,3n−3).
   Their even parts commute in the ordinary sense, and this needs careful handling.
2. **Type of a tensor product.** For irreducible V ⊗ W with types (R,R)→R, (H,H)→R, (R,H)→H, (C,·)→C, the standard rules apply
   when the factors are absolutely irreducible over the relevant field. Check that this holds here. The predicted pattern
   H, C, R, C (mod 4) must come out of so(3n) spinor types for 3n mod 8 combined with Bott types for m mod 8.
3. **Consistency.** Re-derive the n ≤ 8 table from steps 1–2 by hand. It must match the F_2 enumeration in checks bn-2/bn-3.
4. **Masses.** "Invariant Lorentz-scalar mass exists iff type R" then follows from Schur's lemma and the antisymmetry of the
   Lorentz-scalar bilinear on Weyl spinors (Part II Thm "The mass field at the second rung", proof of (i)).

If step 1 fails because L is not a tensor product of irreducibles for some residue class, that is itself worth stating.
