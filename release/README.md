# Version 1.0.2 — Preprint

`manuscript-v1.0.2.pdf` — *The Spacetime–Electromagnetic Framework: Mathematical Structures and Obstructions in Split-Signature
Clifford Geometry*, Driss Bencheikh (Independent Researcher). 428 pages: title, abstract and keywords, contents, introduction with
notation and dependency map, Chapters 1–16, Appendices A–D (Appendix D: verification and reproducibility), bibliography (336 entries).
Prepared 14 November 2026. The earlier versions, `manuscript-v1.0.1.pdf` and `manuscript-v1.0.0.pdf`, are kept unchanged.

- **Status:** preprint.
- **What changed:** the issues of version 1.0.1 listed in `docs/errata.md` (items 192–251) are corrected. In particular:
  - every reference was checked against its source for what it states and where; citations, pinpoints and attributions are corrected
    throughout, and prior art not cited before is added (a time–time bivector as the complex unit: Carroll 2004, Arcodía and Bellini
    2019; Cl(3,3) with time a three-vector: Oliveira 2026);
  - errors in remarks and comparisons are corrected (among them the Wilczek–Zee pattern, the direction of the Klein factor, the Jarlskog
    invariant, the rate matrix as a symmetric tensor, the timelike Carroll–Field–Jackiw branch and the Goldreich–Julian magnetosphere);
  - the exclusion of an electroweak-scale axion after Theorem 7.42 is stated as conditional on the standard Peccei–Quinn–Weinberg–Wilczek
    couplings, which are not derived for this candidate;
  - Proposition 2.24(v) has an analytic proof of the Belinfante identity, and the invariant blocks of Table 7.5 are certified exactly (a14);
  - a new Section 12.7, "Temporal isotropy: a radial time on the temporal triple" (Propositions 12.17–12.21, Theorems 12.22–12.23,
    Remarks 12.24–12.25), exploratory, with the checks rt1–rt7, and a new Remark 4.54 in Chapter 4;
  - each statement now closes with a *Checks* line naming the checks that test it, and check identifiers no longer stand in the running
    prose; Appendix E (verification manifest) is removed, its content being `verification/MANIFEST.tsv`;
  - the claim inventories that closed sections of Chapters 3, 5, 8 and 9 (fifteen tables of statements, classes and check identifiers)
    are removed, since each statement names its checks in its *Checks* line; the tables with mathematical content, the summary table of
    Section 10.1.7, with its classical counterparts and observational tests, and the synthesis of Chapter 13 are kept;
  - the bibliography is sorted alphabetically, with duplicates merged; Section 8.6.3 is rewritten in prose.
- **Numbering:** as in version 1.0.1, except that Definition 4.54, Assumption 4.55 and Propositions 4.56–4.57 are now 4.55–4.58
  (Remark 4.54 is new), Section 12.7 is now 12.8 (Section 12.7 and items 12.17–12.25 are new), Appendix E is removed, tables of Chapters 3, 5, 8
  and 9 are renumbered (3.4, 3.5, 3.7 → 3.2–3.4; 5.4, 5.5, 5.7, 5.10 → 5.3–5.6; 8.2–8.4 → 8.1–8.3; 9.2, 9.3, 9.5, 9.8 → 9.1–9.4), and
  reference numbers differ (alphabetical order). Page numbers differ.
- **DOI:** version 1.0.2: [10.5281/zenodo.24233257](https://doi.org/10.5281/zenodo.24233257); version 1.0.1: [10.5281/zenodo.24087606](https://doi.org/10.5281/zenodo.24087606); version 1.0.0: [10.5281/zenodo.23900465](https://doi.org/10.5281/zenodo.23900465) (Zenodo records).
- **Cite as:** Driss Bencheikh, *The Spacetime–Electromagnetic Framework: Mathematical Structures and Obstructions in
  Split-Signature Clifford Geometry*, version 1.0.2, preprint, 2026, doi:10.5281/zenodo.24233257.
- **Source:** `manuscript/main.tex` in the same commit as this file. Build from `manuscript/` with
  `pdflatex main && bibtex main && pdflatex main && pdflatex main` (TeX Live 2023, pdfTeX 1.40.25).
- **Build checks:** no undefined references or citations; no overfull boxes. Embedded PDF metadata: title, author, subject
  (version and status), keywords.
- **Verification:** 74 scripts, 1473 checks (1290 exact, 183 numerical), all PASS in `reproducibility/selected-results/v1.0.2/`.
- **SHA-256:** `d5067f412b7c57f867889928c3f0cc74ab426e5f94d5189d082c24b3c62d2f24` (3 389 180 bytes). A rebuild changes the embedded creation date and therefore the checksum.
- **Licence:** CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`); the verification software is under MIT. See `LICENSE.md`.
