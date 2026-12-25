# Version 1.0.3 — Preprint

`manuscript-v1.0.3.pdf` — *The Spacetime–Electromagnetic Framework I: Mathematical Structures and Obstructions in Split-Signature
Clifford Geometry*, Driss Bencheikh (Independent Researcher). 428 pages: title, abstract and keywords, contents, introduction with
notation and dependency map, Chapters 1–16, Appendices A–D (Appendix D: verification and reproducibility), bibliography (336 entries).
Prepared 22 December 2026. The title is that of the Zenodo record; the PDF prints it without the “I”. The earlier versions, `manuscript-v1.0.2.pdf`, `manuscript-v1.0.1.pdf` and `manuscript-v1.0.0.pdf`, are kept
unchanged.

- **Status:** preprint.
- **What changed:** the issues of version 1.0.2 listed in `docs/errata.md` (items 252–285) are corrected. No theorem is
  withdrawn. Besides notation, the statements of five theorems change: a sign convention (2.17), one listed value (5.68), one more
  necessary condition (7.26), the reason given for the absent classes (7.45) and the wording of item (iv) (12.22). In particular:
  - the chirality of Theorem 2.17 is γ₅ = ±Γ for i = ±𝓘, with γ₅ := iγ⁰γ¹γ²γ³, as Chapter 6 uses it; version 1.0.2 printed the other sign;
  - Theorem 5.68(iii): the last of the six values listed is 45, and one term in the proof is corrected; the formula was right;
  - Remark 8.34: the mixed anomaly of the normal charge on the whole spectator Weyl block is cancelled by the second family of the block,
    not by the mirror families; the obstruction is unchanged;
  - Remark 11.18 names the normal planes that leave a four-plane of signature (2,2): those with one direction of each sign;
  - Table C.2 gives the fermion number with its sign in the complex structure of the table;
  - Theorem 7.45 gives the reason for all four absent classes, Theorem 7.26(c) lists the condition Δ₅ ≥ 0, and the proof of Proposition
    8.39(ii) has the step it lacked; the closed forms of the alignment energy are printed in Proposition 8.25;
  - about 110 references to tables that Appendix D does not print are removed; the map from statements to checks is
    `verification/THEOREM_CODE.tsv`;
  - notation is uniform: the clock n̂, the stress tensor Θ, the magnetic octant vectors 𝗀_m; the text calls itself a manuscript, not a
    paper.
- **Numbering:** as in version 1.0.2, for every statement, equation, table, figure and section, and for the bibliography up to
  number 187. Four references are new: 188–190 and 253. So the old numbers 188–249 are now 191–252, and the old numbers 250–336 are
  now 254–340. Page numbers differ by at most one page.
- **DOI:** version 1.0.3: [10.5281/zenodo.25557942](https://doi.org/10.5281/zenodo.25557942); version 1.0.2: [10.5281/zenodo.24233257](https://doi.org/10.5281/zenodo.24233257); version 1.0.1: [10.5281/zenodo.24087606](https://doi.org/10.5281/zenodo.24087606); version 1.0.0: [10.5281/zenodo.23900465](https://doi.org/10.5281/zenodo.23900465) (Zenodo records).
- **Cite as:** Driss Bencheikh, *The Spacetime–Electromagnetic Framework I: Mathematical Structures and Obstructions in
  Split-Signature Clifford Geometry*, version 1.0.3, preprint, 2026, doi:10.5281/zenodo.25557942.
- **Source:** `manuscript/main.tex` in the same commit as this file. Build from `manuscript/` with
  `pdflatex main && bibtex main && pdflatex main && pdflatex main && pdflatex main` (TeX Live 2023/Debian, pdfTeX 1.40.25); the third
  pass after `bibtex` is needed for the page numbers in the table of contents.
- **Build checks:** no undefined references or citations; no overfull boxes. Embedded PDF metadata: title, author, subject
  (version and status), keywords.
- **Verification:** 74 scripts, 1473 checks (1290 exact, 183 numerical), all PASS in `reproducibility/selected-results/v1.0.3/`.
- **SHA-256:** `b8b885af3b4225137e89d68e2cd4fe1bea1eebba2681bed6fd1dba5795fbf10e` (3 389 990 bytes). A rebuild changes the embedded creation date and therefore the checksum.
- **Licence:** CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`); the verification software is under MIT. See `LICENSE.md`.
