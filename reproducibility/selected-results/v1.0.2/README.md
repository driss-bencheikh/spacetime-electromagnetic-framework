# Regression of version 1.0.2 (14 November 2026)

**Command** (from the repository root; `environment.txt` records no modification of `verification/` against the recorded revision):

```bash
python3 verification/run_all.py --out reproducibility/selected-results/v1.0.2 -j 3 --timeout 2400
```

**Environment** (`environment.txt`): Python 3.13.18, numpy 2.5.3, scipy 1.18.1, sympy 1.14.0, mpmath 1.3.0; Linux x86_64 (glibc 2.39);
3 workers; one BLAS thread per script. `--timeout 2400` stops a script still running after 40 min and records it with exit status
`timeout`; no script reached it in this run. The longest script, `ch06_chiral_matter/a10_chiral_certificates.py`, takes 19 min.

**Result** (`summary.tsv`): **74 scripts, 1473 PASS, 0 FAIL**; every exit status is zero and consistent with the PASS/FAIL lines. One script
(`ch08_gauge_photon/p3_identification.py`) writes its timing lines to standard error. Against the run record of version 1.0.1
(`../v1.0.1/`), every check identifier of that record is reproduced with the same outcome and the same claim text, except r4-15, whose
claim text contains an elapsed time (23 s then, 24 s now). The random-start minimisations of `ch07_mass_vacuum/v3_minimisation.py` give the
same end points as before: 23 of 100 runs at x = 25 end below the Standard-Model energy, at E = −49.1398704, and the crossing value is
x* = 24.8840501.

**New in version 1.0.2** (68 identifiers):

- `ch07_mass_vacuum/a14_second_variation_certificates.py` (a14-1 to a14-6, exact): the second variation on the whole kernel space of
  Chapter 7 in rational arithmetic, from the exact kernel basis (dimension 272) to the invariant blocks of the table of eigenvalues that
  follows the theorem on the full second variation, and the threshold x = 27.
- `ch12_causality/rt1_radial_reduction.py` to `rt7_chapter4_remarks.py` (rt1-1 to rt7-6, 62 checks, of which 12 are numerical), with the
  helper module `radial_tower.py`: the radial time on the temporal triple of Section 12.7 and the remarks of Chapter 4 that follow from it.
- `verification/run_all.py` accepts `--timeout`.

**Generated from this run**: `verification/MANIFEST.tsv` (1473 checks: 1290 exact, 183 numerical; 699 cited in the manuscript by
identifier), `reproducibility/manifest.json`, `verification/COVERAGE.tsv` (`coverage_summary.txt` here), the theorem-to-code table
`verification/THEOREM_CODE.tsv` (471 labelled statements, 378 with a check) and the script list `verification/SCRIPTS.tsv`, the indexes
`../EXACT_CHECKS.tsv` and `../NUMERICAL_CHECKS.tsv`, and the claim tables of `verification/ch11_curvature_gravity/` and
`verification/ch12_causality/`. Since version 1.0.2 the manuscript cites check identifiers in a closing "Checks" line of each statement;
the locations of the identifiers that version 1.0.1 cited in running prose are kept in `verification/CHECK_LOCATIONS.tsv`.
