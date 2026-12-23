# Regression of version 1.0.3 (22 December 2026)

**Command** (from the repository root; `environment.txt` records no modification of `verification/` against the recorded revision):

```bash
python3 verification/run_all.py --out reproducibility/selected-results/v1.0.3 -j 3 --timeout 2400
```

**Environment** (`environment.txt`): Python 3.13.18, numpy 2.5.3, scipy 1.18.1, sympy 1.14.0, mpmath 1.3.0; Linux x86_64 (glibc 2.39);
3 workers; one BLAS thread per script. `--timeout 2400` stops a script still running after 40 min and records it with exit status
`timeout`; no script reached it in this run. The longest script, `ch06_chiral_matter/a10_chiral_certificates.py`, takes 37 min
(19 min in the record of version 1.0.2; the machine was also used for other work this time).

**Result** (`summary.tsv`): **74 scripts, 1473 PASS, 0 FAIL**; every exit status is zero and consistent with the PASS/FAIL lines. One script
(`ch08_gauge_photon/p3_identification.py`) writes its timing lines to standard error. Against the run record of version 1.0.2
(`../v1.0.2/`), every check identifier of that record is reproduced with the same outcome, and no identifier is new. Elapsed times aside,
the claim texts are the same except two:

- e3-4c (`ch05_clifford_tower/e3_ladder.py`) names 45 instead of 81/2 as the last value of the list of Theorem 5.68(iii); the assertion,
  the identity ¾n(n+4), is unchanged;
- z2-2 (`ch08_gauge_photon/z2_photon_adjudication.py`) names the second family of the spectator Weyl block as the one that cancels the
  mixed anomaly; the script now computes and asserts the four contributions 4, −4, 4, −4 as well as their sum.

The claim texts of r4-15, a14-1, a14-4 and a14-5 contain elapsed times, which differ. Of the other lines only one differs: the largest
rounding error in an integration of `ch04_rigid_body/d3_closure_dynamics.py`, 1.1e-11 instead of 3.9e-11. The random-start minimisations
of `ch07_mass_vacuum/v3_minimisation.py` give the same end points as before: 23 of 100 runs at x = 25 end below the Standard-Model energy,
at E = −49.1398704, and the crossing value is x* = 24.8840501.

**Generated from this run**: `verification/MANIFEST.tsv` (1473 checks: 1290 exact, 183 numerical; 697 cited in the manuscript by
identifier), `reproducibility/manifest.json`, `verification/COVERAGE.tsv` (`coverage_summary.txt` here), the theorem-to-code table
`verification/THEOREM_CODE.tsv` (471 labelled statements, 378 with a check) and the script list `verification/SCRIPTS.tsv`, the indexes
`../EXACT_CHECKS.tsv` and `../NUMERICAL_CHECKS.tsv`, and the claim tables of `verification/ch11_curvature_gravity/` and
`verification/ch12_causality/`. The coverage summary counts different identifiers, 1447: d4-0 to d4-25 occur in two scripts, in
`ch09_b_field/d4_bfield.py` and in the independent check `ch09_b_field/x4_bfield_referee.py`. The locations of the identifiers that
version 1.0.1 cited in running prose are kept in `verification/CHECK_LOCATIONS.tsv`.
