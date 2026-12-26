# BDG-R v0.4 — single-run result

Status: IMPLEMENTATION CHECK PASS; R3 SIGN ONLY ON DESIGN; R5 QUANTITATIVE RECOVERY ON DESIGN. Synthetic measurement-method benchmark only. No physical confirmation of B4 or gravitational Lambda.

Date: 2026-12-26. Execution authorized by the owner in chat. The exact v0.4 reviewed draft code was locally hash-frozen before the single registered command. The manifest was saved privately before execution, not publicly preregistered or committed to GitHub. Code received internal preparation and deterministic tests, not independent external code-review approval. No repetition or changes after observing simulated results. No B2, Shammass R1, N6-B or astrophysical data touched.

## Provenance and run integrity

- Started UTC: 2026-12-26T05:24:05.431920+00:00
- Frozen manifest SHA-256: `1b14f5e71ac2f875eb55621cf52d0596f34afe8699b29f19d73704ed8aec58fb`
- Python: 3.12.16 (main, Dec  8 2026, 22:30:23) [Clang 23.1.3 ]
- Platform: Linux-6.18.64-x86_64-with-glibc2.41
- NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0
- Generator, oracle and deterministic selftests: PASS; implementation diagnostics: zero failures.
- 33 cells, 75,000 independent noise vectors, 279,000 law-labelled datasets (aliases are dependent), 558,000 estimator evaluations; 264 scored law/estimator cells; zero invalid fits.
- All eight output hashes independently rechecked after the run. The raw artifacts and source are archived with the manifest.

## Primary full BdG law D

24 equally spaced q in [0.05,0.3], r=0.0001, known independent Gaussian SEM=r*q, free fitted sound speed. Each nonzero truth has 2000 replicates, separately for gamma=2 and 6.

| gamma | lambda truth | estimator | detections / N | correct sign / detections | relative median bias (%) | covered / N | 95% CP interval for coverage | median CI width / abs(lambda) (%) |
|---|---:|---|---:|---:|---:|---:|---|---:|
| 2 | 3/32 | R3 | 2000/2000 | 2000/2000 | +2.250 | 1003/2000 (50.15%) | [47.93%, 52.36%] | 4.509 |
| 2 | 3/32 | R5 | 2000/2000 | 2000/2000 | +0.177 | 1904/2000 (95.20%) | [94.17%, 96.09%] | 17.201 |
| 6 | -5/96 | R3 | 2000/2000 | 2000/2000 | -6.429 | 0/2000 (0.00%) | [0.00%, 0.18%] | 4.674 |
| 6 | -5/96 | R5 | 2000/2000 | 2000/2000 | -0.190 | 1904/2000 (95.20%) | [94.17%, 96.09%] | 17.857 |

R3 fails the coverage gate for D at both signs; R5 passes every predefined primary gate (L/P/Q/D, both signs). The median paired CI-width multiplier R5/R3 is 3.8146 for gamma=2 and 3.8206 for gamma=6. This is a precision-versus-bias tradeoff, not universal superiority.

## Strict-null controls (5000 each)

| gamma | R3 detections | R3 CP upper | R5 detections | R5 CP upper |
|---|---:|---:|---:|---:|
| 2 | 228/5000 | 5.175% | 229/5000 | 5.197% |
| 4 | 259/5000 | 5.831% | 249/5000 | 5.620% |
| 6 | 241/5000 | 5.451% | 256/5000 | 5.768% |

All pass CP upper <=7%. The gamma=4 P and Q controls are exact duplicates of L, not independent evidence.

## Zero-asymptotic-quartic full spectrum (diagnostic, not strict null)

At gamma=4 the actual Taylor lambda=0, while the D curve has higher-order terms. R3 declares 1839/2000 significant cubic coefficients (91.95%), with 161/2000 coverage (8.05%); R5 declares 95/2000 (4.75%), with 1905/2000 coverage (95.25%). This is a finite-window model-misspecification diagnostic, not FPR under a linear null.

## Added power-resolution diagnostics (full D, no effect on primary verdict)

| gamma | r | R3 detection | R5 detection | R3 coverage | R5 coverage |
|---|---:|---:|---:|---:|---:|
| 2 | 0.0008 | 100.00% | 81.30% | 94.15% | 94.90% |
| 2 | 0.003 | 85.95% | 12.05% | 95.75% | 94.95% |
| 6 | 0.0008 | 100.00% | 78.65% | 88.60% | 95.45% |
| 6 | 0.003 | 76.75% | 12.05% | 94.50% | 95.15% |

The R5 high-noise cells have near-nominal coverage but low detection power at r=0.003. Thus accurate intervals alone are not sufficient. The measured transition is consistent with the pre-run oracle. No operating-region claim is inferred from individual diagnostic cells.

## Conclusion and limits

R5 provides quantitative recovery in this prescribed point-level synthetic test, with ~95% empirical coverage and <0.2% absolute relative median bias on the nonzero full BdG curves. R3 gives the correct sign but unreliable coverage. R5 requires substantially higher precision in the input, and only the stated primary design is qualified. This is a new benchmark of the extraction principle, not a change to the original piano B2 pipeline or its V4 verdict. It does not validate real-data uncertainties, momentum-calibration errors, unequal interactions, beyond-mean-field physics, or astrophysical dispersion. A physical measurement would still require an independently qualified apparatus-specific uncertainty budget and analysis protocol. No real-data analysis is authorized by this result.

Recommended closeout: BDG-R synthetic benchmark complete; archive code, manifest and outputs in separate bdg-recovery-v1 branch after owner review. Keep B2 tag and all previous branches untouched. No rerun needed.
