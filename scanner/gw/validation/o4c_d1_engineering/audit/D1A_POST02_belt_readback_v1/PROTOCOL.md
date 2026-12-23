# D1A-POST02 — historical belt readback v1.0

Second numbered post-closure diagnostic, separate from the closed D1-A pilot.
One readback invocation after a separate freeze and explicit approval. The prior
D1-A report, original v3.0 STOP and FURTHER_WORK_NO_D1B remain unchanged. H0 did
not reproduce historical Confirmation (40/40 vs 15/400); cause unresolved.
No generation, resampling, fitting, scanning, replay, threshold modification,
strain or O4c access, repository writes, or scientific qualification authorized.
Only this new audit directory may receive protocol, source, hashes and receipts.

Prespecified read order and comparisons:
1. Verify pinned report and Git identities. Read bytes of each historical NPZ,
   compute SHA-256, compare against explicit artifact digest references, if any,
   in FREEZE_v3.0.json and v3_belts.log (exact filename SHA-256 declarations).
   Compare embedded code_sha256_v3/status to the freeze and historical rule-0
   report; compare the rounded c_A/c_B ranges and level count to the official
   log line. The code freeze is not an artifact hash. Where there is no archived
   NPZ digest, label provenance METADATA_CONSISTENT_UNAUTHENTICATED; allow only
   conditional description. Any conflicting reference or metadata stops readback.
2. Check exactly 321 finite strictly increasing grid points, 11 unique in-range
   truth indices, and finite thresholds. Compute canonical little-endian float64
   grid SHA-256, index SHA-256 (little-endian int64), and compare exact numeric
   grids/ordered indices with pilot report. Internal interpolation must agree at
   relative tolerance 1e-12 (zero absolute tolerance). Different grid/indices:
   NOT_COMPARABLE for that cohort; do not interpolate between grids post hoc.
3. For each cohort, A and B separately, compare historical c_A/c_B at all 11
   levels with H0 A/B thresholds at the identical truth indices. Include nominal
   truth and actual Lambda. Include boundary and null thresholds descriptively.
4. Positive denominator required for ratio H0/historical. Screen inclusive band
   [0.8, 1.25], fixed before reading data, all 22 ratios per cohort. All inside:
   SIMILAR_BY_DESCRIPTIVE_BAND. Any outside: THRESHOLD_DIFFERENCE_PRESENT.
   Zero denominator: RATIO_UNDEFINED. These are engineering descriptive rules,
   not hypothesis tests, equivalence claims, or causal explanation of edge rates.
   Even a large threshold difference does not establish cause. A grid mismatch
   is a structural difference, not permission to change grid. No new fits.
5. Read frozen source only: historical trial_data, pilot v1 worker and recovery
   worker nz assignment. Compare normal-component scaling syntactically; if all
   use N(0,1) independent real and imaginary draws, E|z|^2=2 in all three.
   No Monte Carlo draws. This checks explicit Gaussian scaling only, not the
   full whitening, calibration, A/B pairing or waveform population.

All outcomes retain FURTHER_WORK_NO_D1B; no automatic continuation and no new
scientific claim. The exact historical replay remains unperformed, and cannot
be done from belts alone. A later W0 plan needs its own review. Report input
hashes, full numerical table and outcomes; preserve failed readback too.
