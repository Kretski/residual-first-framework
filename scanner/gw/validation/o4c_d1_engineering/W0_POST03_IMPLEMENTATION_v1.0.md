# W0 diagnostic 03 — implementation supplement v1.0 (for approval and local freeze)

This implementation accompanies the exact W0 protocol v0.2 DRAFT with SHA-256
`c417e0146a341c4f34f9a98f63440716e6f462692685497edb700cfecb82c8e3`.
It is a historical, post-closure relative-waveform diagnostic. A successful precheck does
not authorize generation, projection, scientific qualification or O4c access.

## Fixed inputs and route

- Local branch `o4c-d1-engineering`, baseline POST02 `19a78b8`, immutable historical tag
  `v3.0-stopped-0-edge` at `a6486bd4fc2047224cf193773a021ee8cb005ba1`.
- Freeze adds exactly the W0 driver, v0.2 protocol, this supplement, configuration and checksum
  manifest under the existing `scanner/gw/validation/o4c_d1_engineering` prefix. The script
  verifies their committed bytes and all pre-existing generation support SHA-256s.
- Reuse the frozen D1-A generation driver/support (including the existing in-memory, bounded
  Nyquist worker and two matching projection implementations). Full historical provenance
  preflight verifies the original generation lineage, package versions, PE/cache/source hashes,
  immutable original failed state, recovery code, report and POST02 hashes and ordered grids.
  Historical roots are exactly `~/gw` and `~/gwdata/pe` under the same WSL Python as D1-A.
  No PE or strain acquisition, new fits, random trials, candidate selection, Lambda scan, network
  call or access to O4c.
- **No additional reference archive is supplied/allowlisted in this implementation.** W0a
  checks the pinned D1-A manifest's 3,520 accepted reference fingerprints against each of the
  44 frozen historical XPHM reference rows. The pre-existing 3,520 arrays were built from
  disjoint non-reference candidate pools. The script does not read their waveform payloads.
  An unexpected reference overlap is a provenance conflict, not a new archive branch.
  An additional certified archive would need to be named and incorporated in a revised
  implementation *before* running W0a; this freeze specializes to the known empty allow-list
  and implements the full W0-G route. No extra search or nearest-neighbour matching.
- W0a re-verifies exact reference row, 15-field fingerprint, deterministic physical conversion,
  common frequency settings and original generation context hashes. Reference values remain
  local and are not written into the audit receipts. It seals all 44 references before any
  generation. W0-G uses exactly those rows, in the frozen event order, X then E.
- A single family job invokes the exact existing in-memory worker, with the original XPHM
  settings or the frozen EOB settings transformation. Both use the same physical conversion
  and detector geometry. Native modes/FD-vs-TD numerical representation can differ; this is
  a relative model-family test, not a certified exact waveform comparison. X reconstruction
  is checked against cached whitened X reference before accepting its output. Same-array
  equality between models is allowed. No replacing missing results. The only internal
  retry is the frozen 1,2,4 Nyquist/domain policy (maximum 176 underlying model calls).
  Ordinary recognized domain/Nyquist model errors and nonfinite/zero model outputs are
  unavailable outcomes. Unknown exceptions, format/geometry/parity errors, timeout, memory
  or resource failures are blockers, never ordinary model rejection. No retry of a logical job.
- The only output root is
  `/mnt/d/research/O4c_Independent_Validation/audit/W0_POST03_v1`.
  It must not exist before W0a. Each stage and job creates an exclusive START marker and
  immutable output files. No resume/restart; a marker without a sealed result is an interrupted
  attempt requiring review, not permission to rerun. Common input verification at each stage
  is a provenance recheck, not a repeated W0a selection. Keep the entire root locally;
  do not stage the waveform arrays, temporary jobs, sensitive logs or PE files into Git.

## Numerical implementation contract (proposed tolerances, frozen before W0)

- Reconstruction relative complex-network L2 error <= 1e-6 against cached XPHM href times
  original reconstructed whitening weights, before nuisance refinement. This is a conservative
  finite-precision parity test, **not** a model-disagreement tolerance. A parity failure blocks
  the stage, without choosing another reference.
- W0b uses the exact pinned continuous refinement and frozen coarse function (AST extraction),
  no raw-strain driver. A known finite-input refinement degeneracy (zero/nonfinite norm,
  unsuccessful local optimizer, invalid numerical residual) is marked unassessable;
  unexpected errors block. Time boundary abs(delay) >= 0.1 - 5e-5 s is non-low.
- Keep network real stack order per detector (real then imaginary) without extra whitening.
  Tangent uses the historical multiplication order `(1j*K*fb**3*href)*sw`.
  Verify K, grid, detector order, original sw hashes, cache and context hashes.
  Re-QR one float64 cached basis at a time; QR max orthogonality error <=1e-8,
  minimum diagonal magnitude >1e-8 times maximum. Unexpected rank/integrity failure blocks.
- Apply C-inverse with Woodbury using small calibration-space solve; no dense observation
  covariance/projection matrix. Check dual numerator consistency and orthogonal energy with
  1e-8 relative tolerance, cached historical A sigma agreement within relative 1e-4 (B has
  no separate scalar in historical cache metadata). These numerical choices are independent
  of W0 results; failure cannot trigger tolerance adaptation. The synthetic fixture checks
  dense GLS, zero residual and known tangent. The preflight also extracts the verified
  historical Estimator class for a toy-only parity check. No real historical observations
  or waveform calls in these arithmetic tests.
- Event and catalogue phase guards <=0.1 rad, event low B<0.3, large B>=1; low counts
  22/24 and 18/20 plus 44 valid events and all four full catalogue scores strictly below
  1 in magnitude. Relative-waveform-limited if 12/24 or 10/20 valid large events OR any
  complete guarded arm |z_cat|>=1. Partial or out-of-domain catalogue results never qualify
  as a valid catalogue score. A phase/time failure is non-low, not a measured large effect.
  The event and catalogue Lambda, sigma and ratios to historical s_min and half-grid are
  reported, with all invalidity flags, fixed-denominator counts and signed arm summaries.
  These are conditional linear scores, not calibrated detection significances.
- C free >=8 GiB; D free >=3 GiB plus reserved payload; /tmp free >=2 GiB;
  WSL available >=512 MiB and sampled per-worker process-tree RSS <=80% of initial available
  memory (shared resident pages may be counted multiple times). Single worker, thread caps
  fixed at one. Limits: W0a plus W0-G 6h active time total, 180s per logical job,
  W0b 2h, 120s per event worker. Max TD samples 16,777,216 at highest factor enforced
  by inherited generation context checks. Guards sampled, not a guarantee of no transient
  peak. No raising these limits, automatic restart or environment changes after execution.

## Launch order and separate authorization

Use the same WSL interpreter
`/home/lenovo/miniconda3/envs/gw2/bin/python`; set the per-process Git autocrlf setting
to match Windows, as in previous D1-A. With the verified local freeze commit clean:
1. `--self-test` (synthetic arithmetic only, no repo argument).
2. `--precheck --repo <WSL-repo>` (provenance checks, no waveform/projection; no W0 output root).
3. After approval of this supplement/config and the complete prospective W0a+conditional
   generation route, `--authorize-w0a-with-conditional-w0g --repo <WSL-repo>`.
   This writes only the sealed roster. It does NOT dispatch waveform jobs.
4. After receipt review, explicit separate launch
   `--authorize-w0g-only --repo <WSL-repo> --expected-sha256 <W0A_ROSTER.json SHA256>`.
   It consumes at most one batch, produces a sealed W0G manifest. It never projects Lambda.
5. After sealed pairs review, explicit separate
   `--authorize-w0b-only --repo <WSL-repo> --expected-sha256 <W0G_MANIFEST.json SHA256>`.
   Completed report SHA-256 is printed; then review and archive small receipts/code only,
   without scientific qualification or O4c authorization.

Keep the local freeze HEAD unchanged from precheck through W0b. Do not push. The final closure
commit is a separate action after review. The previous D1-A verdict
`FURTHER_WORK_NO_D1B` and the unresolved historical Confirmation discrepancy (3.75% vs 100%)
are preserved. TriAxis exposure/custodian governance remains unresolved. No waveform-limited
or LOW result authorizes D1-B or O4c.

**Development verification:** syntax compile, deterministic synthetic GLS/stack/guards and
decision table tests, and frozen historical Estimator toy parity in the preparation workspace.
The actual operator machine PE/cache files, WSL native waveform generation and resource
performance have NOT been tested by this preparation. Local provenance precheck is mandatory.
