# D1-A scan capacity probe v1 — engineering-only pre-execution specification

**Date:** 2026-12-20  
**Status:** PREPARED FOR LOCAL FREEZE AND EXPLICIT ENGINEERING-ONLY AUTHORIZATION  
**Pilot status:** D1A_CAPACITY_BLOCKED_24H; v0.3 DRAFT REVIEW REQUIRED  
**Pilot 48-hour envelope:** PROPOSED, NOT APPROVED  
**Historical STOP:** `v3.0-stopped-0-edge` at `a6486bd4fc2047224cf193773a021ee8cb005ba1` (unchanged)  
**Engineering record:** local `o4c-d1-engineering`, commit `f413d5c` (ancestor required)

This specification does not authorize the D1-A statistical pilot, D1-B,
O4c access or physical inference. It measures the feasibility of the
unchanged v0.3 computational graph on the operator's laptop. No science
criterion may be calculated or used to select timings or inputs.

## 1. Why the workload increased

The immutable v0.3 draft (SHA-256
`c6f16565e4778dfcda8204ada377ae53377b75eb85ba6e22d3760000b0e03960`)
already explains the increase from v0.2 (49,280) in §3 and specifies the
interpretation table in §5.3. V0.2 had 45,760 continuous-path scans plus
3,520 additional coarse fresh-null scans. V0.3 adds a **complete matched
coarse refinement path**, not a new independent observation pool.
H0 and J0 use the same coarse profiles; H1, H2 and J use the same
continuous profiles. The quantile variants, joint inversion and B
re-pairing require no additional scans.

| Cohort | Events | Calibration levels × trials | Fresh and reuse checks × trials | Subspaces | Scans per refinement path | Both paths |
|---|---:|---:|---:|---:|---:|---:|
| Search | 24 | 11 × 40 | 2 × 40 | 2 | 24,960 | 49,920 |
| Confirmation | 20 | 11 × 40 | 2 × 40 | 2 | 20,800 | 41,600 |
| Total | 44 |  |  |  | 45,760 | 91,520 |

Per event/subspace/refinement path: (11 + 2) × 40 = 520.
Total: (24 + 20) × 520 × 2 × 2 = 91,520.
The planned 3,520 successful waveform arrays (1,760 EOB) and the
candidate attempt cap of 7,040 are unchanged. The engineering probe
does not add to the statistical sample.

With 40 trials per cell, the IID binomial standard error near 90%
is about 4.74 percentage points; this is **not** a 95% confidence
interval. The one-sided exact 95% upper limit for zero of 40 is
approximately 7.22% under the binomial model. The uncertainty and
all prespecified v0.3 reporting/interpretation rules remain unchanged.

## 2. Inputs and isolation

- Use the exact 24 + 20 historical cohorts in the read-only verified
  plan (SHA-256
  `4f95a4dc23600a70472b59e0cdb4ee749bbf3ee4c475ad7483fc150d877f7ec0`)
  and the completed readiness report (SHA-256
  `c3d1c70ce367ef730746e4a0c603ec82476b8b971ab6994564f8a863c5e9690e`).
  Verify source chain, historical Git tag, committed code bytes,
  protocol/manifest, cached basis hashes and recorded environment.
- Exactly one physical candidate per event: `calibration_XPHM[0]`.
  Index 0 is inside the previously reserved engineering positions 0–7.
  Candidate positions 8–47 are not generated, scanned or fitted. The
  previously frozen planner is used to verify **metadata** and candidate
  row/fingerprint identities; its PE table reads and hash reconstruction
  do not generate observations from any pilot candidate. No EOB is
  generated in this scan probe. The generation-capacity record remains
  the separate, limited three-event EOB/XPHM replay.
- Generate this already excluded XPHM waveform through the verified
  historical generator and project/cast as in the capacity implementation.
  Apply a fixed engineering time shift of +17 microseconds to the
  projected waveform. No random noise, Lambda injection or real strain.
  Use the same observation for every method, repeat and subspace of
  that event. The sentinel uses the same candidate, shift and exact
  projected/observation byte hashes in each isolated visit.
- The historical read-only loader rebuilds cached A/B estimators from
  verified Q, J, templates and whitening/calibration products.
  The original source strain access guards must be installed. No build,
  calibration-gate or on-source stage is called. No source/PE/cache
  files are written. One worker process visits one event at a time,
  with single-thread numerical-library environment variables set before
  imports. One full Scan matrix at a time; historical A/B estimators
  remain resident as in the old loader.
- The exact historical 321-point cohort grid is reconstructed from
  cached sigma_min; historical coarse refinement, the reviewed continuous
  refinement and the frozen Scan class are used. Scan matrix construction
  is part of the measurement, including the original large intermediate
  allocations. This is intentionally not an arbitrary smaller toy matrix
  on the laptop.

## 3. Fixed attempt schedule and engineering measurements

Three repeats × two subspaces × two refinements × 44 events = **528
raw engineering profile evaluations**. The longest matrix previously
identified by metadata is GW230627_015337, approximately 0.542 GiB;
the precheck verifies it remains the largest. It is the thermal
sentinel, scheduled at the beginning, after the first 21 other events,
and at the end. Each sentinel visit performs one repeat (four scans);
the other 43 events perform all three repeats in a single visit
(12 scans each). Thus 46 isolated visits, up to 46 XPHM generations
(44 unique engineering candidates), and exactly 528 scans, not 528 plus
extra thermal scans. The sentinel rebuilds the scan matrices and
candidate in each visit, so setup overhead is measured again.
The two refinement methods alternate order by repeat number.

Measure wall time of each refinement + residual stacking + original
raw scan multiplication; separately time loading/generation/init and
per-subspace Scan construction. Record the timings per scan, event,
subspace and method; median, nearest-rank p95, max, sum, and the sentinel
early/middle/late timing summaries and late-to-early p95 ratio.
Sentinel comparisons are practical timing drift checks, not CPU
temperature measurements or proof of the cause of slowdown. The probe
cannot reproduce multi-day thermal conditions exactly.

Check that each raw 321-point profile and corresponding residual is
finite and nonzero, fitted nuisance values finite, input bytes
unmodified, and all three repetitions of a fixed event/subspace/method
have identical profile SHA-256. Save only profile hashes and engineering
validity flags, not the profile values, fitted times/amplitudes, minima,
edge flags, coverage, H/J comparisons or inferred parameters. A hash
or repeat mismatch is a structural block, never grounds to select the
better-looking result. The repeated cases are not independent trials.

Record actual WSL /proc/meminfo before and after the probe; collect
worker peak RSS (Linux ru_maxrss in KiB) and monitor VmRSS every 0.2 s.
The frozen conservative worker RAM limit is 80% of initial available
WSL memory (at most 80% of total), with a 512 MiB remaining available
memory guard. Exceeding either limit, worker timeout, worker failure or
non-reproducibility blocks the probe. Worker peak RSS includes loading,
native waveform generation, estimator reconstruction and Scan setup.
Polling is not a guarantee of prevention of all instantaneous OOMs.
No parallel workers. Maximum 900 s per visit; maximum 7,200 s across
visits. No retry or fallback; retain completed visits and the last
active visit identifier on interruption/failure. An interrupted or
failed visit cannot be considered complete. Probe attempt 1 of 1.

## 4. Prespecified feasibility decision

Use **both** a pooled nearest-rank p95 and the sum of cell-specific
maxima to avoid hiding the largest cases in the aggregate tail.
The p95 of three repeat times is effectively their maximum. Let
P = 91,520 × pooled p95 seconds and
C = 520 × sum of the 176 event/subspace/refinement cell maxima.
For each event use the largest measured init plus both subspace setup
times across its visits. Let S be twice the sum of those event overheads
(a conservative allowance for two complete setups per event, including
the engineering input load/generation time). The planning estimate is

    T_scan = 1.25 × (max(P, C) + S).

The 25% margin and duplicated setup term are predeclared engineering
allowances, not statistical guarantees. Pilot code must subsequently
preserve the intended setup reuse and execution model; if not, re-review
cost. A complete probe with all 528 evaluations, all 176 bitwise
repeat cells, structural and memory checks, and T_scan <= 12 h may
be classified SCAN_PROBE_COMPLETE_CAPACITY_CRITERION_MET_REVIEW_REQUIRED.
If estimate >12 h then SCAN_PROBE_CAPACITY_BLOCKED_12H. Any other
failure is SCAN_PROBE_BLOCKED / incomplete. No shrinkage, adaptive
event removal, faster waveform fallback or silent budget expansion.

The operator's earlier read-only inventory measured 0.854 GiB principal
payload and a 0.542 GiB largest matrix. These are storage minima, not
peak memory. Historical coarse scaling gives 0.7508 h for 45,760
scans, not a benchmark of the corrected path. The earlier generation
planning estimate was 30.6717 h, from three events only. The proposed
36-hour generation + 12-hour scan envelope (=48 h) remains **unapproved**.
Even if the scan estimate meets the 12-hour criterion, a distinct
review must approve generation and scan budgets, available storage,
final implementations, realized waveform pools and full pilot
authorization. If an approved hard cap is later exceeded, block rather
than shrink the statistical study. No change to R0 or v3 stop verdicts.

## 5. Freeze, local reporting and authorization

Before execution, place this document and the script in the existing
engineering-only branch; SHA-256 manifest records both exact files.
Commit only the new specification, script and separate probe manifest;
do not rewrite the prior engineering manifest or historical tags. The
script checks that its bytes, the specification, manifest and frozen
support scripts match the committed Git blobs. Record the freeze
commit, original historical tag, input hashes, environment and
memory. Run self-test and precheck separately. A precheck success
does not execute the probe.

A new output JSON cannot have a result SHA-256 **before** its content
exists; the output path and no-overwrite rule are frozen instead.
Only an explicitly authorized engineering-only run may create the
report, outside source/PE/repository. After completion or failure, hash
the actual output JSON, archive it and its hash in a distinct local
record, and review. No push by the probe or freeze operation. No new
statistical execution or O4c access is authorized by this document.

Local implementation verification: synthetic toy self-test uses exact
frozen Scan/Network/ProfileScan definitions with small artificial
arrays and verifies deterministic repeats, scheduled counts and both
capacity-pass and capacity-block conditions, including a rejected
bitwise mismatch. Actual WSL historical pipeline, hardware timing and
memory performance are not yet verified by that self-test.
