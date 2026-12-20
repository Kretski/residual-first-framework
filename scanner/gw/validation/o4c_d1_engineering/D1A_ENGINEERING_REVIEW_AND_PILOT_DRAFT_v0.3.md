# O4c-D1-A — engineering readiness review and controlled historical pilot proposal v0.3

**Date:** 2026-12-20  
**Status:** ENGINEERING REVIEW / PILOT DRAFT — no statistical execution authorized  
**Historical decision:** v3.0 STOP retained; raw EOB convergence FAIL retained  
**Parent:** O4c-1 protocol v0.2; O4c-1A Addendum A1 v0.3 draft; D1 historical diagnostic draft v0.1
**Previous draft preserved:** v0.2 SHA-256 `812db3920bdd036cb62b3079383be15cc9d6013271444a1525962f1f1210c234`  
**Historical immutable reference:** `v3.0-stopped-0-edge` at `a6486bd4fc2047224cf193773a021ee8cb005ba1`  

## 1. Engineering evidence

Reported from the operator's PowerShell extraction of the completed
`D1A_readiness_v1.json` on 2026-12-20. The full machine-readable record
and its SHA-256 must be checked locally before a repository record is made.
No new independent execution on these data is claimed by this document. In particular, the second invocation refusing to overwrite the existing report is expected protection, not an additional successful run. Confirm the original report byte hash, exact status, explicit empty blockers array and lineage before recording it.

| Quantity | Observed |
|---|---:|
| Events completed / planned | 44 / 44 |
| Known reference-shift cases completed / planned | 308 / 308 |
| Historical coarse refinement within residual limits | 132 / 308 |
| Proposed continuous refinement within residual limits | 308 / 308 |
| Proposed refinement within delay-error limit | 308 / 308 |
| Historical C/E/F/G prefix conditional reconstruction | 44 / 44 |
| Prefix generation attempts | 1,408 |
| Reference generations | 44 |
| Maximum historical absolute whitened residual | 0.6830149404924493 |
| Maximum proposed absolute whitened residual | 4.02205576185332e-7 |
| Maximum proposed delay error (microseconds) | 9.08230487362281e-5 |
| Elapsed seconds | 207.699 |
| Reported blockers | none shown |

The reference-only test used a noiseless synthetic copy of the historical
reference waveform, translated by 0, +/-10, +/-25 and +/-50 microseconds.
It used the original coarse time grid and a fixed local continuous
refinement within one coarse grid step; the original time search range
and common complex amplitude convention were retained. This is not a
full-pipeline test with general signals, noise or nonzero Lambda. The earlier readiness source fixed the 50 microsecond step, residual limits (absolute <=0.1 AND relative <=0.001), and proposed delay-error limit <=0.1 microsecond. The 176/308 historical misses are F03: coarse timing quantization on bounded noiseless reference shifts. Success on the known-answer continuous test is expected if the implementation is correct; it is not proof of improved inference in noise.

The preceding EOB capacity replay recovered 28/28 former failures and
reproduced 32/32 former successes in the 60-case engineering probe.
The original unaligned EOB sampling-convergence screen returned FAIL: zero of 12
pairs met both prespecified limits. A subsequent three-pair
diagnosis found that common time/phase alignment explained approximately
99.78% to 99.99999964% of squared discrepancies. The initial raw FAIL is
not changed. No post-hoc per-waveform alignment or estimated EOB-specific
delay is used in the pilot.

The pool replay counted 32 returned historical-prefix candidates per
event under the verified current recorded environment. This supports
exclusion of the reconstructed historical C/E/F/G prefix from the
candidate ledger. It is not an immutable archived list of originally
used rows, proof against every past exploratory use, or proof that
posterior draws from a shared PE analysis are IID. Actual usable
waveform realization identities and their disjointness remain to be
verified in the generation-only stage.

## 2. Scope and preserved decisions

D1-A is a **post-failure, historical-only synthetic diagnostic**, not
qualification of a physical claim. Retain the 24 Search and 20
Confirmation event/label lists, original 321 grid locations per cohort,
historical reference and fitted A/B bases, population construction and
source provenance. The cohort-specific grid is reconstructed exactly
from the historical minimum event-level linear uncertainty as in
module3_run.cohort_setup. No grid enlargement, reclassification of
old STOP results, data-dependent event deletion or XPHM substitution
for a missing EOB cell.

No on-source historical strain, O4c data, O4c event selection, or
TriAxis data may enter. PE-derived reference waveforms, historical
PSD/calibration products and posterior samples are permitted only
through the previously reviewed historical-only allow-lists.
No simulation until generation provenance, capacity and an executable
protocol are frozen and explicitly approved.

## 3. Proposed reduced pilot budget (decision required)

The v0.1 draft proposed 200 trials per truth. This v0.3 draft retains the v0.2 proposal of
**40 trials per truth**, before any D1-A statistical simulations,
because EOB generation is the main capacity risk. This is a new,
smaller diagnostic design and is not a relaxation of the eventual
statistical qualification gate.

| Item | Proposed count |
|---|---:|
| Historical events | 44 |
| Trial families per event | 2 (XPHM, EOB) |
| Separate pools per family | 2 (calibration, check) |
| Required usable waveforms per event/family/pool | 20 |
| Minimum realized waveform arrays | 3,520 |
| Of which EOB | 1,760 |
| Calibration truth levels | 11 |
| Calibration catalog trials per level and cohort | 40 (20/family) |
| Fresh check trials at zero per cohort | 40 |
| Intentional reuse check trials at zero per cohort | 40 |
| Coarse calibration scans: 44 x 2 x 40 x 11 | 38,720 |
| Coarse fresh and reuse null scans: 44 x 2 x 40 x 2 | 7,040 |
| Continuous calibration + fresh + reuse scans | 45,760 |
| **Total event/subspace scans** | **91,520** |

The 40 trials per cohort/truth comprise 20 per family. Reusing these
waveforms across truth levels is intentional. The two refinement
paths are evaluated on the same observations; quantile variants,
joint inversion and B re-pairing reuse the saved profiles, requiring
no further scans. These counts supersede v0.2's 49,280 scan estimate.
One completed statistical launch is the entire D1-A pilot budget
(attempt 1 of 1, proposed). Deterministic checkpoint recovery using
the same frozen inputs, run ID and stream keys may resume incomplete
work but may not regenerate a completed draw. Failure, interruption
or an infeasible pilot is recorded. Any redesigned study needs
separate review and authorization and an explicit attempt history.

Even zero edge hits in 40 independent Bernoulli trials gives a
one-sided 95% upper bound of about 7.22% before multiplicity. With
40 trials, calibration quantiles are noisy (the illustrative IID
binomial standard error at 90% is about 4.74 percentage points; this
is not a confidence bound on the threshold). Neither exact joint
calibration, the 1% criterion, nor population IID is established.

### 3.1 Capacity decision — pending, no generation authorized

Read existing per-attempt timings from the original 60-candidate
probe and its corrected Nyquist replay, including failed attempts,
retry factors and overhead. Calculate by waveform family and event:
count, validity, min/median/mean/p90/max candidate wall time, total
time and failure/retry counts. These measurements cover three cases
only and are not an upper bound on the remaining 41 events. The
60-candidate replay elapsed 990.743 s in the supplied report; aggregate
elapsed time alone does not determine the family-specific cost.

The proposed acceptance estimate for serial generation is
1.25 x (3,520 x observed EOB p90 + 3,520 x observed XPHM p90)
seconds, using the corrected replay per-candidate elapsed times
(including retries), nearest-rank p90. The 25% margin is an explicit
planning convention, not a probability guarantee. Also report
minimum success-count cost using 1,760 of each and measured means,
and the candidate-timeout envelope. For up to 3,520 EOB candidates
there may be up to 10,560 individual EOB factor calls. The illustrative
10–50 s values from v0.2 are not an approval basis. Establish hard
candidate and overall execution timeout, sufficient host and WSL
disk/RAM, intended storage estimate, and a separately justified
runtime estimate for 91,520 profile scans before approval. Do not
infer a continuous-refinement scan time from the 308 timing tests.
If the planning estimate exceeds the proposed 24-hour generation cap,
or resource evidence is incomplete, status remains CAPACITY BLOCKED;
either explicitly approve a different cap before generation or
retain the stop. No selection of cheaper events, silent budget
reduction, or additional benchmark execution is authorized here.

## 4. Generation-only freeze (must precede simulation)

- Reuse the verified candidate ledger bytes. Exclude positions 0–7
  within each of the four candidate lists for **all** events because
  initial probe/diagnostic cases are already engineering-development
  material. This exclusion is a prospective design choice, not
  selected by Lambda outcomes.
- Traverse candidate indices 8–47 inclusive, in fixed order, per
  event/family/pool; retain the first 20 usable distinct projected
  waveform vectors, never after inspecting fit results. At most 40
  candidate attempts per cell; at most 7,040 candidate attempts total.
  If fewer than 20 survive any cell, block the pilot. No fallback to a
  different posterior label or waveform family.
- Use the exact historical XPHM generation and same narrowly scoped
  EOB Nyquist retry policy verified by the earlier engineering work.
  Fix its implementation/hash, allowed exceptions and maximum
  factors (1, 2, 4) before attempting generation. Record every
  attempted factor and failure. Do not select EOB sampling factors using
  Lambda inference or use per-waveform post-hoc phase/time alignment.
- Capture historical source/PE/cache/ledger hashes, exact physical
  parameter fingerprints, posterior row IDs, event/label, pool,
  candidate index, actual generating model and settings, factor,
  and frequency-grid/whitening/calibration provenance. Save actual
  finite, nonzero whitened complex arrays (canonical complex64)
  and exact byte hashes. Re-check hashes at read time.
- Check candidate row and parameter identities against the
  excluded historical prefixes/reference, and cross-pool identities
  within each event. Also check realized waveform hashes across
  calibration/check and model pools. Identical realized arrays in
  different candidate pools are rejected before simulation
  (no claim of physical inequivalence follows from unequal hashes).
  A deterministic duplicate/failure policy and denominator are frozen.
- Record provenance of documented prior sample use, limitations of
  conditional replay, and the absence of an IID guarantee. Do not
  claim independent PE datasets. Before a scientific gate, obtain
  an appropriately justified independent, held-out waveform/noise
  design, addressing posterior dependence as needed.
- Archive the realized manifest and payload inventory with hashes.
  No simulated scores calculated while generation is in progress.
  Retain generated data locally; no publication of PE or strain files.

## 5. Proposed controlled statistical diagnostic (not yet executable)

### 5.1 Common observations and computation

Freeze the original coarse refinement (50 microsecond step, +/-0.1 s)
and the reviewed continuous candidate in d1a_readiness_v1.py, SHA-256
702ccac4e548019da80cc39a056b48f19a89834edc3bb2c200e01d6066fd36b4.
The latter uses the original global maximum and one bounded local
refinement; preserve its exact amplitude convention and deterministic
fallback. No externally imposed waveform-specific time or phase
alignment. Run **both** refinement paths over every calibration and
check observation, for both A and B. Freeze common historical
injection, whitening, Gaussian/calibration draw, profile and
catalog-grid conventions as in §2. Use deterministic float64
accumulation and the historical chunked scan; verify parity of
the frozen coarse path against the original code using synthetic
fixtures before execution.

Calibration truths in catalog sigma units, fixed order:
0,+0.5,-0.5,+1,-1,+2,-2,+4,-4,+8,-8. Reconstruct original cohort
grids, snap with historical first-minimum convention, verify no
duplicate/clipped truths. In every 40-trial cell use even trials
XPHM and odd trials EOB, within-family index floor(j/2). Each event's
40 calibration waveforms are reused across truth levels by design.
Check uses 40 fresh draws; the intentional-reuse control uses the
corresponding 40 calibration waveform IDs at zero with new noise
relative to calibration. Fresh and reuse check share the *same*
noise/calibration realizations to isolate the waveform selection
as far as possible. They are paired diagnostics, not two independent
confirmation datasets. Distinct calibration and check waveform
IDs and random streams are mandatory except for the declared reuse
control, which is not confirmation.

New master seed 20261220, PCG64DXSM / SeedSequence:
[master_seed, 0xD1A, cohort_index, stream_stage, truth_index,
 event_index_within_frozen_cohort, trial_index, domain_index].
Cohort Search=0/Confirmation=1; stage calibration=0/check-pair=1;
truth slots 0–10 as above (check-pair uses 0); domain gaussian=0,
calibration=1. Generate each unique stream only once, record the
noise and calibration realization hashes; intentional sharing
between the paired check variants and between all processing arms
is expected, not a seed collision. Validate enumerated keys and
disjoint calibration/check noise streams, and matching immutable
observation bytes A/B. No subspace-specific noise RNG. Simulation
noise in whitened coordinates and the original calibration model
remain unchanged. All outputs are synthetic and historical-only.

For each refinement path r (coarse C or continuous T), form catalog
chi2 profiles by summing event curves first, then subtracting the
minima separately to obtain q_A^r, q_B^r. For marginal union U,
estimate each marginal truth statistic's 90% quantile on the 40
calibration trials independently for each truth level; interpolate
thresholds with historical crit_interp. Accept grid positions if
q_A <= b_A OR q_B <= b_B. For the joint minimum M, define
q_J=min(q_A,q_B) pointwise *after* separate minima, calibrate that
single statistic at the true grid location, interpolate with the
same rule, invert q_J <= b_J. This is a predeclared one-parameter
joint rule, not a search over two thresholds. Use NumPy's explicitly
specified 'linear' or 'higher' method as assigned below. Preserve
endpoint interpolation and first-tie conventions; preserve empty
and disconnected masks as returned, with no filling or expansion.
All calibrations are performed on their own path/statistic; no
retuning on check outcomes.

### 5.2 Fixed arms and attribution

| ID | Time refine | Quantile | Reported set | Calibration / check |
|---|---|---|---|---|
| H0 | Historical coarse | linear | Marginal union | Shared observations; fresh disjoint check |
| J0 | Historical coarse | linear | Joint minimum | Same observations as H0 |
| H1 | Continuous | linear | Marginal union | Same observations as H0 |
| H2 | Continuous | higher | Marginal union | Same observations as H1 |
| J | Continuous | higher | Joint minimum | Same observations as H2 |

All five arms are evaluated with both fresh and intentional-reuse
check pools using their already frozen thresholds; only the named
contrasts below are interpretation targets. H0 is a **historically
matched refinement/quantile/union comparator on a corrected pool
design**, not an exact replay of v3.0. The historical code used
different observations for A/B, cross-basis waveform samples,
overlapping pools and EOB fallback. Those are not silently restored.
H0 cannot by itself establish the cause of the archived 359/400.
Add a descriptive H0-U control: cyclically re-pair B's cohort profile
with trial (j+20) mod 40 within each truth/arm, preserving family.
Marginal calibration quantiles do not change under this permutation;
do not re-calibrate with fresh random draws. Re-pair fresh check
profiles and keep H0's marginal thresholds; this is a proxy for
unpaired A/B observations, not the original joint population.

| Prespecified paired contrast | Question / isolated design factor |
|---|---|
| H0-U fresh vs H0 fresh | Effect of deterministic unpairing on the marginal-union result (F01 proxy) |
| H0 fresh vs J0 fresh | Marginal union versus joint calibration at fixed coarse refine and linear quantile (F01) |
| H0 reuse vs H0 fresh; J reuse vs J fresh | Intentional waveform reuse sensitivity at fixed thresholds and matched check noise (F02) |
| H0 fresh vs H1 fresh | Timing refinement with separately calibrated thresholds, same observations (F03) |
| H1 fresh vs H2 fresh | Quantile rule effect at fixed profiles |
| H2 fresh vs J fresh | Joint calibration at fixed continuous refine and higher quantile (F01) |

The H0/history comparison is context, not a causal contrast.
High H0 edge incidence on fresh pools would show reuse is not
necessary for high incidence in this pilot. Low H0 does not prove
that F02 caused the previous failure: pooling, coupling, trial
counts and realized population differ. Even an intentional reuse
contrast measures conditional sensitivity to these pools, not
bias direction for the historical runs. H0 versus J changes several
factors and is not an isolated F01 test. H0/J0 and H2/J provide
the controlled joint-calibration contrasts. Interactions between
factors can remain and are not attributed by summing contrasts.

### 5.3 Fixed interpretation table (descriptive; decision required)

Report counts and denominators per cohort, arm and family (20 or 40);
two-sided 95% Clopper–Pearson intervals for binomial proportions,
explicitly as binomial-model reference intervals unless independent,
identically distributed trials are established. Balanced fixed
waveform-family mixtures, repeated truths and posterior dependence
mean those assumptions may not hold for pooled counts. No new
confirmatory p-values. For paired edge and truth-inclusion outcomes
report both discordant counts, their sum and signed rate difference
(b-c)/40; do not use separate marginal intervals as an interval for
the paired effect. Report descriptive common-noise contrasts.

Proposed reporting bands, fixed before simulation: high edge incidence
>=50% (>=20/40); low <=10% (<=4/40); between these values intermediate.
A magnitude <15 percentage points (<6/40) is unresolved at this
pilot resolution; >=15 points is a material descriptive effect and
>=30 points a large screening effect, not statistical significance.
These are planning conventions, not physical thresholds or replacement
gates. Report all prespecified contrasts for both cohorts, including
opposite directions. No choosing a favorable family or result.
Order of disposition: structural failure first, then evidence of
remaining high edge incidence (candidate J), then the pilot bands.

| Predeclared outcome | Interpretation and next action |
|---|---|
| Any required structural check, lineage, cell, capacity or completeness failure | BLOCKED / INCOMPLETE; retain all outputs; no tuning or O4c |
| H0 high on fresh pools | Reuse not necessary for high incidence in this pilot; inspect frozen q profiles, density/occupancy and post-nuisance information |
| H0 low on fresh pools | Historical edge rate not reproduced by this control; cannot assign cause without paired comparisons |
| Material change in a named contrast | Evidence of conditional sensitivity to that design factor; record direction, magnitude, discordances and uncertainty; not a historical causal fraction |
| J high in either cohort, or J loses truth coverage (<32/40 in either cohort) | Candidate requires further work; no D1-B qualification proposal based on this design |
| Both cohorts J low, and >=32/40 truth coverage, no structural failure | May propose separate D1-B qualification design; not a gate PASS; must justify full-scale coverage, precision, power, waveform robustness and independent pools |
| Other J results or effects below 15 points | Unresolved; no automatic continuation to D1-B and no O4c access |

The 32/40 screening floor is merely a coarse pilot triage rule, not
nominal 90% calibration acceptance. Overcoverage, empty/disconnected
sets and occupancy are reported for all arms even in the last
favorable case. A low edge fraction by itself can be meaningless if
the set is too narrow or empty. No official historical threshold
is changed. The 1% gate cannot be certified with this trial count.

### 5.4 Required saved evidence

Keep per-event and trial profile bytes, observation and stream hashes,
truths, waveform IDs, masks, calibrated thresholds, per-subspace
left/right/either edge flags, union/joint flags, zero inclusion,
emptiness, connectivity, interval extent and occupancy, timing and
complex-amplitude fits, resource use and errors. Use the same frozen
calibration truths and q definition for each arm. Verify that grid
integrity, common observation, disjointness and prescribed row
count hold before inference. No unit-test failure is bypassed.
Original v3.0 archived summaries are not overwritten. The full
statistical script and its tests do not exist as qualified evidence
until separately reviewed and frozen.

## 6. Repository record and remaining approval boundary

A separate **local** version-control record may preserve the
engineering evidence, code snapshots, selected result summaries/full
audit reports and their hashes. Retain all historical STOP tags and
avoid altering historical source files. This draft carries no grant
to push publicly or to access O4c data.

Before D1-A execution: approve the 40-trial design, expanded paired
scan budget, candidate cap, measured storage/compute budget and generation-only implementation;
review full local audit provenance; freeze actual successful
waveform manifests; test/verify statistical driver with synthetic
unit tests; freeze the final executable specification and approve a
separate run. Do not commit the superseded v0.2 as the current
pilot specification. The engineering record may be prepared separately
after hashes and whitelist are verified; no Git write or push is
authorized by this draft. The scientific verdict remains BLOCKED until D1-B and
the parent protocol allow a held-out O4c application.
