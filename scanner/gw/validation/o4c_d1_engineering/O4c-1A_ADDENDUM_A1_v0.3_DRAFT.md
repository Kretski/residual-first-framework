# O4c-1A — Historical validation audit: Addendum A1
## Joint A/B calibration, waveform-pool separation and timing quantization

**Date:** 2026-12-20  
**Project:** residual-first-framework / O4c held-out transfer validation of the Lambda method  
**Parent:** O4c-1 protocol v0.2 (draft for review)  
**Version:** 0.3 (engineering evidence and attribution review)  
**Status:** DRAFT FOR REVIEW — NOT APPROVED FOR EXECUTION  
**Audit disposition under parent §10:** BLOCKED — HISTORICAL DIAGNOSTIC / QUALIFICATION REQUIRED

### Change record

Version 0.2 is preserved (SHA-256 `da36e2c17875ac553befae39d9e5ab5f5c530ed3836579d2a2b5ceb2bb727253`). Version 0.3 records the reported bounded reference timing diagnostic F03, updates source/grid verification, and links the proposed controlled historical pilot v0.3. It does not replace the parent protocol or authorize a statistical run. No historical tag or verdict is changed.

### 1. Scope and provenance

This addendum records static source inspection and readings of historical, already-produced synthetic/off-source audit records supplied from the local checkout:

`D:\research\rff_k4_b2_20261122_042506\residual-first-framework`

Historical references:
- `v1.0-stopped-0a`, `v2.0-stopped-0a`, `v3.0-stopped-0-edge` (unchanged).
- v3.0 stop commit: `a6486bd4fc2047224cf193773a021ee8cb005ba1`.
- Rule 0 record commit: `7183987172eecd9f4aa9e2894acd16b9e21cb2aa`.
- `scanner/gw/module3_run.py` Git blob at the stop tag: `bf4395ff13d8f99eccd9c2759d750ac6028012d0`.
- Frozen driver SHA-256 recorded in `scanner/gw/FREEZE_v3.0.json`: `0b125d9eea5271f2731d2dfc40c698c02bb4d356b9d5bfb95914ca9cee003735`; recorded combined code SHA-256: `5dba18e7e787f01528d833d20ee26386f5f18f6783f052621d92b2a785e26c4e`. The operator's read-only byte-level check resolved the tag and recomputed the Git blob, normalized driver SHA-256 and combined hash using the recorded v2 hash; all four checks returned true. This establishes consistency of those bytes with the frozen manifest, not by itself a complete environment or data-lineage audit.
- Supporting records: `MODULE1_DESIGN_v3.0.md`, `v3_rule0.json`, `v3_rule0.log`, `v3_gate.json`, `v3_belts.log`, and `v3_samples.log` under `scanner/gw/`.

No new simulation, O4c strain access, on-source computation, code change, Git commit or push was performed in this review. Prior historical secondary on-source analyses on O1–O4a are disclosed in the design. This audit is not proof of external independence or proof of the absence of all prior O4c exposure.

### 2. F01 — Joint A/B calibration mismatch (confirmed by static inspection)

In v3.0 `catalog_trials` (line 275 onward), the loop over A and B builds a separate random generator for each subspace (line 287), chooses a cross-set waveform (line 290), and produces separate trial data using `trial_data`. In `stage_rule0`, line 333 unions the two acceptance masks:

```python
inside |= (chi - chi.min()) <= b[f"cgrid_{wsp}"]
```

By contrast, the intended `stage_onsource` (line 488 onward) loads and whitens one observation per event, then passes that same `dw` to both A and B scans. Its line 515 unions the resulting masks. The real-data branch is guarded by the frozen-code and passing-gate requirements; static inspection does not execute it.

**Finding:** the joint distribution checked by Rule 0 does not reproduce the shared-observation joint distribution of the intended reported set. The marginal belt construction and the joint validation must be distinguished. A nominal 90% marginal set is not necessarily a nominal 90% union. If two marginal coverage probabilities are both 0.90 and their coverage indicators are independent, their union coverage is 0.99; the actual shared-observation dependence and coverage are not established by this illustration. Conservative union coverage may be intentional, but high coverage alone is not evidence of an informative or jointly calibrated set.

Historical Rule 0 at true Lambda = 0:

| Cohort | Nominal constituent belt coverage | Observed union: truth covered | Union touches grid edge | Edge gate limit | Outcome |
|---|---:|---:|---:|---:|---|
| Search | 90% | 396/400 (99.00%) | 359/400 (89.75%) | 1% | FAIL |
| Confirmation | 90% | 392/400 (98.00%) | 15/400 (3.75%) | 1% | FAIL |

The separate truth-coverage check uses the historical lower acceptance limit of approximately 0.861 for n=400; the edge criterion is a distinct 1% gate. A high union-coverage rate is not a substitute for edge integrity or informative intervals.

**Quantitative implication:** let E_A and E_B be the sets of trial indices experiencing an edge hit in the respective masks. With 359 union-edge trials, max(|E_A|, |E_B|) >= ceil(359/2) = 180, i.e. at least 45% of trials in at least one subspace. This alone is 45 times the 1% edge limit. The union operation can increase the maximum marginal edge rate by at most a factor of two. Consequently the mechanical union alone cannot explain the order of magnitude of the Search failure; at least one constituent already has substantial edge incidence. This bound does not determine the effect of replacing the validation with a shared-observation joint design.

At least 355/400 Search trial indices simultaneously contain the zero truth and reach an edge. This suggests poor interval informativeness and motivates examination of weak post-nuisance information, flat profiles and parameter scaling. It does not show that the masks cover almost the entire grid: a mask may be disconnected or extend only towards one side. Width, connectivity, both endpoint flags, and the full individual masks are required to establish that. F01 is a demonstrated design mismatch, not a proven causal explanation of the 89.75% rate.

**Search versus confirmation:** 359/400 versus 15/400 is an approximately 23.93-fold difference in edge frequencies, each measured at zero truth. These are distinct historical event cohorts (24 Search, 20 Confirmation), not successive scans of a common observation. In `cohort_setup`, each cohort obtains its own driver arguments and event list, takes the minimum event-level linear uncertainty s_min, and constructs the grid as round(arange(-half_width, +half_width, step), 6) times s_min; its cohort scale is sigma_cat = 1/sqrt(sum_i 1/sigma_i^2). The rule evaluates either endpoint of the corresponding Boolean acceptance mask. The source excerpt does not show a Search-result-dependent grid in Rule 0; the separate on-source branch requires the Search result to exist before Confirmation but does not read that result to set the grid in the inspected excerpt. The operator's D1 preflight reconstructed both 321-point grids from metadata: Search s_min=6.50797813376392e-11 m^2, sigma_cat=4.70405877391635e-11 m^2, endpoints +/-5.20638250701114e-10 m^2, dimensionless half-width 11.06785; Confirmation s_min=2.3373615185674e-11 m^2, sigma_cat=1.79929211975772e-11 m^2, endpoints +/-1.86988921485392e-10 m^2, dimensionless half-width 10.39236. The driver uses half_width=8 and step=0.05 in units of s_min. These are metadata-only reconstructions, not direct profile observations. The rates have comparable denominators but not necessarily equal physical grid spans or information content; the ratio is descriptive, not an isolated measure of a cohort effect.

The previous union helper existed in v1.0 and v2.0 (`module1_catalog.py`, line 112). The provided v1.0 `analyse` excerpt uses a single interval in its synthetic catalog evaluation; the existence of the helper alone does not establish that the earlier tests suffered the v3.0 joint mismatch. No reinterpretation of earlier coverage verdicts is made.

### 3. F02 — Waveform sample overlap (confirmed index arithmetic)

The v3.0 driver uses `N_TR=400`, `N_SET=400`, and `N_EOB=200`. The belt call uses shift 0 and the Rule 0 check uses shift `N_TR // 2 = 200`. The selector `trial_sample` (line 238 onward) computes `m = (j + shift) // 2` and uses `m % N_EOB` for successful odd EOB trials or `m % N_SET` for XPHM.

| Pool (within one event and subspace) | Belt candidates | Rule 0 candidates | Shared candidate indices |
|---|---|---|---:|
| XPHM, even trials before fallback | 0–199 | 100–299 | 100/200 (50%) |
| EOB, odd trials before fallback | 0–199 | 100–299 modulo 200 | 200/200 (100%) |

Invalid EOB samples fall back to XPHM and invalid XPHM positions are advanced until usable; the table establishes overlap of candidate indices, not exact realized membership after such fallbacks. For fully successful EOB pools it is exact. The sample-generation record and pre-freeze amendment `4a09dc206f96ce2661c6af5606a06b3601511848` also document varying EOB availability. The frozen procedure must retain the historical FAIL; this finding is not itself proof of bias direction or of the cause of the earlier EOB coverage failures.

The separate noise seed offsets (+300 for belts, +500 for Rule 0) do not make waveform pools disjoint. Conditional performance on reused waveform draws may be optimistic as an assessment of generalization to fresh draws; the direction and magnitude for these exact gates have not been established. F02 does not explain the earlier undercoverage, nor change the historical verdicts. The schedule also uses event ordinal rather than an explicit cohort identifier, so future qualification must verify stream identity across cohorts rather than assuming it.

v2.0 `module2_run.py:event_trials_v2` uses `L[(j + shift) % nD]` with `D_SHIFT` for checking. This establishes a cyclic reuse mechanism. The values of `D_SHIFT`, `nD`, and actual belt/check trial lengths were not confirmed in the provided excerpt; exact overlap in v2.0 is therefore unresolved. v1.0 uses a different, noise/calibration-only construction in the inspected function; F02 is not established for v1.0. In particular, v1.0 EOB 0.833 and v2.0 EOB 0.849 remain their original recorded outcomes.

### 3.1 F03 — Time-grid quantization on a noiseless reference (reported engineering measurement)

On 20 December 2026 the operator reported the completed `D1A_readiness_v1.json` (739,477 bytes, local modification time 14:07:32). Its status was `D1A_TIMING_AND_PREFIX_REPLAY_COMPLETE_REVIEW_REQUIRED`. The report bytes, explicit empty blockers array and lineage remain to be verified before a repository record. The reviewed implementation `d1a_readiness_v1.py` has SHA-256 `702ccac4e548019da80cc39a056b48f19a89834edc3bb2c200e01d6066fd36b4`. Its source defines the limits before the reported execution: absolute whitened residual <=0.1 AND relative whitened residual <=0.001; proposed delay error <=0.1 microsecond. The historical function is extracted from the frozen source, with a 50 microsecond time step and +/-0.1 s range. The proposed function retains the global coarse choice, then performs one bounded continuous local optimization within one coarse step; it retains the common complex amplitude and original range.

Each of 44 historical reference waveforms is shifted by 0, +/-10, +/-25 and +/-50 microseconds without added noise or Lambda injection. No event strain is required. Reported outcomes:

| Measure | Historical coarse | Proposed continuous |
|---|---:|---:|
| Meets both fixed residual limits | 132/308 | 308/308 |
| Outside either residual limit | 176/308 | 0/308 |
| Maximum absolute whitened residual | 0.6830149404924493 | 4.02205576185332e-7 |
| Meets proposed delay limit | Not a historical gate | 308/308 |
| Maximum proposed delay error (microseconds) | Not reported here | 9.08230487362281e-5 |

**Finding:** coarse timing quantization demonstrably leaves avoidable residual on this bounded reference-only exercise. This is a separate observed implementation weakness from F01/F02. The continuous test is a numerical correctness check with a known answer, not evidence that the full noisy estimator improves, not a coverage or detection-power result, and not an independent experiment on 308 different physical signals. It does not establish a causal contribution to historical 89.75% edge incidence. Fixed reference shifts are seven repeated engineering cases per event, not independent samples for binomial statistical inference. The stop verdict remains unchanged.

The preceding raw EOB convergence FAIL is retained; subsequent narrow Nyquist replay and three-pair phase diagnosis do not authorize a per-waveform alignment or a new numerical convergence claim. A paired noisy diagnostic with separate calibration of coarse and continuous refinements is proposed, not executed.

### 4. Available evidence and limits

The stopped tag and the checked local `scanner/gw` subtree contain `v3_belts.log`, `v3_rule0.json`, and `v3_rule0.log`. No individual saved check curves or per-subspace acceptance masks were found by the filename-bounded inventory there. `stage_belts` writes grid and critical-value arrays, not check curves; `stage_rule0` writes only aggregate coverage and edge fractions. Other archives, including the original Linux run directory, have not been exhaustively located. Thus no offline per-subspace edge decomposition was performed.

The whitening code maps infinite effective PSD arising from zero weight back to a zero weight; the warning alone does not establish a numerical fault. The v3 synthetic trial-data function generates noise in whitened coordinates. A full numerical audit of every downstream path was not performed. The exact cause and relative contributions to the historical edge failure remain undetermined.

### 5. Proposed G0 additions for any future execution specification

- Check calibration and confirmation realization manifests for intersection of unique waveform/sample IDs (including fallback identities), calibration/noise realization IDs and RNG stream IDs. Where new posterior draws are required, separate draw IDs; shared fixed truth-grid values are intentional, not leakage. Domain-separate streams by cohort, event, stage, scenario and trial. Hold-out data must be inaccessible to threshold selection.
- Use one generated observation per synthetic trial, passed through all subspaces and processing stages that the declared on-source estimator uses. Verify matching immutable input hashes for A and B at the common observation boundary. Ensure that processing does not mutate the observation unexpectedly. Add an automated empty-intersection test for actual (event, subspace, waveform ID) keys, including fallback identities, across calibration and confirmation; also check disjoint underlying waveform IDs across subspaces when a common held-out pool is required. If the subspaces require cross-fit waveform pools, design a common held-out trial pool excluded from both fitted bases; do not silently reuse the original opposing-base pools as independent confirmation.
- Define and calibrate the actual reported set or test statistic at the declared joint level. Fix a one-parameter common quantile level or a single joint statistic with a precise inversion/tie rule before calibration; do not select separate b_A and b_B from an underdetermined coverage constraint after observing results. Report marginal and joint coverage, individual acceptance masks and endpoint flags for A and B and their union, interval width and connectivity, empty/disconnected sets, profiles and identifiability. Preserve all frozen thresholds until a separately approved specification defines any replacement.
- Record independent calibration and confirmation results, exact seed/pool manifests, code hashes and all failed attempts. No outcome-dependent fallback to XPHM-only confirmation, no post-result grid expansion, and no retry-until-pass procedure.

### 6. Parent protocol §10: status after Addendum A1

These IDs refer to the actual six O4c-1A exit criteria in the parent v0.2 protocol, not to this addendum's finding numbers. No item is marked READY merely because a historical source excerpt has been inspected.

| ID | Status | Evidence and remaining blocker |
|---|---|---|
| A1 — historical lineage and candidate | PARTIAL | Stop tags and v3.0 results verified from supplied local records; v2.0 Rule 0a primary record gives EOB 299/352 = 0.849; v1.0 0.833 is confirmed as the comparison in that record, not from its complete native score table. Secondary XPHM-only record needs full provenance. v3 driver/blob/combined-with-recorded-v2 hash checks passed; no qualified immutable candidate. |
| A2 — code/config/dependencies and physical conventions | PARTIAL | v3.0 driver, refinement chain excerpts, grid scaling and f^3 phase located. Full code/config/dependency identity, coefficient units, cosmology, Fourier sign, and independent reference checks remain unresolved. |
| A3 — historical edge cause and G1 policy | PARTIAL / BLOCKED | F01 and F02 established by inspection; F03 bounded reference timing result reported. Cohort grids reconstructed from metadata; at least one Search subspace has >=45% edge incidence. Joint effects, individual masks and profile/information diagnosis unresolved; no independently qualified candidate or prospective G1 policy. A separate historical-only diagnostic plan is required. |
| A4 — waveform scope and robustness | OPEN | Legacy XPHM and SEOBNR families and generation failures identified; exact supported truth/fit matrix, independent pools and mandatory qualification remain unverified. No XPHM-only fallback. |
| A5 — access and segregation | OPEN | Bounded local TriAxis audit found preregistration/code and an empty temporary directory but no completed O4c result; transient downloads or previous exposure cannot be excluded. Signed declaration, separate custodian, enforceable paths/accounts and boundary verification pending. |
| A6 — local tier, ledger, feasibility and uncertainties | OPEN | Parent proposal is local alpha=0.01, no event-family discovery. Exact cohort/segment criteria, mandatory-cell block capacity, uncertainty bounds and review/freeze remain pending. |

### 7. D1 planning prerequisites (not an execution design)

- State the target joint coverage and the one-dimensional calibration rule before any calibration or confirmation outcomes are available. Record a fixed attempt budget; the statistical pilot and revised budget require separate approval.
- Pool capacity: reproducing the v3.0 sampling count of 400 trials with half EOB per stage, without recycling a successful EOB waveform within or across the two stages, requires at least 200 usable EOB draws per stage (400 total) per relevant event/pool before reserves and common-pool requirements. This lower bound is conditional on that example allocation, not an approved D1 count. The existing N_EOB=200 cannot meet it. Quantify failed-generation reserve, actual unique posterior availability including both fitted bases, independent backgrounds, and generation plus fit runtime on the intended hardware before choosing the count. The historical Rule 0 event timings total about 8.5 hours for 44 events, 15 truths, 400 trials and two subspaces; this excludes other stages and is not a D1 runtime prediction.
- Do not use O4c to develop or tune D1. Preserve all historical STOP decisions and require a new version, review and separate authorization. A diagnostic result on viewed historical material cannot qualify the held-out O4c data by itself.

### 8. Disposition and next step

Historical v1.0/v2.0/v3.0 STOP records, R0/BEC and Design v2.1 remain unchanged. The O4c-1B execution stage remains blocked. F01 and F02 are static findings; neither has yet been quantified in a new statistical experiment. F03 is a bounded engineering finding, with the supplied local result pending byte/lineage checks. The D1-A pilot v0.3 proposes paired controls for time refinement, quantile rule, A/B coupling, joint calibration, and intentional waveform reuse; no isolated cause of the historical edge failure is claimed. Other O4c-1A operational requirements, including exposure declaration, custodian/separation, independent background capacity, and physical/convention checks, remain subject to the parent protocol.

A separate historical Diagnostic D1-A v0.3 is proposed for review, with a pre-frozen design, declared attempt budget, disjoint realized pools and shared-observation calibration. Distinct posterior rows are not proof of IID sampling. It must remain distinct from the O4c held-out dataset and the historical versions. The present addendum does not authorize implementation, simulation, data access, unblinding, approval of a new protocol, or publication.

**Conclusion:** the historical procedure cannot yet support a qualified conclusion on the measurability of Lambda. This is neither a detection nor an exclusion of Lambda, and does not establish that the physical parameter is inherently unidentifiable.
