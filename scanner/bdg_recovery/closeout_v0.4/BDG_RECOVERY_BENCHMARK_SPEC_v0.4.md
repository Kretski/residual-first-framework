# BDG-R — Quantitative curvature recovery from exact two-band BdG dispersion

Date: 2026-12-26 | Version 0.4 | FINAL PRE-FREEZE REVIEW DRAFT — NOT FROZEN / NOT APPROVED FOR EXECUTION.

Revision record (pre-execution internal methodological review, not independent external approval):
- Remove truth-dependent SEM, which could encode the free sound speed.
- Disambiguate dependent synthetic datasets, estimator diagnostics, failure accounting and decision ladder.
- Specify numerical and deterministic self-test requirements. No stochastic test results were consulted.

v0.1, v0.2 and v0.3 remain historical drafts. v0.4 supersedes v0.3 only after review/approval; no version authorizes execution.

v0.3 follows the supplied second-AI methodological review (2026-12-26). The reviewer predicted R3 poor coverage and R5 near 95% coverage from noiseless projections before any stochastic execution. The deterministic prediction is recorded in section 4a, including an independently recalculated Gaussian contrast formula. All original 27 cells, primary decision cells, thresholds and verdict ladder are unchanged. Add only secondary power-resolution cells with independent streams (section 3a), plus diagnostic implementation checks and efficiency reporting. This is motivated by informativeness beyond the high-SNR primary cells, not by changing a predicted verdict. No Monte Carlo outputs have been viewed. No claim of prospective blindness to the expected statistical result.

v0.4 records the supplied second-AI review of v0.3 before any stochastic execution. The deterministic oracle table and predicted verdicts were confirmed by the reviewer. Independent exact binomial verification: with a true 5% FPR, the two-sided 95% Clopper-Pearson upper bound <=0.07 permits at most 117/2000 false detections. P(X>117)=0.0388543861; the probability of at least one such failure among the three independent primary null cells is 0.1120928253 per estimator. At N=5000 the maximum is 314, P(X>314)=0.0000266764 and the three-cell probability is 0.0000800271 (0.0080027%). This is the FPR gate alone, not the combined control-failure probability; R3/R5 share noise and are not independent. For comparison at N=2000, changing the threshold to 0.075 or 0.08 gives three-cell risks 0.0127181855 and 0.0005327219. The alternative of relaxing thresholds is rejected. Increase only the primary strict-null replication counts, preserve original seeds/first 2000 vectors, keep all nonzero-law samples and every numerical gate unchanged. This design correction addresses accidental control failure under the exact null, not the expected R3/R5 scientific outcomes. Correct the last rounding entry, add secondary analytical power/coverage predictions and pin software versions. No stochastic outcomes consulted.

## 1. Motivation and frozen boundary

B2, tag k4-recovery-b2-result-v4, commit edaf625db72b74d01442abd7bd3f1e350bae3845, reports V4: detection, sign and shape, not quantitative. Its 5,900 synthetic trials include pure shapes and exact stiff-string dispersion. Null detections 0/2000; for the target signs 500/500 detections and correct signs each; stiff-shape recovery 600/600. C4 failed: coverage 0/100 for each sign in the exact-law decision cells, despite comparatively modest coefficient bias. This is a declared model-misspecification limitation, not a bug or permission to revise B2.

Source: https://github.com/Kretski/residual-first-framework/blob/k4-recovery-b2-result-v4/scanner/piano/k4_recovery/B2_RESULTS.md (read-only review, no rerun). B2 tested a time-series piano pipeline. BDG-R starts at dispersion-point level, NOT at audio/time-series extraction; it is a separate synthetic benchmark of the residual-projection principle and an extension candidate. No claim that BDG-R qualifies the unchanged full piano scanner, Shammass R1, GW analysis or real instruments. Keep B0/B1/B2, their code, outputs and tags untouched. Record any adapter or new estimator in a new directory outside the frozen path. For a claim of literal pipeline transfer, a separate verified adapter and numerical regression against the frozen code would be necessary.

## 2. Truth generator

Use N3/N5, ideal homogeneous two-component Raman-SOC GP model, symmetric equal repulsive interactions, zero detuning, single minimum. x=Omega/(4 E_R), gamma=gn/E_R, q=k/k_R, s=q^2, z=(hbar omega/E_R)^2, lambda=Lambda_disp k_R^2.

    A = 16*x^2 + (2*gamma+8*x+8)*s + 2*s^2
    B = s*(s+4*x-4)*(s^2+(4*x+2*gamma-4)*s+8*gamma*x)
    z_low = 2*B/(A+sqrt(A^2-4*B))
    a1 = 2*gamma*(x-1)/x
    lambda = (x-1)/(2*x*gamma)+1/(4*x^2*(x-1))
             -(gamma+2*x)/(8*x^3)
    f = hbar omega/E_R = sqrt(z_low)

Fixed truth, x=2:

| gamma | a1 | lambda | role |
|---|---:|---:|---|
| 2 | 2 | 3/32 | positive |
| 4 | 4 | 0 | asymptotic zero, full curve may be nonlinear |
| 6 | 6 | -5/96 | negative |

The gamma=4 case is NOT a linear null. Higher orders can yield a nonzero finite-window projection even when the Taylor quartic vanishes. Do not call these rejections statistical false positives under a linear null.

Generator checks before simulated measurements: reproduce the exact a1 and lambda symbolically; reproduce a3=31/128 at x=2,gamma=6; compare full root with independent 4x4 BdG eigenvalues on all grid points, relative tolerance 1e-10 for nonzero frequencies; verify Goldstone at q=0 and upper gap 4x in E_R units. No use of the truth parameters by the estimators.

## 3. Fixed paired synthetic experiment (proposed)

Each gamma and each window/noise cell contains four mean laws:
- L: f=sqrt(a1)*q (strict null).
- P: f=sqrt(a1)*q*(1+lambda*q^2/2) (matched cubic frequency control).
- Q: f=sqrt(a1)*q*sqrt(1+lambda*q^2) (exact quartic squared-frequency law).
- D: f=sqrt(z_low) (full BdG physical model).

24 equally spaced positive q points, q_min=0.05, q_max in {0.2,0.3,0.5}; dimensionless noise scales r in {0.0001,0.0005,0.001}. One observation per q with independent additive Gaussian error, known sigma_i=r*q_i. This is fixed across all gamma and laws, so SEM no longer encodes the true sound speed. r is an absolute uncertainty of the dimensionless phase velocity f/q, not a fractional frequency error relative to the true speed. No uncertainty in q or in the supplied SEM. This is an idealized known-noise benchmark, not a model of measured laboratory noise. No independent calibration data are provided and the fitted speed is a free nuisance parameter.

2,000 baseline replicates per original gamma/window/noise cell (except the explicitly extended null controls in section 3b); 27 original cells, 54,000 independent noise vectors, 216,000 law-labelled datasets and 432,000 estimator evaluations when counting both estimators. Section 3a adds diagnostic-only cells without modifying the original design. The four laws share each noise vector, and L/P/Q coincide exactly for gamma=4; they are not independent replications. Never pool such duplicates to inflate sample size or precision. Use paired common standard-normal vectors across L/P/Q/D within each replicate; also pair the two estimators. Different cells use independent streams (NumPy PCG64 with SeedSequence entropy 2026122601, spawn_key=(gamma_index,window_index,noise_index), the stated increasing orders). Analyze all rows and record invalid fits. No discretionary exclusions, reseeding, noise/window selection or multiplicity claims across cells. This is synthetic truth-known operational validation, not a blinded physical inference.

## 3a. Added power-resolution diagnostics (never decision cells)

Keep q_max=0.3 and all three gamma. Add r=0.0008 and 0.003, 2,000 replicates per cell, all four laws and both estimators. These levels probe the predicted transition between high and low detection power at fixed resolution. Keep original noise indices 0,1,2 unchanged (r=0.0001,0.0005,0.001); append indices 3 and 4 for r=0.0008 and 0.003 respectively, even though the appended list is not sorted. Use the same SeedSequence scheme with the q_max=0.3 window index 1. No added cell may affect the primary verdict or select the estimator. This adds 6 cells, 12,000 independent vectors, 48,000 datasets and 96,000 fits. Subtotal before primary-null extension: 33 cells, 66,000 independent noise vectors, 264,000 law-labelled datasets, 528,000 estimator evaluations.

## 3b. Primary strict-null control extension (v0.4)

Only at q_max=0.3 and r=0.0001, generate 5000 standard-normal vectors for each gamma=2,4,6 using the same original PCG64/SeedSequence stream. Use the first 2000 vectors exactly as before for all four laws; append the next 3000 solely for L at all three gamma and its identical P/Q aliases at gamma=4. The three extended streams remain mutually independent; P/Q at gamma=4 are exact aliases of L for all 5000 rows (never pooled or counted as independent). All nonzero primary P/Q/D and gamma=4 D retain N=2000. All other cells are unchanged. Score each full 5000-row null control once; the initial 2000-row subset may be archived but cannot determine the verdict. The paired comparisons across R3/R5 retain all available matching replicates; across laws they are limited to common replicate indices. Additional 9000 independent noise vectors, 15000 law-labelled datasets (including 6000 duplicate aliases), 30000 estimator evaluations. Final budget: 33 cells, 75,000 independent noise vectors, 279,000 law-labelled datasets, 558,000 estimator evaluations. No additional primary scientific cells. FPR gate maximum 314/5000 with two-sided 95% CP upper <=0.07.

## 4. Fixed estimators

Primary baseline R3: weighted least-squares f_i = b1*q_i + b3*q_i^3 + epsilon_i. This is the cubic-frequency residual projection principle with a free sound-speed nuisance, not a claim of identical B2 scanner implementation.

Predeclared candidate R5: add b5*q_i^5 to the same design, with b1 still free. These coefficients are not to be fit using the known full BdG generator or gamma/x labels. Both estimate lambda_hat=2*b3/b1. R5 tests whether including the next asymptotic frequency term improves quantitative coverage without a prohibitive variance penalty. It is not guaranteed to remove all higher-order bias.

Use whitened QR/SVD (known sigma), with columns scaled to unit Euclidean norm for rank testing and solving, then restore original coefficient units. Require full rank and normalized design condition number <= 1e4 (2-norm); do not use normal equations for solving. Covariance V=(X^T W X)^-1 (compute from QR/SVD), standard error sqrt(V33) for b3, normal two-sided test at alpha=0.05 against b3=0. Direction of detection is sign(b3). For lambda use the exact Fieller confidence set for the ratio 2*b3/b1 under the Gaussian linear model: invert

    (2*b3_hat - ell*b1_hat)^2
    <= z_0.975^2*(4 V33 - 4 ell V13 + ell^2 V11).

Here V11,V13,V33 refer to coefficients b1,b3, not integer array indices. Return all components, including half-lines, disjoint unbounded sets, the whole real line, or an empty set. Evaluate coverage directly by the defining inequality, not by whether the truth lies between two unordered roots. A finite confidence set is one bounded, nonempty interval. Report point estimates missing when b1_hat<=0; do not silently drop trials. A nonfinite coefficient, rank/conditioning failure, or b1_hat<=0 is invalid. All N replicates (N=2000 or 5000 as fixed in section 3b) remain in denominators for detection, coverage and finite-set fraction; invalid replicates count as failures for each, and invalid counts must be reported separately. Conditional sign uses only valid detections; zero detections implies an undefined fraction and failed sign gate. Bias uses valid point estimates only, with their count; any invalid fit fails the quantitative gate. Record strict-null false positive counts from valid detections; a null-control gate also requires zero invalid fits, so invalid estimates cannot conceal poor false-alarm control. For the matched P and L controls the nominal inference model is exact. For Q and D it is intentionally misspecified at finite q; coverage of asymptotic lambda is empirical. Record normalized design condition number, finite interval fraction and noiseless projected coefficient per estimator and law. No true coefficients, x/gamma or model labels enter the fit; only observed frequency, q and supplied SEM are inputs.

Optional diagnostic for future work (NOT part of this run): an exact-quartic nonlinear fit or a full-curve BdG fit; their extra model assumptions must be explicit, not disguised as model-agnostic inference. No use of those fits to change this benchmark's result.

## 4a. Recorded pre-execution deterministic oracle

At the fixed design sigma_i=r*q_i, dividing by q gives v_i=f_i/q_i with independent Gaussian noise of constant known standard deviation r. Let H have columns [1,q^2] or [1,q^2,q^4]. For each noiseless law v0, the WLS coefficient vector has exactly Gaussian distribution with mean mu=(H^T H)^(-1)H^T v0 and covariance V=r^2(H^T H)^(-1). Compute via QR (or independent high-accuracy algebra), not by reusing the production analyzer. The noiseless projected ratio is lambda_proj=2*mu3/mu1; report its relative bias lambda_proj/lambda_truth-1 for nonzero truths. This is NOT a finite-sample expectation of a ratio of normals. Delta-method SE of the ratio is a local precision diagnostic: gradient (-2*mu3/mu1^2, 2/mu1, 0 if R5) applied to V.

Let h=(-lambda_truth,2,0 if R5), t=Phi^(-1)(0.975), d=(h^T mu)/sqrt(h^T V h).
Fieller coverage before the invalid-fit exclusion is exactly

    p_cover = Phi(t-d)-Phi(-t-d).

This follows directly by inverting the Gaussian contrast, not by approximating the ratio itself. Our invalid-fit convention excludes b1_hat<=0; the difference from this coverage is bounded above by Phi(-mu1/sqrt(V11)) for a valid deterministic design. The same bound applies to detection defined below. Verify this probability is <=1e-12 for each design before using these analytical probabilities as implementation diagnostics; otherwise use an exact bivariate Gaussian probability with the b1_hat>0 restriction, or mark diagnostic unresolved before running.

For the two-sided b3 test let delta=|mu3|/sqrt(V33). Then

    power = 1-Phi(t-delta) + Phi(-t-delta)
    p_correct_joint = 1-Phi(t-sign(lambda_truth)*mu3/sqrt(V33))
    p_correct_given_detection = p_correct_joint / power

for nonzero true lambda. The signed joint formula is exact before invalid-b1 exclusion; conditional sign is undefined when detection probability is zero. At lambda=0 the sign is not defined. Only L (and its identical P/Q controls at gamma=4) represents a strict linear null. D at gamma=4 can have nonzero projected cubic term. In particular do not interpret power on that law as null FPR.

Recorded reviewer prediction for full D at primary q_max=0.3, r=0.0001: relative biases +2.3%, +0.03%, -6.4%, -0.08% in order gamma=2 R3/R5, gamma=6 R3/R5; approximate coverage 0.50, 0.95, 0.00, 0.95. Reviewer also predicts the relative R5 precision cost around four times. Independent deterministic QR recomputation in NumPy 2.3.5 / SciPy 1.17.0, using the specified N5 root and fixed grid, before stochastic generation:

| gamma | estimator | projection relative bias (%) | delta SE / abs(truth) (%) | contrast d | exact contrast coverage | b3 detection SNR |
|---|---|---:|---:|---:|---:|---:|
| 2 | R3 | +2.255790 | 1.150356 | +1.961024 | 0.4995328235 | 89.045214 |
| 2 | R5 | +0.030118 | 4.388103 | +0.006864 | 0.9499946037 | 22.810900 |
| 6 | R3 | -6.405744 | 1.192363 | +5.372637 | 0.0003216453 | 78.425388 |
| 6 | R5 | -0.083455 | 4.555543 | +0.018319 | 0.9499615559 | 21.924876 |

For Q at the same primary setting, projection biases (%) in the same order are -0.200280, -0.000505, +0.111811, -0.000158; exact contrast coverages 0.946520, 0.950000, 0.948992, 0.950000. For D at q_max=0.5, gamma=6, the biases are -16.635271% (R3) and -0.567470% (R5). R3 is predicted to be SIGN ONLY ON DESIGN and R5 to pass quantitative gates if all implementation and control checks succeed. These are predictions, not measured verdicts; preserve all actual outcomes.

Solve exact power equation for delta_50=1.9598529205 and delta_80=2.8015817870. Since V scales with r^2 at fixed window, compute r_p=|mu3|/(sqrt(V33/r^2)*delta_p). This estimates the noise limit for detecting the projected cubic term, not a guarantee of quantitative or physically correct sign recovery. If projected mu3=0, no positive noise scale attains 50% or 80% power; report unavailable. For D at q_max=0.3:

| gamma | estimator | r_50 | r_80 | r_80 / sqrt(a1) (%) |
|---|---|---:|---:|---:|
| 2 | R3 | 0.004543464 | 0.003178391 | 0.2247 |
| 2 | R5 | 0.001163909 | 0.000814215 | 0.0576 |
| 6 | R3 | 0.004001596 | 0.002799325 | 0.1143 |
| 6 | R5 | 0.001118700 | 0.000782589 | 0.0319 |

Additional pre-execution D predictions at q_max=0.3 (exact two-sided b3 detection probability / Gaussian contrast coverage; use the invalid-b1 bound as in section 4a):

| gamma | estimator | r | detection probability | coverage |
|---|---|---:|---:|---:|
| 2 | R3 | 0.0008 | 1.000000 | 0.943089 |
| 2 | R3 | 0.003 | 0.843324 | 0.949510 |
| 2 | R5 | 0.0008 | 0.813643 | 0.950000 |
| 2 | R5 | 0.003 | 0.118408 | 0.950000 |
| 6 | R3 | 0.0008 | 1.000000 | 0.896944 |
| 6 | R3 | 0.003 | 0.743516 | 0.946318 |
| 6 | R5 | 0.0008 | 0.782496 | 0.949999 |
| 6 | R5 | 0.003 | 0.113075 | 0.950000 |

Computed by scaling primary contrast d and SNR by 0.0001/r. Reproduce these rounded probabilities within 2e-6 absolute in the deterministic oracle. They are diagnostic only. At high noise, coverage may improve merely because the intervals widen; do not confuse this with adequate detection or quantitative precision.

The percentage columns are independent point-level phase-velocity uncertainty relative to the zero-momentum dimensionless sound speed, under the ideal design of 24 exact q values and known Gaussian SEM. They are not instrument specifications and do not account for calibration or physical-model errors.

Implement the oracle independently from the production estimator and evaluate every law/cell before stochastic generation as part of the frozen run. Reproduce the rounded primary table within 2e-6 absolute in fractions, contrast d and power SNR within 2e-5 absolute, and r_p within 2e-9 absolute. Abort before stochastic generation if these prespecified checks fail. Store full precision, including covariance entries, design and uncertainty conventions. No optimization or change to primary thresholds based on this oracle.

After the single stochastic run, validate the implementation against the oracle separately from scientific verdicts:
- For each coefficient, compare the sample mean to mu within 6*sqrt(V_jj/N), and sample variance to V_jj using the central chi-square 1-1e-6 interval for (N-1)*sample_variance/V_jj with N-1 degrees of freedom (unbiased sample variance). Do not apply a mean-of-ratios test.
- For counts of detections, coverage and joint correct-direction detections (nonzero truths only), compare with central binomial quantiles at alpha/2=5e-7 and 1-alpha/2 using the corresponding exact probabilities above. For coverage/detection/joint correct-direction counts adjust probability bounds by up to the verified invalid-b1 probability, or use exact bivariate probabilities. Include equality at endpoints. Conditional sign is derived from the joint and total counts; no independent binomial claim for paired laws/estimators.
- If any diagnostic fails, preserve all outputs and report IMPLEMENTATION CHECK FAILED; block scientific qualification pending a separately versioned investigation. Do not retry the registered Monte Carlo to obtain agreement. These very conservative per-comparison checks are implementation diagnostics, not simultaneous statistical inference or additional scientific primary thresholds.

## 5. Proposed gates and reporting

Per estimator and cell report strict linear-null FPR, detection fraction, conditional correct-sign fraction among detections, relative median coefficient bias (nonzero truths only), empirical coverage of the asymptotic truth, finite interval fraction, fitted sound speed bias, and numerical failures. For zero truths report absolute bias and coverage, not relative bias. For each law/cell report median and 10th/90th percentile finite Fieller width (absolute units and divided by abs(lambda_truth) if nonzero), finite-set fraction, and median paired R5/R3 width ratio among trials with both widths positive and finite, including the pair count. Also report deterministic delta-SE ratio and r_50/r_80 for both estimators (nonzero truths), plus empirical detection rates in the added cells. Width is descriptive, not a new primary gate; do not make a superiority claim solely from narrower intervals at poor coverage. Use exact two-sided 95% Clopper-Pearson intervals for binomial metrics. For the predefined decision cells only (q_max=0.3, r=0.0001, gamma=2 and 6) require:
- strict-null CP upper FPR <= 0.07;
- for P matched control and separately for D: CP lower detection >=0.90, CP lower conditional sign accuracy >=0.98;
- |median(lambda_hat/lambda)-1| <=0.10;
- CP lower empirical coverage >=0.90 and CP upper <=0.99;
- finite confidence sets >=0.99 of all replicates and no numerical/rank/invalid-b1 failures.
Require the same nonzero-truth criteria on Q as a separate comparator; report Q failure explicitly. For L at all three gamma in the primary window/noise and P/Q at gamma=4 in that same window/noise, require CP upper FPR <= 0.07, CP lower empirical coverage >= 0.90 and CP upper <= 0.99, finite sets >=0.99 and zero invalid fits. These gamma=4 P/Q data are identical to L and their repeated checks are diagnostic, not independent evidence. No relative bias/sign-power criterion on zero truths. Report all secondary cells unconditionally. Full gamma=4 D coverage and false signed claims are diagnostics of model truncation, not part of the linear-null FPR.

Verdicts:
Apply this order separately to R3 and R5:
1. CONTROL FAILURE if generator checks fail or any primary matched L/P control (including the duplicate gamma=4 Q linear control) fails. No quantitative transfer claim.
2. QUANTITATIVE RECOVERY ON DESIGN if all primary decision gates pass, for both signs and every required law. This applies only to the primary synthetic design (q_max=0.3, q_min=0.05, 24 points, r=0.0001, gamma=2 and 6; relative point-level phase-velocity uncertainty about 0.0071% and 0.0041% respectively), not a global operating region. Print the design bounds next to the verdict.
3. SIGN ONLY ON DESIGN if all controls pass, both Q and D pass detection/sign gates for both signs with zero invalid fits, but at least one of their quantitative gates (bias, coverage, finite-set fraction) fails. State which fail.
4. NOT QUALIFIED otherwise; report low power, poor sign recovery, numerical issue or other reason, without interpreting a null as absence of curvature. No choosing a winner post hoc.

The added oracle/implementation diagnostic and primary-null replication extension do not change the original numerical gate definitions. None of the added resolution cells or width metrics changes the ladder. CIs for per-cell binomial summaries are descriptive, not jointly simultaneous. The primary criteria are deliberately proposed here before simulation; reviewer must approve the design, noise scales and thresholds. No changing them after seeing a run. A different future design requires a new version, not selective reporting.

## 6. Execution and repository separation

Before execution: review the draft, agree on the estimand and frequency-level scope, freeze specification + generator + analyzer + scorer + independent oracle + self-tests + software versions and SHA-256. Pin NumPy==2.3.5 and SciPy==1.17.0 for the production analyzer and oracle; pin SymPy==1.14.0 for symbolic prechecks. Record the actual Python version and platform in the pre-run manifest; refuse incompatible package versions. The run must be one authorized execution, not a repeat to obtain agreement. Deterministic unit tests (not the Monte Carlo campaign) must recover exact polynomial coefficients in noise-free L/P and a distinct quintic control for R5, verify WLS covariance against independent algebra, exercise finite/unbounded/disjoint Fieller classifications and degenerate quadratic-inequality handling (an empty set is not expected for positive-definite covariance and nonzero b1_hat), test invalid-fit and zero-detection accounting, and exercise each verdict branch with fabricated counts. Frequency-level coefficient comparison tolerance 1e-10 absolute or relative as applicable. Generator tests use symbolic exact rational polynomial coefficients and two-band matrices; Goldstone numerical zero checked at q=0 with absolute tolerance 1e-7 in E_R units because of the defective zero mode. A generator or deterministic self-test failure aborts before stochastic generation. Record the test logs. Implement a truth-blind input interface (no law/x/gamma/labels/seed passed to estimator; blinded opaque IDs, random order; truth joined only for scoring). Log the single authorized execution, pre-run self-tests, all cell summaries and raw reproducible outputs and hashes. No external data or restricted Steinhauer files; no O4c. No B2 rerun or modification. Suggested new location in residual-first-framework: scanner/bdg_recovery/ with a separate tag after approval, while the N6-A closeout belongs to B4-BEC-Lambda-Bridge docs/.

A momentum-axis calibration error is deferred to a separate future study, not silently included. For q_obs=(1+epsilon)*q_true with a constant frequency scale, lambda_obs=lambda_true/(1+epsilon)^2, so the first-order relative shift is -2*epsilon (sign depends on convention). A common multiplicative frequency scale cancels in the ratio; real calibration uncertainty can couple parameters and needs an independent error model.

The generator is standard mean-field BdG and the design is synthetic, so even a success validates an extraction procedure only, not a novel physical law, B4, or gravitational Lambda. No numerical benchmark was started. No Git operation performed.
