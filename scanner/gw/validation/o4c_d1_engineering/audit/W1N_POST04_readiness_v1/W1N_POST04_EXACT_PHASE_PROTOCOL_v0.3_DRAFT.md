# W1-N / D1A-POST04 — Noiseless exact-phase diagnostic
## Protocol v0.3 DRAFT — 2026-12-24

**Status: DRAFT FOR REVIEW; NOT FROZEN; NO EXECUTION AUTHORIZED.**
One proposed diagnostic attempt (POST04), informed by the already observed D1-A,
POST02 and W0 results. This is post-hoc method development with prospective
registration of the *next* calculation, not an independent confirmation.
The unchanged decision is FURTHER_WORK_NO_D1B. O4c access is prohibited.

Revision v0.2 addresses review of v0.1 (SHA-256
3881c67c45796370731e2af3a2b4e290725d7df67c60bf59d453d5fa92475318).
Primary decisions now use complete catalogue profiles, not individual
minimizer uniqueness or the W0 tangent scale. Scale-aware comparison screens,
exact-sign fixtures, energy accounting and alias morphology are proposed.
W0 and all other closed decisions remain unchanged. The v0.1 draft is retained.

Revision v0.3 responds to the second review of v0.2 (SHA-256
9819d6218747de1402e2c1c4dd1b95aafa73a97bdc206a8d2836a6fd91fe3df1).
It adds the read-only catalogue-scale inventory, a proposed numerical
stress-readiness gate, mandatory four-arm quantitative reporting, and a
terminal decision for the current D-series. It explicitly does not add
a within-family posterior benchmark. All these prospective conditions
require review and approval before freeze.

## 1. Question and limits

Given the existing paired XPHM and EOB waveforms at the same fixed historical
XPHM reference parameters, does the existing exact-phase residual scanner prefer
a nonzero Lambda on the original finite grid, and how large and resolved is
that improvement? Compare with the matching XPHM self-reference control.

W0B_INCONCLUSIVE remains final: all 88 linear arm projections were outside its
frozen 0.1 rad maximum-phase domain. The test did not determine the size of
waveform systematics. A maximum over the analysis band is not an SNR-weighted
measure of Taylor error. The raw W0 z values are not accepted as measurements.

D1-A already used the exact dispersive phase; this diagnostic is not a new
nonlinear estimator. It isolates a deterministic relative model-family effect
without injected noise, calibration draws or posterior resampling. It cannot
establish actual error relative to nature, causal attribution of the historic
edge failures, statistical coverage, detection, or a physical constraint on
Lambda. The EOB waveform evaluated at the XPHM reference is not independently
optimized over physical parameters. This is not a certified upper bound on
the actual waveform systematic. The X/E difference is conditional on the
chosen common XPHM point: parameter refitting in E may change its depth
and direction, while ordinary within-family parameter variation could
produce analogous Lambda preferences.

**Scope decision for this final diagnostic:** no additional XPHM posterior
arrays from D1-A will be read, selected or scored. A within-family
variation benchmark is relevant but is deliberately not included in
POST04; this limits interpretation, avoids enlarging the post-hoc chain
and retains the 176 existing planned profiles. The two fixed-family
references cannot establish that an observed preference is uniquely due
to waveform family rather than the conditional reference parameters.
There is no causal or statistical separation from ordinary parameter
variation. Any future comparison would require a separately justified
design, not an additional attempt within this D-series.

## 2. Immutable evidence and inputs

Local engineering branch: o4c-d1-engineering.
Historical source tag: v3.0-stopped-0-edge.
Historical commit: a6486bd4fc2047224cf193773a021ee8cb005ba1.
D1-A closure commit: afd8041; POST02 closure commit: 19a78b8.
W0 implementation freeze: 5563ccf210eafe8c5e480dd3f226dc52092a742d.
Require the W0 closure commit to be verified locally before implementing or
freezing W1-N; no assumed hash for that closure.

External audit root (WSL):
/mnt/d/research/O4c_Independent_Validation/audit
W0 input root: W0_POST03_v1.

Pinned exact SHA-256 digests:

| Input | SHA-256 |
|---|---|
| D1-A recovery report | 72ee156f1096a96670ea80045c1a87286ab03b8cd19868b1a1812cf6902cff45 |
| POST02 READBACK.json | 8d93efd342769384f9666675596638ec5c95f5ab09e36520c172c882e95aedb6 |
| W0A_ROSTER.json | 6df8c46aea1133c5ed212fd312eff026d2b30b8dd0df4bdc2dafca6396679893 |
| W0G_MANIFEST.json | e17d0784fc03ce870a921d5d74608bcfdf7aa216699a03543ffe7dff41917860 |
| W0_REPORT.json | 3fa5d2eaff251a4bfbfff11f9f31ec10a16acfb09006cc44231b236102bb0f8a |
| W0 source code | ae25e8fa652b67a22111911b43065b20b343d9bb55decb838f262e65f6538ce0 |

Only the 44 W0 reference pairs, 24 Search and 20 Confirmation, in their sealed
order. Validate every manifest receipt and waveform array SHA-256 (file and
payload), parameter fingerprint, detector order, frequency array, reference
parity, mean calibration, and historical basis/cache provenance. Reuse exactly
the original immutable Q_A, Q_B, J, K, href, whitening and historical sigma
metadata. No raw event strain or new PE acquisition; no additional waveform
generation, new model calls, noise draws, samples, or events. Do not select
pairs or events based on W0 scores. Data access is restricted to this named
historical evidence. W0 output is read-only and no W0 stage is repeated.

Use an exclusive new output root D1A_POST04_W1N_v1, separate from W0, with
immutable START and result receipts. Implementation, configuration, file
hashes, exact closure base commit, input hashes, test specifications and
resource ceilings must be frozen before execution. Proposed single-thread,
single-event, single-subspace execution with no parallel large scan matrices.
No retries, no resume after a failed scientific attempt, no grid expansion.
A blocker is retained and reviewed, not bypassed.

## 3. Exact historical residual-scan objective

For event e let X and E denote the already whitened model waveforms at the same
historical reference row. Let h_w denote cached href times the historical
whitening weights. Apply the same frozen D1-A continuous refinement (coarse
global time grid followed by bounded local refinement, common complex amplitude,
same +/-0.1 s range) separately to X and E against h_w. Construct R_X and R_E
using the historical real/imag detector stacking. This uses precisely the
nuisance treatment of the corrected D1-A chain, not a new physical fit for
each Lambda. Match W0's stored refinement receipts where applicable.

For each historical arm S in {A,B}, let P_S = I-Q_S Q_S^T,
C_S = I+(P_S J)(P_S J)^T. The phase convention is
DeltaPsi_e = K_e Lambda f^3 with Lambda in m^2. The exact residual template is

  s_e(Lambda) = stack[h_w (exp(i K_e Lambda f^3)-1)].

With the historical Estimator and ProfileScan/Scan, compute the profile
(up to a Lambda-independent constant)

  c_{F,S}(Lambda) =
      -2 (P_S R_F)^T C_S^(-1) P_S s_e(Lambda)
      + (P_S s_e(Lambda))^T C_S^(-1) P_S s_e(Lambda),

for F in {X,E}. The same arm/template matrix is reused for X and E. Use
historical floating-point representation and chunked multiplication, as
verified by the D1-A implementation. Do not introduce arm-specific
frequency reweighting, high-frequency cuts or extra nuisance optimization.
The projected calibration covariance is retained; no calibration realizations
are drawn. X is the self-reference control. E is the primary mismatch test.
X is essentially the input reference, and its near-zero residual and
zero-preferred profile check arithmetic/provenance, not waveform accuracy
or the ability to measure Lambda. Synthetic nonzero exact-phase residual
fixtures separately check the grid and sign convention.

This is the historical residual objective, not a fully reprofiled nonlinear
Bayesian likelihood. Do not substitute a phase-only difference that ignores
amplitude or the established detector/network geometry. Do not subtract the
X profile from E and then interpret that difference as a likelihood.

## 4. Frozen grid and workload

For each cohort use the exact archived D1-A grid in m^2:
321 points, Lambda/s_min = -8,-7.95,...,0,...,7.95,8,
where s_min is the minimum historical A sigma_lin within the cohort.
Require equality of all 321 grid values, zero index, ordered event roster,
K and context with the verified archive. No interpolation of Lambda minima,
new grid, narrowing, extension, or adaptive scan.

44 events x 2 waveform families x 2 subspaces = 176 event profiles
(88 primary E profiles and 88 X self-reference controls).
Each profile has 321 points, for 56,496 grid-statistic values. There are 88
event/arm scan constructions, each used for the two profiles. For each of
the two cohorts, separately sum the event profiles for each family and arm
on the common grid (8 catalogue profiles, 2,568 derived values). Do NOT
sum A and B as independent data or minimize different Lambda values before
summing. No random trials and zero new waveform model calls. Resource
requirements cannot be inferred merely from the cost of the 176 products:
historical scan construction and peak memory must be budgeted separately.

## 5. Read-only scale inventory before freeze

Before any W1-N historical profile is constructed, read the already
sealed W0_REPORT.json and validate its exact SHA-256, 44 event identities,
24/20 cohort order, 88 arm identities and unchanged decision. For each
event/arm read the archived positive sigma_lin_m2 and cohort s_min from
lineage.grid, recompute sigma_lin/s_min and cross-check its recorded
sigma_lin_over_s_min. Report all 88 rows with the cohort, event, arm,
sigma_lin, s_min, ratio, half-grid/sigma_lin and the status/reason of the
W0 projection. Report separate cohort/arm counts of ratios >8 and >50,
plus descriptive min/median/max and exact denominators. Missing or
nonfinite metadata must be identified, never imputed.

These are OLD conditional tangent scales only. The W0 phase guard failed
for the apparent-Lambda estimates; it does not erase the stored numerical
scale, but the scale is not a validated uncertainty for W1-N. Large
sigma_lin/s_min illustrates how limited the historical grid may be for
weak events. Under a local quadratic approximation, a neighbouring
grid point's cost at zero is (0.05 s_min / sigma_lin)^2, below 1e-6
when sigma_lin/s_min >50. This motivates removal of individual uniqueness
as a veto; it does not predict where a noiseless E minimum must occur.
Do not infer a probability of an out-of-grid optimum, exclude events,
or use the inventory to change the grid, thresholds or cohort membership.
The read-only inventory is not a W1-N execution and does not consume
POST04's one authorized diagnostic attempt. Seal its provenance at freeze.
No W1-N historical output can be opened in preflight.

### 5.1 Read-only inventory receipt and four catalogue scales

Observed console summary from the SHA-256-checked W0 archive inventory
(user-run, NEW SCANS: 0, O4c ACCESS: FALSE; full rows and receipt to be
verified and retained locally before freeze):

| Cohort/arm | n | Minimum r | Median r | Maximum r | r>8 | r>50 |
|---|---:|---:|---:|---:|---:|---:|
| Search A | 24 | 1.000 | 11.553 | 51.200 | 15 | 1 |
| Search B | 24 | 1.040 | 11.420 | 47.002 | 14 | 0 |
| Confirmation A | 20 | 1.000 | 18.777 | 208.980 | 15 | 3 |
| Confirmation B | 20 | 1.055 | 19.926 | 207.285 | 14 | 3 |

58/88 ratios are >8 and 7/88 >50. These are counts of arms, not
independent events or valid physical measurements. They support
retaining weak valid curves rather than imposing a per-event uniqueness
veto. They do not prove that the exact-phase profiles are flat, nor
where their true or sampled minima will lie.

For each of the four catalogue arms, from all its archived ratios
r_e=sigma_lin,e,S/s_min, compute and report without new scans:

  r_cat = sigma_lin,cat,S/s_min = 1/sqrt(sum_e 1/r_e^2)
  sigma_lin,cat,S = s_min*r_cat [m^2]
  half_grid/sigma_lin,cat,S = 8/r_cat
  grid_step/sigma_lin,cat,S = 0.05/r_cat.

Use the actual cohort s_min in m^2 and sealed ordered arm roster.
The ideal quadratic 90% Gaussian width is 2*1.64485362695*r_cat in
s_min units; display the comparison of the full 16*s_min grid width
to that width (16/(3.2897072539*r_cat)). This is a purely descriptive
local-tangent extrapolation, not a calibrated interval or a causal
explanation of the historical edge failures. Since s_min is the
minimum historical A scale, an ideal same-convention A catalogue
with positive information has sigma_cat<=s_min, up to recorded
W0 A parity differences. This is not guaranteed for arm B from its
minimum alone. Do not assume a particular grid resolution without
computing the actual ratios. Do not change grid, eligibility or the
decision threshold based on the comparison.

### 5.2 Norm metadata for synthetic numerical readiness

Read only the existing W0 per-event
historical_reference_network_snr (= archived norm of the whitened
reference stack, rho_e), and refinement_XPHM.residual_norm,
refinement_EOB.residual_norm (= archived post-refinement Euclidean
stack residual norms R_X,e and R_E,e). The verified frozen historical
module1_event.py defines snr_ref as norm(href_s); W0 records these
three scalars in its sealed report. Require finite positive rho_e and
finite nonnegative residual norms; if missing, do not impute values
or read new historical waveform profiles to obtain them. Report the
missing metadata and block the readiness check pending review.

For each family F, event and cohort, report the observed norms and
the metadata-derived *ideal-contraction stress scale*
  B_e,F = 4 rho_e R_F,e + 4 rho_e^2
  tau_scale_e,F = 1e-10 + 32 eps32 B_e,F
  tau_scale_cat,F = sum_e tau_scale_e,F
                     + 8 n eps64 sum_e B_e,F.
Motivation: for exactly orthogonal P and C>=I, ||P s||<=2 rho,
||C^-1 P s||<=||P s|| and ||P R||<=||R||, so Cauchy-Schwarz
bounds the absolute-product scale in ideal arithmetic. This is a
conservative magnitude estimate for synthetic stress construction,
not a certified bound on the actual historical binary32 calculation
or actual tau at a minimum. Stored bases may differ from ideal
orthogonality. Report per-cohort min/median/max and summed scale
for both families. No historical scan or use of W1-N results.


## 6. Report quantities and numerical controls

### 6.1 Primary native-scale quantities

Retain every raw c curve including controls, local npy/npz plus SHA-256.
Define q_g=c_g-min_grid c and D=c(0)-min_grid c. For each event, family,
arm, and complete matching catalogue, report:

- Raw sampled minimizer index, canonical first minimizer for deterministic
  storage only, and the complete numerical near-minimum candidate set
  (section 6.3). Signed Lambda_hat in m^2, Lambda_hat/s_min and
  Lambda_hat/(8 s_min), including the numerical candidate-set extent.
  These and D are the primary quantities; no W0 sigma enters the decision.
- Endpoint and multiple-minimum flags; D and its numerical screening
  interval; profile span; q at endpoints and adjacent-point differences.
  Report whether all near-minimal indices are endpoints, whether endpoints
  and interior points are tied, and whether both signs are plausible.
  A boundary preference is a limited-grid result, not a demonstrated
  out-of-grid optimum; it is NOT the old confidence-set edge flag.
- Interior local minima and the local minimum nearest zero, if one exists,
  including its signed position, depth relative to c(0), distance from the
  global grid minimum, and degeneracy flags. Detect local-minimum plateaus
  with the fixed numerical comparison screen: collapse adjacent
  numerically indistinguishable points of a candidate basin for reporting,
  retain their full indices, and compare to both flanks. Keep endpoints
  separately as one-sided minima, not interior minima. For equal absolute
  distances from zero report both signs; the first index may be stored
  only for deterministic serialization. An implementation must specify
  exact plateau/basin rules and test flat, multimodal, symmetric and
  endpoint fixtures before freeze. No off-grid interpolation or optimizer.
- Fractions of grid points with q<=1 and q<=2.71, and connected components
  of both masks. These are descriptive profile morphology, not confidence
  sets. A low D with a flat profile is not evidence that Lambda is identifiable.
- X controls and E test side by side. A and B are separate views of the
  same observations, not independent samples.

For complete catalogues sum the raw c curves for each family and arm
on the common grid, in sealed event order, before minimization. Sum residual
energies and numerical comparison scales consistently. Do not sum best-fit
event improvements or count A and B as independent data. Report all four
catalogue arm decisions and differences between arms and cohorts.

### 6.2 Descriptive local scales and explained residual fraction

Retain the archived W0 sigma_lin per event and same-arm catalogue
sigma_lin,cat = 1/sqrt(sum_e I_e) solely as descriptive reference scales;
do not require them for eligibility or use them in the verdict.
The historical scanner retains the original frozen estimator rather than
W0's re-QR implementation. If available, describe |Lambda_hat|/sigma_lin
with a clear unqualified-local-scale label, never a detection significance.

Estimate a separate conditional X-control curvature scale, where numerically
resolvable, from native grid spacing h=0.05 s_min:
  I_curve(h) = [c_X(+h)+c_X(-h)-2c_X(0)]/(2 h^2)
  sigma_curve = 1/sqrt(I_curve(h)).
Compute the same expression at 2h, at event and catalogue levels.
Publish both curvatures, uncertainty screens derived from the per-point
numerical tolerances and their ratio when defined. A nonpositive curvature,
numerically unresolved numerator, or inconsistent estimates across h and
2h must be flagged; do not silently assign a finite sigma or choose the
more favourable spacing. Use h as the fixed primary curvature estimate
if both h and 2h estimates are positive, numerically resolved and
consistent under the stated ratio rule; otherwise mark the adopted
sigma_curve and curvature-normalized minimum ratio unavailable and
report both raw finite-difference quantities. Do not choose the scale
post hoc. Proposed consistency display: if both positive
and resolved but I_curve(2h)/I_curve(h) outside [0.8,1.25], mark
LOCAL_CURVATURE_SCALE_UNSTABLE. This is descriptive only, and is not an
empirical statistical uncertainty or an eligibility criterion.
For each of the four primary E catalogue arms, publish a mandatory table
with cohort/arm, event denominator, s_min [m^2], grid half-width [m^2],
signed Lambda_hat_cat [m^2], numerical candidate set (including ties,
boundaries and sign ambiguity), signed Lambda_hat_cat/s_min, archived
sigma_lin,cat [m^2], sigma_curve,cat [m^2] from the summed X control,
signed Lambda_hat_cat/sigma_curve,cat (or explicit unavailable status),
D, D_lo, D_hi, residual energy and D/E0, and the arm verdict.
If the minimum is not unique, display the range/set of all candidate
ratios as well as a canonical storage index; no point estimate claim.
If endpoint-only, the normalized position is the grid endpoint, not
an estimate beyond it. D*=1 is near a one-local-sigma displacement only
for a suitable locally quadratic shifted profile with compatible curvature;
it is not equivalent to a one-sigma displacement in general.

For each family F, preserve the Lambda-independent residual energy
  E0_F = (P R_F)^T C^(-1) (P R_F).
Use the same historical metric as the corresponding profile. Report
c_F(0) (should be zero up to arithmetic), E0_F, best remaining energy
E0_F+min c_F and D/E0_F. For catalogues use summed E0_F and D from the
common-Lambda summed curve. The ratio is the fraction of the residual
energy reduction obtained by the frozen Lambda template in this metric;
it is not a fraction of physical waveform error, not proof of orthogonality
or harmlessness of the remainder. For zero or numerically unresolved
E0_F report null, not zero or infinity. Check nonnegative energy and
D<=E0_F with a fixed precision screen; do not clip a materially impossible
fraction or change the statistic. Report roundoff-size excursions explicitly.

Descriptive Taylor diagnostics at (i) every canonical primary E sampled
minimum, and (ii) the archived raw W0 Lambda_app, with an explicit
OUT_OF_W0_DOMAIN flag for the latter:
  rho^2 = sum_i,f |h_w|^2
  phi_rms^2 = sum_i,f |h_w|^2 |K Lambda f^3|^2 / rho^2
  eta_raw = || h_w [exp(i phi)-1-i phi] ||_2 /
            || h_w i phi ||_2.
Use the original full analysis band and stable expm1 arithmetic.
Report max |phi| too. Zero denominators are flagged and returned null
(for Lambda=0 the exact remainder is zero). If the implementation freeze
specifies it, also report eta_S with the same P and C metric. These are
descriptive: rms alone does not bound the weighted Taylor remainder.
Do not use these quantities to alter W0, cut frequencies or decide W1-N.

### 6.3 Scale-aware numerical comparison (proposed, to approve)

Historical ProfileScan stores a_g=P s_g and b_g=C^(-1) a_g in float32 for
the products, with float64 evaluation of the scan statistic. The c profile
must retain exactly the frozen arithmetic; do not replace it by a new
double-precision objective. To screen near-ties and threshold crossing,
use a term-scale that handles cancellation, not a fixed absolute tolerance
alone. For each grid point g and corresponding projected residual r=P R_F,
propose
  M_g = 2 sum_k |b_g[k] r[k]| + sum_k |a_g[k] b_g[k]|
  tau_g = 1e-10 + 32 eps32 M_g,
where eps32 = 2^-23 and the absolute products are summed in float64 using
the same frozen binary32 stored rows. Record the term scales (including
the quadratic term, which can differ from |G_gg| under cancellation);
retain the historical c products and chunk order unchanged. The additive
floor is in objective-statistic units. A wrapper may collect the term scales
while building the original matrix without retaining another dense float64
scan matrix; verify parity to frozen Scan separately. If instrumenting the
matrix builder cannot preserve the historical statistic, block the
implementation until reviewed. These proposed numerical tolerances are
engineering comparison screens, not proven floating-point error bounds,
statistical uncertainties or confidence levels.

For ordered summation of n event profiles, propagate
  tau_cat,g = sum_e tau_e,g + 8 n eps64 sum_e |c_e,g|,
where eps64=2^-52. For a curve define L=min_g(c_g-tau_g),
U=min_g(c_g+tau_g). A candidate numerical minimum satisfies c_g-tau_g<=U.
All candidate indices are retained. The comparison-screen interval on
improvement is
  D_lo = max(0,c_0-tau_0-U),
  D_hi = max(0,c_0+tau_0-L).
These are the extremes under the stated numerical envelope, not confidence
bounds. At c_0 the zero template must reproduce zero up to the screen.
For energy use a compatible separate precision screen (proposed
1e-10+32 eps32 sum_k |r_k(C^-1 r)_k|); use its upper/lower values
with the D screen to test impossible energy and report unresolved
denominators. Use analogous interval propagation for the curvature
numerator and for local comparisons. All constants, exact accumulation,
plateau and energy routines are proposed now and must be reviewed and
frozen in code before execution. No historical-score-driven tolerance
adaptation. If synthetic parity or tolerance fixtures fail, review prior
to launch; an execution error is retained as a blocker.

### 6.3a Norm-scaled stress-readiness gate (before scientific freeze)

Use only the scalar inventory from section 5.2 and deterministic synthetic
arrays, not physical waveform calls, event strain or any W1-N profile.
Before approving a scientific freeze, provide a reproducible fixture
report with source and metadata hashes. Test both sparse and dense signed
arrays, cancellation, float32 a/b storage, and the fixed float64 reduction
and catalogue summation. Include norm-scaled small, typical (median) and
maximum magnitude cases separately for X and E in each cohort, and a
fixed all-event aggregate stress case (each norm represented, no
selection on future outcomes). The fixture geometry and numerical
generation procedure must be specified before evaluating it. The ideal
stress magnitude estimate from 5.2 is a warning/scale diagnostic, not a
gate by itself; a large ideal B need not imply large actual tau at a
minimum.

Include deterministic threshold-neighbouring arithmetic catalogues with
independently specified exact D_ref=0.8, 1.0, 1.2 in objective units at
these stress scales, using constructed terms with large canceling
contributions where representable. If a target is physically infeasible
for the prescribed residual norm, label that separate norm-matched
case infeasible and retain the independent synthetic arithmetic
cancellation fixture at that scale. Do not alter archived norms to make
a physical claim. These are arithmetic stress fixtures, not a simulated
astrophysical population or a claim that real data have D near 1.

Compare frozen binary32-based estimates against a direct float64 reference,
report actual per-point tau (median, maximum), tau at candidate minima,
D-screen width and all decisions. Proposed readiness acceptance:
- direct-reference comparisons enclosed by the stated engineering
  screens for the designed arithmetic cases; no numerical control
  failure or incorrect sign in the fixtures of 6.4;
- all planned threshold-neighbouring stress fixtures at D_ref=0.8 and
  1.2 correctly give LOW_GAIN_ON_GRID and APPRECIABLE_ON_GRID respectively,
  with D_hi-D_lo<=0.2 at each of those fixtures;
- D_ref=1.0 is a threshold-boundary test: either classification consistent
  with the envelope or NUMERICALLY_UNRESOLVED; do not require a strict
  label at equality in finite precision. An envelope that cannot contain
  the known reference fails readiness.
- retain flat/tie and worst-case cancellation outcomes and report any
  tau >=0.1 (10% of D*) at a candidate minimum as a precision warning,
  not a selective event exclusion.

These are proposed computational readiness tolerances, fixed before
inspecting any W1-N historical profile; not proven error bounds in all
geometries. If readiness fails, do not launch POST04. No threshold
adjustment after W1-N output exists; no forced historical run merely to
learn whether numerical resolution is adequate. In the actual POST04
run any threshold-straddling arm remains NUMERICALLY_UNRESOLVED. The
readiness report is explicitly synthetic, not a new D-series scientific
attempt. Approve the exact implemented fixture parameters and outputs
together with the resource plan before freeze.


### 6.4 Validity and independent arithmetic/sign fixtures

Require exact input hashes, event/arm geometry, historical reference
parity (relative L2 <=1e-6) and finite complete profiles. Positive/finite
W0 information is not a gate for the exact-phase test. Keep established
historical numerical and refinement tolerances. Require X and E refined
delays strictly inside +/- (0.1-0.00005) s; actual unavailable inputs,
boundary nuisance refinement or known refinement degeneracy leads to
unassessable (not to a measured large mismatch). Unexpected integrity,
numerical, resource or program error blocks.

For each X control, zero must be within the numerical minimum candidate
set from section 6.3. Zero need NOT be its unique minimum. Any nonzero
preference of X beyond this screen is CONTROL_BLOCKED, including for
summed X curves. A weak, flat or aliased event with zero among its
candidate X minima contributes its full valid curve to the catalogue.
Do not artificially sharpen it or drop it. Valid E curves likewise
contribute even when they have nonunique or endpoint minima. An actual
missing/invalid curve is not the same as a weak valid curve; no incomplete
sum is used for a primary decision.

Before launch, synthetic nonhistorical arithmetic fixtures only:
- Verify the original frozen scanner's curve and zero-template arithmetic
  against a direct float64 quadratic evaluation for deterministic toy
  arrays, with independent analytic sign expectations and comparison
  screens. Nontrivial positive K and an independently defined complex
  reference; include Q and J, verify real/imag stack, positive frequency,
  phase sign and units. Do not merely compare two paths sharing a
  potentially reversed sign.
- Feed the exact residual R = stack[h_w (exp(+i K Lambda_inj f^3)-1)]
  at Lambda_inj/s_min = -8,-2,0,+2,+8 on the same toy 321-point grid.
  Use an informative, nonaliasing toy geometry chosen analytically before
  fixture execution, and require the unique grid argmin at the injected
  index with its correct sign; opposite-phase residual must reverse sign.
  Nonzero boundary injections are expected endpoint minima and must not
  automatically fail. These fixtures bypass the time/amplitude fit:
  they test residual-template arithmetic, not physical waveform sign
  validation or the complete nuisance pipeline. Include a separate
  synthetic refinement parity check.
- Flat, very weak, symmetric/tied, boundary, cancelling terms, large
  scale, energy-zero and threshold-straddling cases. Verify catalogue sum,
  including a strong resolved profile plus weak flat profiles, with no
  per-event uniqueness veto. Verify no all-zero/missing control is
  confused with a physical result. Reproduce the decision table.
These checks use no new physical waveform calls or historical observations,
and are not part of the one 44-event diagnostic attempt.

## 7. Primary catalogue decision table (not statistical gates)

Prospective expectation, recorded before W1-N profiles: at least one E
catalogue arm may yield D_lo>=1. This is a qualitative, falsifiable
engineering expectation motivated by the previously observed EOB/XPHM
difference in the D1-A calibration at the tested -8 local-catalogue-sigma
truth (90th-percentile q ratios about 6.94 Search and 12.10 Confirmation).
These ratios are not general waveform errors, not ratios of every
calibration threshold, and do not imply this new noiseless result.
They do not change D*, eligibility, or the outcome table.

Change from v0.1: abandon event-count thresholds 12/24, 10/20, 22/24,
18/20 and W0's normalized 0.3/1 z cutoffs for the decision. Retain the
proposed native objective improvement threshold D*=1 only, which is an
operational diagnostic scale, not a calibrated significance or a power
statement. No selection using the read-only sigma inventory.

Each catalogue arm is eligible with its full sealed cohort, all matched
valid X/E residual/curve inputs, zero-consistent event X controls and
zero-consistent summed X control. X uniqueness and separate E minima
are NOT prerequisites. For eligible event and catalogue E curves use
the same purely descriptive labels:
- APPRECIABLE_ON_GRID: D_lo>=1. If all near-minimal indices are endpoints,
  append BOUNDARY_ONLY; if tied, append TIED; include flags for both
  signs or endpoint/interior mixtures. D is the observed improvement
  inside the allowed grid, hence a lower bound (modulo numerical error)
  on the best attainable improvement for the *same* objective over any
  superset of the grid. It does not bound a physical Lambda or prove
  the true optimum is outside the grid.
- LOW_GAIN_ON_GRID: D_hi<1. This says only that the fixed template
  has little improvement available on this grid at this input, even
  if completely flat. It is not a "small systematic" or sensitivity claim.
- NUMERICALLY_UNRESOLVED: otherwise (threshold is straddled).
- UNASSESSABLE: genuinely unavailable/invalid required inputs.
Keep all event labels and counts at their fixed denominators, descriptive
only. A boundary or a valid tie is not UNASSESSABLE solely for that reason.

Apply the following ordered attempt-level dispositions:

| Result | Rule | Next action |
|---|---|---|
| W1N_BLOCKED | Integrity, resource or unexpected numerical error | Stop; preserve attempt |
| W1N_CONTROL_BLOCKED | Any event or catalogue X control fails the zero-consistency screen | Stop scientific interpretation; review control |
| W1N_RELATIVE_EFFECT_PRESENT | At least one eligible complete catalogue arm APPRECIABLE_ON_GRID | Record which cohort/arm and flags, all other eligible or missing arms; conditional relative-template preference only |
| W1N_INCONCLUSIVE | No eligible APPRECIABLE arm and at least one of the four catalogue arms is unavailable or NUMERICALLY_UNRESOLVED | Report why; no grid change |
| W1N_LOW_GAIN_ON_FIXED_GRID | All four catalogue arms eligible and LOW_GAIN_ON_GRID | Report limited observed improvement only, with morphology and any event-level effects |

Always publish the four individual catalogue-arm results. If arms or
cohorts disagree, report heterogeneity even under RELATIVE_EFFECT_PRESENT;
one arm does not establish a robust result across models. A missing
catalogue arm remains missing even if another arm triggers the descriptive
effect label. Do not reclassify individual nonunique or boundary minima,
discard inconvenient events, fall back to XPHM-only, or adapt the grid.
The table imposes no claim of independence, coverage, detection or
physical Lambda measurement. A substantial deterministic relative effect
can motivate new method research, not automatic D1B/O4c. A low-gain
outcome likewise cannot establish that the waveform systematic is small
or that the method is informative.

### 7.1 Terminal rule for this D-series (proposed governance)

POST04 is the final planned diagnostic attempt of the current D-series.
In every disposition table outcome, preserve FURTHER_WORK_NO_D1B and
NO_O4C_ACCESS, archive the outcome and stop this D-series rather than
automatically launch another post-hoc diagnostic. If readiness blocks
execution, record that blocker and no launch; do not manufacture a
scientific verdict. For a completed attempt:

- If at least one eligible E catalogue arm in EACH of Search and
  Confirmation is APPRECIABLE_ON_GRID, with X controls zero-consistent,
  report W1N_RELATIVE_EFFECT_PRESENT and the additional programme
  conclusion NOT_TESTABLE_AT_PRESENT_FIXED_REFERENCE_XE_AGREEMENT_FOR_THIS_METHOD.
  This means the current method is not qualified at the tested X/E
  reference agreement; it is not a theorem about all waveform models,
  all parameter refits or the fundamental measurability of Lambda.
  Keep all four arm results, validity and the boundary/tie caveats.
  Do not equate D_lo>=1 with a validated shift of one catalogue sigma.
- If only one cohort shows the effect, report heterogeneous or incomplete
  evidence (as applicable), still no D1B and still close this D-series.
- If low-gain, inconclusive, control-blocked or technically blocked,
  report exactly that outcome. Low gain does not repair the old
  confidence-set/coverage/edge problems and cannot authorize D1B.
  An unresolved numeric envelope is not evidence of a physical effect.

The achievable scale may be described using s_min, the archived
conditional tangent scale and the X-control curvature scale, with
profile morphology; there is NO validated detection sensitivity or
physical bound inferred from these alone. Do not report the failed
historical secondary interval as a constraint or the W1-N deterministic
minimizer as an observed Lambda. No D1B or O4c even after a favorable
result. If there is a materially new method with independent scientific
justification in future, it requires a new reviewed research programme,
method qualification and governance, not a threshold edit, grid change,
resampling or another diagnostic in this closed sequence. Historical
decisions remain immutable.


## 8. Execution and archival gates

Proposed caps: WSL single worker, one computational thread, one arm resident
at once; <=2 hours aggregate active runner time and <=300 s per event,
inheriting at least 8 GiB C, 3 GiB D plus explicitly sized temporary and
persistent payload, 2 GiB /tmp, 512 MiB available WSL memory and the sampled
worker-tree RSS limit of 80% of initial available WSL memory. These are
proposals, not performance guarantees. Verify the pinned historical scan
construction and memory footprint before authorizing execution. Include
the new absolute-product scale accounting, energy calculation and toy
fixtures in the resource plan. The added arithmetic may increase runtime
relative to v0.1; the proposed limits are not demonstrated. No RAM
limit increase in response to a scientific run. The previously observed
D1-A RSS failure must not be hidden. Preserve any interrupted attempt.

Sequence: (1) verify/close W0 and read-only scale/norm inventory;
(2) approve this protocol and thresholds;
(3) implement, run toy/sign and metadata-scaled numerical stress tests,
verify source parity and resource readiness; (4) only after readiness
passes, pin all exact hashes
including closure HEAD and commit only the reviewed implementation and
specification; (5) local read-only preflight; (6) separate explicit launch
authorization once; (7) verify all receipts and output hashes and archive
small JSON summaries and checksums, code and protocol on the engineering
branch and record the terminal programme disposition. Retain all curves
locally. No raw PE, strain, waveform arrays or
large temporary files staged. No push or changes to historical tags.
No execution or repository mutation has been made by preparing this draft.

## 9. Unresolved research and governance

The v3.0 historical Confirmation edge rate 15/400 (3.75%) versus H0 40/40
(100%) remains open; W1-N cannot reproduce the missing historical waveform
sample archive or establish the cause. The exact historical replay was not
performed. F01-F03 findings and W0's 88/88 phase-guard failures are immutable.
No demonstrated method qualification, no D1B, no O4c event-strain access.
Prior TriAxis/O4c exposure declaration and an external custodian or explicitly
relabelled internally audited held-out design remain required before any
future confirmatory validation. O4c-0 remains metadata-only.
