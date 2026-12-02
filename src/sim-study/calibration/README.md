# NIL learning-rate calibration

Three methods are selected by `calibrate_nils(..., method=...)`:

- `uilc`: the existing calculation, renamed `calibrate_nils_uilc()`.
  Its implemented numerator is **1/2**, not P/2. The calculation, defaults,
  return value and RNG consumption are unchanged. Earlier P/2 comments in
  the main sampler were inaccurate and have been corrected.
- `bissiri`: `calibrate_nils_bissiri()`, implementing the probability-matching
  proposal in Bissiri, Holmes and Walker (2016), section 3.4, page 1115.
- `syring_martin`: `calibrate_nils_syring_martin()`, implementing Algorithm 1,
  equations (3)--(5), in Syring and Martin (2019), pages 481--482.

The new functions require a `posterior_sampler(X,y,freq,w,k,c)` callback. It returns
a list with a coefficient-draw matrix `draws`, optional `diagnostics`, and
`sampling_ok` (TRUE/FALSE, or NA if not checked). The callback must preserve the
same proper prior and hyperprior at every weight, multiplying **only the summed
data loss** by w. `make_calibration_sampler()` in `toy.R` supports the existing
noncentred model and an exact marginal computation with the same priors.
Callbacks that cache their own fits should also accept `refresh`: verification
passes `refresh=TRUE` and must use draws independent of the search draws. The
toy uses a separate checkpoint key for that verification fit.

## What is calibrated

The requested target is **average pointwise coverage of the full predictor**.
For evaluation rows x_g, let eta_g = x_g' beta, including the intercept and all
effects. Normalized `point_weights` specify the averaging measure; the default
gives every evaluation row equal weight. The toy uses exactly the original
50-by-50 Cartesian covariate grid and the original TPRS basis with k=10.
Every interval is constructed from draws of the joint full predictor, not by
adding interval endpoints for individual effects.
With a supplied nonidentity `link`, the calibrated location is link(X beta).

A single w cannot generally calibrate every marginal separately. This target
also does not imply simultaneous coverage of an entire curve or surface.
The pointwise aggregation is our explicit extension of the scalar/multivariate
criteria in the papers, requested for this experiment.

Observed-data loss scales are **fixed by default**, as requested. To include
their preliminary estimation step in the bootstrap instead, supply
`loss_setup=function(X,y) worker$nils_setup(X,y)` to either method or to
`nils_calibration_bootstrap()`. It is called once per bootstrap sample and its
k/c are then used in BOTH that sample's unpenalized minimization and its
Syring--Martin posterior fits. The original-data posterior retains its own k/c.
The callback may also return `start` for optimization. The chosen mode and each
bootstrap's actual loss parameters are recorded in the calibration object.

### Bissiri--Holmes--Walker matching

First obtain an unpenalized NIL M-estimate beta_hat and B iid pairs-bootstrap
estimates. Freeze the basis and prior; k/c are fixed by default. For each
grid point, the default frequentist interval is the basic bootstrap interval

    C_g = [2 eta_hat_g - q_(1-alpha/2)(eta_hat*_g),
           2 eta_hat_g - q_(alpha/2)(eta_hat*_g)].

Percentile intervals are available with `ci="percentile"`. The calibrated
criterion is the grid-weighted average of

    Pr_w(eta_g in C_g | original data) = 1-alpha.

Section 3.4 proposes the matching equation; it does not prescribe bootstrap
intervals or a particular numerical solver. Those are implementation choices
here, not algorithms supplied by the authors. Geometric bracketing near
`w_initial`, followed by bisection in log(w), finds a crossing. If no crossing
is found, the best evaluated candidate is returned with `converged=FALSE`.
Finite-sample posterior mass need not be globally monotone.

### Syring--Martin coverage calibration

Use the same B pairs-bootstrap samples at every update. For each bootstrap
sample b, draw its posterior at w, construct marginal credible intervals
I_(b,w,g), and check whether they contain the **original unpenalized estimate**
eta_hat_g. Average indicators within each bootstrap over grid points, and then
over bootstrap samples. This is the empirical-distribution plug-in target in
equation (5). The optional `reference="bootstrap_mean"` uses the average
bootstrap estimate, following their supplementary linear-regression example.
The reference remains fixed when w changes; simulated truth is never used.

The update is

    w_(t+1) = w_t + gain * (t+1)^(-power) * (coverage_t - (1-alpha)),

projected onto positive `w_bounds`. Defaults `gain=1`, `power=.51` give the
paper's step sequence. Its supplementary material also investigates other
positive gains. Undercoverage decreases w, subject to the bounds. The example
uses the UILC solution as an initial guess and the default gain=1; this changes
the starting point, not the Syring--Martin coverage criterion.

`interval="hpd"` uses the same shortest connected-interval convention as
`coda::HPDinterval()` in the existing report. For multimodal distributions this
is an approximation to HPD, not a possibly disconnected highest-density set.
`interval="quantile"` targets equal-tailed intervals instead. The toy reports
both interval types; calibrating HPD intervals does not guarantee calibration
of equal-tailed intervals.

## Computation and numerical checks

With `reuse_draws=FALSE`, every criterion evaluation requests posterior draws
at its weight directly, rather than importance reweighting. Optional
`reuse_draws=TRUE` uses importance weights

    a_m proportional to exp[-(w_new-w_old) * total_loss(beta_m)].

The prior cancels because it is unchanged. A new posterior fit is required when
the importance-weight ESS is below `max(100,min_weight_ess * number_of_draws)`.
Weight ESS only measures degeneracy of these weights; it is not MCMC ESS and
does not diagnose missed modes. `verify=TRUE` checks a candidate that meets the
calibration tolerance using fresh posterior draws, for every bootstrap sample
in the Syring--Martin case. An unsuccessful search returns its closest valid
candidate without that additional verification and records
`settings$verified=FALSE`.
`criterion_met`, `sampling_ok`, and `converged` are reported separately; a failed
verification or an explicit sampler failure is not labelled converged. An
`optimization_ok` check also flags posterior draws with lower loss than the
claimed unpenalized minimum. Passing it does not prove a global optimum.
The Syring–Martin search stops when a bootstrap coverage evaluation fails
either check. Bootstrap evaluations proceed in batches of at most 4 × workers;
after a failed batch the remaining samples are not fitted. An incomplete
evaluation has no coverage estimate (`value=NA`), rather than an estimate
based only on the completed samples. It returns the closest valid candidate with `search_failure`
recording where it stopped; this candidate may not satisfy the calibration
criterion. More iterations or a better sampler may be needed before reuse.

The bootstrap SE in the Syring--Martin history is calculated across B bootstrap
averages. Grid locations are not treated as independent bootstrap repetitions.
The seed is set once at the start; no per-bootstrap seed tables or RNG-state
restoration are used. NIL loss is nonconvex: the optimizer compares supplied,
least-squares and randomized starts and records all final objectives. The toy
uses 1,000 full-data starts and 100 starts per bootstrap. Generic defaults are
10 starts; `nils_calibration_bootstrap()` allows a separate `full_optim_starts`.
Finite multistart optimization does not prove that a global minimum was found.

At larger w, the existing noncentred sampler mixes less efficiently. The toy
defaults to `parameterization="auto"`: noncentred for w <= 1 and marginal for
w > 1, based on checks of this dataset. Both have exactly the same coefficient
posterior; a healthy cached fit from either backend can be reused. Explicit
`"noncentered"` and `"marginal"` options are also available. For each coefficient block
of dimension d it integrates its common variance v exactly,

    beta | v ~ N_d(0,v I), v ~ IG(a,b)
    => pi(beta) proportional to (b + ||beta||^2/2)^[-(a+d/2)].

The conditional variance is recovered as IG(a+d/2,b+||beta||^2/2). This preserves
the original joint posterior; it does not replace the block by independent t
priors. `nils-marginal.stan` is limited to IG blocks without a spatial SDP block.
It is an optional computation for the toy, not a change to production M5.
Marginalization does not guarantee good mixing; every fit still has diagnostics.
Because NIL loss is bounded, sufficiently small w can leave appreciable mass
in the broad intercept-prior tails. At w < .3 the toy starts half its chains at
plus/minus one intercept-prior SD, rather than starting every chain near the
fitted curve. This numerical safeguard was prompted by a check at w=.2: narrow
starts gave reassuring ESS/Rhat but missed tail excursions seen with wide
starts. It changes initialization only, not the posterior or calibration target.
Indeed 0 <= summed NIL loss <= n, so its posterior factor lies between
exp(-w n) and 1: bounded loss never eliminates the prior tails. Reducing w can
make those tails important for interval calibration even if all chains started
near the fitted curve have reassuring diagnostics.
More explicitly, for a proper prior pi and normalizer Z_w, the posterior has
the exact mixture decomposition

    pi_w(beta) = q_w pi(beta) + (1-q_w) r_w(beta),
    q_w = exp(-w n)/Z_w,
    r_w(beta) proportional to pi(beta) [exp(-w L(beta))-exp(-w n)].

This algebraic observation explains the retained prior component; it is not an
additional calibration method. Its mass depends on the normalizer, not just on
the small absolute value of exp(-w n).

Syring--Martin bootstrap posterior calculations can run in parallel with
`workers>1` on macOS/Linux. Set the seed once with
`set.seed(seed,kind="L'Ecuyer-CMRG")` before the call, or supply `seed` to the
calibration function. Fork workers use separate RNG streams; the parent is
advanced beyond their streams between updates. Tasks are assigned dynamically
because some bootstrap posterior fits take much longer than others. There is no RNG restoration or
per-bootstrap seed table. A posterior callback should use one CPU per worker
to avoid nested parallel chain jobs. The toy handles this automatically.

Run numerical checks from R/:

```r
source("src/sim-study/calibration/checks.R")
source("src/sim-study/calibration/check-marginal.R")
```

They check the matching equations using an exactly computed scalar NIL
posterior, the importance-ratio sign, weighted interval mass, the update
direction, failure reporting, and UILC equality/RNG preservation. The existing
P02 calibration tests also pass. The second script checks analytic integration,
the actual marginal Stan log target and its gradient against independent R
calculations and finite differences.

## Toy example and reusing a weight

```r
source("src/sim-study/calibration/toy.R")
result <- run_calibration_toy(B=100L, workers=4L)
source("src/sim-study/calibration/report.R")
calibration_toy_report()
```

The selected combination is **D4--X1, n=250, TPRS, k=10**. It has the lowest
full-signal equal-tail coverage in the matched validation: 0.0128, averaged
over replicates 1 and 6. Replicate 1 supplies the single calibration dataset.
The same three weights are reused on replicates 2--10, whose data were already
saved by the original pilot. Calibration uses four chains; final comparisons
use four chains, 1,000 warmup + 5,000 post-warmup iterations per chain. Every
toy fit retains all post-warmup draws (`thin=1`) for interval calculations,
importance weighting and diagnostics. Every
fit is screened for Rhat/ESS, divergences, treedepth and E-BFMI; a failed first
screen triggers at most two reruns, doubling the post-warmup budget each time.
If a Bissiri candidate meets its matching criterion but fails the independent
MCMC verification, the toy retries its calibration with eight times the initial
post-warmup budget, starting at that candidate. The prior, loss and bootstrap
remain fixed, and both search histories are retained. This numerical refinement
was needed in the completed example; it is not a step prescribed by the paper.
The report's primary averages use a common subset of validation datasets where
every method passes. All fits, including failures, remain visible separately.
That numerically screened subset may be unrepresentative; it is not an estimate
of unconditional DGP coverage, and passing MCMC checks does not establish that
the learning-rate calibration criterion was met.
Grid predictions are processed in blocks to limit parallel memory use.
Each toy posterior fit is cached by its data, priors, weight and sampler settings.
Checkpoints can be resumed with the same settings; use another output folder
to change them. Resuming consumes a different RNG path from an uninterrupted
run: seeds are not restored from checkpoints.

**D4 has a target mismatch in the original evaluation.** Its unchanged errors
are Gamma(shape=5, rate=sqrt(5))-0.5, with mode 4/sqrt(5)-0.5 = 1.28885,
whereas the original grid truth is the structural signal before adding errors.
The population NIL minimizer can also differ from the conditional mode at finite
k/c (about 1.31992 on the calibration dataset). The example therefore reports
coverage against the original structural signal, the true conditional mode,
and the population NIL target. The latter is found by one-dimensional numerical
integration under the known D4 error law. These oracle values are used only
for assessment, never for calibration. No DGP or saved pilot result is changed.

Reusing w across replicates is a computational approximation to data-specific
calibration, not a guarantee of coverage for another dataset. Cache weights by
DGP, predictor, n, basis, k, prior/loss recipe, alpha and interval/criterion type.
On another dataset, the example follows the existing loss-setup recipe and
re-estimates k/c while reusing w; the independent-replicate evaluation checks
this transfer. Nine validation replicates are a demonstration, not a precise
coverage study. The generic bootstrap here assumes iid observation pairs;
clustered data need an appropriate externally supplied bootstrap.

### Completed toy results

All 30 final fits (10 datasets × 3 weights) completed; their stored diagnostics
and weights match the 180 evaluation rows. The calibration dataset gives:

| Method | w | Calibration result |
| --- | ---: | --- |
| UILC | 0.724005 | Original criterion, unchanged |
| Bissiri--Holmes--Walker | 5.792043 | Posterior mass 0.940662; within tolerance 0.02 of 0.95; independent MCMC verification passed |
| Syring--Martin | 0.454397 | Closest valid candidate; bootstrap coverage 0.786348 (MCSE 0.00847); **not calibrated** |

The next Syring--Martin weight, 0.339477, encountered a sampling failure at
bootstrap sample 18. Evaluation stopped after its batch (32 samples); no
coverage is reported for that incomplete evaluation. Longer targeted sampling
did not resolve this case under the computational budgets tried. This is a
numerical limitation of this experiment, not evidence that the calibration
method cannot work in general.

All UILC and returned-candidate Syring--Martin final fits pass the MCMC checks.
Five of nine held-out Bissiri fits fail: replicates 2, 4, 5, 9 and 10. Hence its
all-replicate coverage average is unreliable. Only replicates 3, 6, 7 and 8
pass for every method; their common-subset averages are displayed separately
and must not be interpreted as unconditional DGP coverage.

Across all nine held-out datasets, UILC's conditional-mode coverage is 0.9444
for HPD intervals (dataset-level MCSE 0.0409), and 0.9495 for equal-tailed
intervals. Its HPD coverage against the population NIL target is 0.9529.
By contrast, HPD coverage against the old structural signal is only 0.0020.
Thus the original apparent undercoverage in this selected scenario primarily
reflects the target mismatch. The uncalibrated Syring--Martin candidate gives
conditional-mode HPD coverage 0.9898 with wider intervals (mean width 1.5605,
versus 1.0812 for UILC). These nine replicates are insufficient to establish
nominal coverage or a general improvement from either new method.

The self-contained report is
`sim-study/runs/calibration-toy-20261128-final/index.html`. The adjacent CSVs
separate all-fit results, methods with complete valid fits, and the common
valid subset. The report also records the actual search bounds, targeted
refinements, and all saved calibration sampling checks, including failed
explorations. A fresh run can follow a different Monte Carlo path; the supplied
checkpoints retain the completed experiment.

The optional re-estimated-loss version uses a separate output folder:

```r
other <- run_calibration_toy(B=100L, workers=4L,
  reestimate_loss=TRUE, output="sim-study/runs/calibration-toy-reestimated-loss")
```

After obtaining a calibration object, both main fitting backends accept it:

```r
cal <- calibrate_nils(X,y,beta0,k,c,method="bissiri",
  posterior_sampler=sample_posterior,X_eval=X_grid)
stopifnot(isTRUE(cal$converged), isTRUE(cal$sampling_ok))
fit_R <- worker$fit_nils_gbi(dat,predictor,"M0",calibration=cal)
prepared <- worker$prepare_sim_nils_stan(worker,dat,predictor,"M0",calibration=cal)
fit_Stan <- worker$fit_nils_stan(dat,predictor,calibration=cal)
```

The fitting functions accept a returned candidate weight for diagnostic
comparisons even when calibration failed. Check the calibration flags before
using a new weight for inference; the toy deliberately retains its unsuccessful
Syring--Martin candidate and labels it as such.

The generic functions target X beta. Models with random effects need an augmented
predictor/design and an appropriate posterior callback when calibrating those
effects; the toy has no random or spatial effects. The separate experimental
`src/stan/prepare-data.R` still has its historical standalone calibration; supply
the externally calibrated `w` to it rather than changing that experiment's target.

## Sources checked

- Bissiri, Holmes and Walker (2016), JRSSB 78:1103--1130,
  [doi:10.1111/rssb.12158](https://doi.org/10.1111/rssb.12158), especially
  sections 2.3, 3.2 and 3.4; main paper and the local supplement. The supplement
  covers the KL argument and a UILC quantile example, not a generic numerical
  implementation of the section-3.4 confidence-interval matching proposal.
- Syring and Martin (2019), Biometrika 106:479--486,
  [doi:10.1093/biomet/asy054](https://doi.org/10.1093/biomet/asy054), main paper
  and supplementary section S1. The latter explicitly recommends
  [the authors' GPC repository](https://github.com/nasyring/GPC), inspected at
  commit `5ee32bef9b02d9bff19094f61823598e0aa5e8b3`, including its example R code
  and `GPC/src/Rcpp_qr.cpp`. Its hard-coded example samplers are not used for NIL.

The key assumption in Syring--Martin is consistency for the chosen target;
changing one scalar weight cannot repair an incorrectly specified estimand or
all directions of a misspecified posterior shape.
