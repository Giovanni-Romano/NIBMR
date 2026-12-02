# Self-contained report for the completed toy experiment. Run from R/.
calibration_toy_report <- function(output='sim-study/runs/calibration-toy-20261128-final') {
  source('src/sim-study/calibration/toy.R')
  suppressPackageStartupMessages(library(ggplot2))
  settings <- readRDS(file.path(output,'settings.rds'))
  cal <- readRDS(file.path(output,'calibrations.rds'))
  evaluation <- read.csv(file.path(output,'evaluation.csv'))
  methods <- c('uilc','bissiri','syring_martin')
  labels <- c('UILC','Bissiri–Holmes–Walker','Syring–Martin')
  for(j in 2:3)if(!isTRUE(cal[[methods[j]]]$converged))
    labels[j] <- paste0(labels[j],' (not calibrated)')
  method_factor <- function(x)factor(x,methods,labels)
  calibration <- do.call(rbind,lapply(methods,function(m) {
    z <- cal[[m]]
    data.frame(method=m,w=z$w,value=if(m=='uilc')NA_real_ else z$value,
      bootstrap_MCSE=if(m=='syring_martin')sd(z$per_bootstrap)/sqrt(length(z$per_bootstrap)) else NA_real_,
      criterion_met=if(m=='uilc')NA else z$criterion_met,
      sampling_ok=if(m=='uilc')NA else z$sampling_ok,
      optimization_ok=if(m=='uilc')NA else z$optimization_ok,
      fresh_verification=if(m=='uilc')NA else z$settings$verified,
      failed_at_w=if(is.null(z$search_failure))NA_real_ else z$search_failure$w,
      failed_bootstrap=paste(z$search_failure$failed_bootstrap,collapse=', '),
      lower_w=if(m=='uilc')NA_real_ else z$settings$w_bounds[1],
      upper_w=if(m=='uilc')NA_real_ else z$settings$w_bounds[2],
      converged=if(m=='uilc')NA else z$converged)
  }))
  write.csv(calibration,file.path(output,'calibration-summary.csv'),row.names=FALSE)
  validation <- evaluation[evaluation$validation,]
  summarize <- function(data) {
    groups <- split(data,interaction(data[c('method','interval','target')],drop=TRUE))
    do.call(rbind,lapply(groups,function(z)data.frame(
      method=z$method[1],interval=z$interval[1],target=z$target[1],replicates=nrow(z),
      coverage=mean(z$coverage),coverage_MCSE=sd(z$coverage)/sqrt(nrow(z)),
      width=mean(z$width),signal_RMSE=mean(z$signal_RMSE),valid_fits=sum(z$sampling_ok))))
  }
  summary_all <- summarize(validation)
  complete_methods <- summary_all[summary_all$valid_fits==summary_all$replicates,]
  matched <- aggregate(sampling_ok~dataset,validation,all)
  matched_ids <- matched$dataset[matched$sampling_ok]
  summary <- if(length(matched_ids))summarize(validation[validation$dataset%in%matched_ids,]) else summary_all[0,]
  write.csv(summary,file.path(output,'validation-summary.csv'),row.names=FALSE)
  write.csv(summary_all,file.path(output,'validation-all-fits.csv'),row.names=FALSE)
  write.csv(complete_methods,file.path(output,'validation-complete-methods.csv'),row.names=FALSE)
  diagnostics <- unique(evaluation[c('dataset','validation','method','parameterization','sampling_ok',
    'chains','draws','max_rhat','min_bulk_ess','min_tail_ess','divergences',
    'treedepth_hits','min_ebfmi')])
  write.csv(diagnostics,file.path(output,'final-fit-diagnostics.csv'),row.names=FALSE)
  validation_status <- aggregate(sampling_ok~method,diagnostics[diagnostics$validation,],sum)
  names(validation_status)[2] <- 'valid_fits'
  validation_status$total_fits <- length(settings$validation_replicates)
  posterior_files <- list.files(file.path(output,'calibration-posteriors'),
    pattern='^posterior-.*[.]rds$',full.names=TRUE)
  calibration_diagnostics <- do.call(rbind,lapply(posterior_files,function(f) {
    z <- readRDS(f)
    p <- z$parameters[!startsWith(z$parameters$variable,'tau2['),]
    problems <- p$variable[p$rhat>=1.01 | p$ess_bulk<400 | p$ess_tail<400]
    data.frame(file=basename(f),w=z$settings$w,backend=z$settings$parameterization,
      verification=isTRUE(z$settings$verification),sampling_ok=z$sampling_ok,
      problem_parameters=paste(problems,collapse=', '),z$diagnostics)
  }))
  write.csv(calibration_diagnostics,file.path(output,'calibration-fit-diagnostics.csv'),row.names=FALSE)

  theme_set(theme_bw(base_size=12))
  validation$method <- method_factor(validation$method)
  summary$method_label <- method_factor(summary$method)
  coverage_plot <- ggplot(validation,aes(method,coverage))+
    geom_hline(yintercept=.95,linetype=2,color='#a33')+
    geom_point(aes(shape=sampling_ok),alpha=.4,
      position=position_jitter(width=.1,height=0,seed=1))+
    scale_shape_manual(values=c('TRUE'=16,'FALSE'=4),name='Sampler passed')+
    geom_point(data=summary,aes(x=method_label,y=coverage),inherit.aes=FALSE,
      shape=23,fill='#0b7285',size=3)+
    facet_grid(interval~target)+coord_cartesian(ylim=c(0,1))+
    labs(x=NULL,y='Average pointwise coverage',
      caption=paste('Dots: independent validation datasets; crosses: failed sampling checks.',
        'Diamonds: mean across',length(matched_ids),'datasets where all methods passed. Dashed: 95%.'))+
    theme(axis.text.x=element_text(angle=25,hjust=1))
  ggsave(file.path(output,'coverage.png'),coverage_plot,width=12,height=7,dpi=160)
  history <- do.call(rbind,lapply(methods[-1],function(m)data.frame(method=m,
    cal[[m]]$history[c('w','value','sampling_ok','verification')])))
  history$method <- method_factor(history$method)
  history_plot <- ggplot(history[is.finite(history$value),],
    aes(w,value,color=sampling_ok,shape=verification))+
    geom_hline(yintercept=.95,linetype=2)+geom_path(aes(group=method),color='grey65')+
    geom_vline(data=history[!is.finite(history$value),],aes(xintercept=w),
      color='#a33',linetype=2)+
    geom_point(size=2.5)+scale_x_log10()+facet_wrap(~method,scales='free_x')+
    labs(x='Learning rate w (log scale)',y='Calibration criterion',color='Sampler passed',
      shape='Fresh verification',
      caption='Red vertical line: evaluation stopped at a failed bootstrap batch; coverage was not estimated.')
  ggsave(file.path(output,'calibration-history.png'),history_plot,width=10,height=4,dpi=160)

  slice_replicate <- if(length(matched_ids))as.integer(sub('.*_r','',matched_ids[1])) else
    settings$validation_replicates[1]
  setup <- prepare_calibration_toy(replicate=slice_replicate,grid_N=settings$grid_N)
  selected <- setup$grid$x2==sort(unique(setup$grid$x2))[ceiling(settings$grid_N/2)]
  structural <- setup$worker$f_true(setup$scenario$predictor,setup$grid$x1,setup$grid$x2)$f
  nil_shift <- calibration_D4_loss_shift(setup$prepared$data$k,setup$prepared$data$c)
  curves <- do.call(rbind,lapply(methods,function(m) {
    fit <- readRDS(file.path(output,paste0(setup$dataset,'-',m,'.rds')))
    ci <- fit$intervals$hpd
    data.frame(method=method_factor(m),x1=setup$grid$x1[selected],
      mean=fit$intervals$mean[selected],lower=ci[selected,1],upper=ci[selected,2],
      structural=structural[selected],mode=structural[selected]+4/sqrt(5)-.5,
      nil=structural[selected]+nil_shift)
  }))
  curve_plot <- ggplot(curves,aes(x1,mean))+
    geom_ribbon(aes(ymin=lower,ymax=upper),fill='#86c5d5',alpha=.5)+
    geom_line(color='#00718a')+geom_line(aes(y=structural),linetype=3)+
    geom_line(aes(y=mode),color='#ba391a')+
    geom_line(aes(y=nil),color='#6b388c',linetype=2)+facet_wrap(~method)+
    labs(subtitle=paste('Dataset:',setup$dataset,
        if(length(matched_ids))'— all three samplers passed' else '— includes sampling failures'),
      x='x1 (x2 fixed near zero)',y='Full predictor',
      caption='Blue: posterior mean / 95% HPD interval. Black dotted: structural signal. Red: conditional mode. Purple dashed: population NIL target.')
  ggsave(file.path(output,'predictor-slice.png'),curve_plot,width=12,height=4,dpi=160)

  calibration_setup <- prepare_calibration_toy(grid_N=settings$grid_N)
  baseline <- readRDS(file.path(output,paste0(calibration_setup$dataset,'-uilc.rds')))
  grid <- calibration_setup$grid
  slice_x2 <- unique(grid$x2)[round(c(.25,.5,.75)*settings$grid_N)]
  g <- grid$x2%in%slice_x2
  oracle <- calibration_setup$worker$f_true(calibration_setup$scenario$predictor,
    grid$x1,grid$x2)$f+calibration_D4_loss_shift(
      calibration_setup$prepared$data$k,calibration_setup$prepared$data$c)
  reference <- drop(calibration_setup$X_eval%*%cal$syring_martin$beta_reference)
  reference_plot <- ggplot(data.frame(grid[g,],mean=baseline$intervals$mean[g],
    lower=baseline$intervals$hpd[g,1],upper=baseline$intervals$hpd[g,2],
    reference=reference[g],truth=oracle[g]),aes(x1,mean))+
    geom_ribbon(aes(ymin=lower,ymax=upper),fill='#86c5d5',alpha=.5)+
    geom_line(color='#00718a')+geom_line(aes(y=reference),linetype=2)+
    geom_line(aes(y=truth),color='#ba391a')+facet_wrap(~x2,
      labeller=labeller(x2=function(x)paste('x2 =',round(as.numeric(x),3))))+
    labs(x='x1 (three fixed x2 slices)',y='Full predictor',
      caption='Calibration dataset. Blue: UILC posterior / 95% HPD interval. Black dashed: Syring–Martin reference. Red: population NIL target.')
  ggsave(file.path(output,'calibration-reference.png'),reference_plot,width=12,height=4,dpi=160)

  escape <- function(x) {
    x <- gsub('&','&amp;',as.character(x),fixed=TRUE)
    x <- gsub('<','&lt;',x,fixed=TRUE); gsub('>','&gt;',x,fixed=TRUE)
  }
  table <- function(d) {
    d[] <- lapply(d,function(x)if(is.numeric(x))format(round(x,4),trim=TRUE) else as.character(x))
    paste0('<div class="scroll"><table><thead><tr>',
      paste0('<th>',escape(names(d)),'</th>',collapse=''),'</tr></thead><tbody>',
      paste(apply(d,1,function(x)paste0('<tr>',paste0('<td>',escape(x),'</td>',collapse=''),'</tr>')),collapse=''),
      '</tbody></table></div>')
  }
  image <- function(name)paste0('<img alt="',name,'" src="data:image/png;base64,',
    base64enc::base64encode(file.path(output,name)),'">')
  initialization <- ''
  narrow_path <- file.path(output,'exploration','low-w-noncentered.rds')
  wide_path <- file.path(output,'exploration','low-w-wide-inits.rds')
  if(file.exists(narrow_path) && file.exists(wide_path)) {
    narrow <- readRDS(narrow_path); wide <- readRDS(wide_path)
    tail_table <- do.call(rbind,lapply(1:4,function(j) {
      rbind(data.frame(start='near fitted curve',chain=j,draws_per_chain=sum(narrow$chain==j),
        t(quantile(narrow$draws[narrow$chain==j,1],c(.025,.5,.975)))),
        data.frame(start='two prior-wide chains',chain=j,draws_per_chain=dim(wide$raw)[1],
        t(quantile(wide$raw[,j,'beta[1]'],c(.025,.5,.975)))))
    }))
    names(tail_table)[4:6] <- c('q025','median','q975')
    write.csv(tail_table,file.path(output,'initialization-check.csv'),row.names=FALSE)
    initialization <- paste0('<h2>Wide-start check at w=0.2</h2><p>',
      'Starting every chain near the fitted curve produced reassuring Rhat/ESS. ',
      'Starting two chains at ±100 (one intercept-prior SD) revealed large posterior tail excursions ',
      'and low tail ESS. This illustrates that within-mode diagnostics alone can miss posterior mass. ',
      'Low-weight toy fits therefore include prior-wide starts. The prior and posterior target are unchanged.</p>',
      table(tail_table))
  }
  bad_cal <- sum(!calibration_diagnostics$sampling_ok)
  bad_final <- sum(!diagnostics$sampling_ok)
  html <- paste0('<!doctype html><html><meta charset="utf-8">',
    '<meta name="viewport" content="width=device-width, initial-scale=1"><title>NIL calibration toy</title>',
    '<style>body{font:16px system-ui;max-width:1250px;margin:40px auto;padding:0 20px;line-height:1.5}',
    'table{border-collapse:collapse;font-size:13px}th,td{padding:7px 10px;border-bottom:1px solid #ddd;text-align:right}',
    'th{background:#eef3f4}.scroll{overflow:auto}img{width:100%;height:auto}.note{padding:16px;background:#fff3d8}',
    'h2{margin-top:2em}code{background:#eef3f4}</style><body><h1>NIL learning-rate calibration</h1>',
    '<p>D4–X1, n=250, TPRS k=10. One calibration dataset (replicate 1); ',
    length(settings$validation_replicates),' independent validation datasets. B=',settings$B,
    ' fixed pairs-bootstrap samples; ',if(settings$reestimate_loss)'bootstrap loss scales re-estimated' else 'observed-data loss scales held fixed',
    '. The target is 95% average pointwise coverage of the full predictor on a ',
    settings$grid_N,'×',settings$grid_N,' grid.</p>',
    '<div class="note"><strong>Interpretation:</strong> the original D4 errors have mode 1.28885, ',
    'so the old structural-signal coverage is not conditional-mode coverage. Both are shown, together with ',
    'the population NIL target. These oracle targets are used only for evaluation. Calibration targets the loss-risk minimizer.</div>',
    '<p><strong>Held-out sampling checks:</strong></p>',table(validation_status),
    '<p>The Bissiri matching criterion and held-out sampling checks are separate requirements. ',
    'Syring–Martin results labelled “not calibrated” use the closest valid candidate, not a solution of its 95% criterion.</p>',
    '<h2>Calibration results</h2>',
    table(calibration[c('method','w','value','criterion_met','sampling_ok','converged')]),
    '<details><summary>Full calibration settings and checks</summary>',table(calibration),'</details>',
    '<p>Bissiri: posterior probability inside basic bootstrap confidence intervals. Syring–Martin: bootstrap coverage ',
    'of shortest connected 95% posterior intervals. The pointwise average is an explicit adaptation of the papers’ criteria. ',
    'UILC is retained exactly as previously implemented (numerator 1/2). A satisfied numerical criterion does not establish reliable calibration ',
    'when sampling or optimization checks fail. The Syring–Martin search stops at a failed evaluation; ',
    'unconverged candidates are labelled and shown as diagnostic comparisons.</p>',image('calibration-history.png'),
    '<h2>The estimated reference and the true function</h2>',image('calibration-reference.png'),
    '<p>The bootstrap criterion uses an estimated reference function. At this sample size that reference can ',
    'differ from the population NIL target, even when the UILC intervals already cover that target well. ',
    'Matching a bootstrap criterion and improving true-function coverage are separate empirical questions.</p>',
    '<h2>Independent validation</h2>',image('coverage.png'),
    '<h3>Methods with valid fits on every validation dataset</h3>',table(complete_methods),
    '<p>These rows retain all ',length(settings$validation_replicates),
    ' independent datasets for each listed method. A method missing here has at least one sampling failure.</p>',
    '<h3>Comparison of all methods on the common valid subset</h3>',
    '<p>The primary averages use the same ',length(matched_ids),
    ' datasets for all methods: each must pass sampling checks for every method. ',
    'This screened subset may be unrepresentative and does not estimate unconditional coverage over the DGP. ',
    'Passing a sampling check is not evidence that an unsuccessful learning-rate calibration succeeded.</p>',table(summary),
    '<details><summary>All fits, including sampling failures (descriptive only)</summary>',
    table(summary_all),'</details>',
    '<p>MCSE is calculated across independent dataset-level coverage averages, not across grid points. ',
    length(settings$validation_replicates),' validation datasets and ',settings$B,
    ' bootstrap samples provide a toy demonstration, not a precise coverage study. ',
    'A fixed weight reused on other datasets need not give the data-specific calibration target.</p>',
    '<p>signal_RMSE is the posterior mean’s error relative to the indicated function on the evaluation grid.</p>',
    image('predictor-slice.png'),'<h2>Sampling checks</h2><p>',bad_cal,' of ',nrow(calibration_diagnostics),
    ' saved calibration fits and ',bad_final,' of ',nrow(diagnostics),' final fits fail at least one check. ',
    'The calibration-fit count includes exploration and retries saved at their final attempt. ',
    'Checks: Rhat &lt; 1.01, bulk/tail ESS ≥ 400, no divergences or maximum-treedepth hits, E-BFMI ≥ .3.</p>',
    '<p>For this TPRS k=10 design, beta[1] is the intercept, beta[2:3] are the linear x1/x2 coefficients, ',
    'beta[4:11] and beta[12:19] are the nonlinear x1/x2 coefficients. ',
    'tau[1:2] are linear-block SDs and tau[3:4] nonlinear-block SDs; z denotes noncentred latent coefficients.</p>',
    table(diagnostics),'<details><summary>All calibration posterior fits</summary>',table(calibration_diagnostics),'</details>',
    initialization,
    '<h2>Computation and assumptions</h2><p>Posterior backend: ',settings$parameterization,
    ' (auto selects noncentred at w ≤ 1 and marginal above 1; healthy cached fits from either equivalent backend can be reused)',
    '. The marginal backend analytically integrates each common Gaussian/inverse-gamma variance block and ',
    'draws its variance from the exact inverse-gamma conditional afterward. The coefficient posterior and all priors are unchanged. ',
    'The production M5 model is unchanged. Importance reuse multiplies draws by exp[−(w_new−w_old) × summed NIL loss]; ',
    'it never tempers the prior. Fresh MCMC verifies candidates that meet the calibration tolerance. ',
    'An unsuccessful search returns its closest valid candidate without that additional calibration verification; ',
    'the final original-data fits still have their own sampling checks. Importance-weight ESS is distinct from MCMC ESS.</p>',
    '<p>Unpenalized NIL minimization is nonconvex: ',settings$full_optim_starts,' full-data starts and ',
    settings$optim_starts,' starts per bootstrap are compared. This is a numerical approximation, not a proof of global optimization. ',
    'A sampled loss below a claimed empirical minimum is flagged. The basis and prior stay fixed during pairs resampling.</p>',
    '<h2>References and code</h2><p><a href="https://doi.org/10.1111/rssb.12158">Bissiri, Holmes &amp; Walker (2016), §3.4</a>; ',
    '<a href="https://doi.org/10.1093/biomet/asy054">Syring &amp; Martin (2019), Algorithm 1</a>; ',
    '<a href="https://github.com/nasyring/GPC">authors’ GPC implementation</a>. ',
    'The generic functions are in <code>src/01c-calibration.R</code>; the toy and methodology notes are in ',
    '<code>src/sim-study/calibration/</code>. CSV files alongside this report contain the numerical results and diagnostics.</p></body></html>')
  writeLines(html,file.path(output,'index.html'))
  invisible(list(calibration=calibration,summary=summary,diagnostics=diagnostics))
}
if(sys.nframe()==0L)calibration_toy_report()
