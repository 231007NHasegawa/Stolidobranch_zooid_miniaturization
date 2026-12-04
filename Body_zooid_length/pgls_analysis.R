# PGLS on natural-log body/zooid lengths; study-specific groups supplied by Python.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 10L || anyDuplicated(args[seq(1,10,2)])) stop('Expected five paired options')
opt <- setNames(args[seq(2,10,2)], args[seq(1,10,2)])
if (!setequal(names(opt), c('--tree','--data','--groups','--baseline','--out'))) stop('Invalid options')
for (pkg in c('ape','phylolm')) if (!requireNamespace(pkg, quietly=TRUE)) stop('Install R package: ', pkg)
out <- opt[['--out']]
if (!dir.exists(out)) stop('Output directory missing')
path <- function(n) file.path(out,n)
dat0 <- read.csv(opt[['--data']], stringsAsFactors=FALSE)
mem <- read.csv(opt[['--groups']], stringsAsFactors=FALSE)
phy0 <- ape::read.nexus(opt[['--tree']])
if (!inherits(phy0,'phylo') || !ape::is.rooted(phy0) || is.null(phy0$edge.length) || any(!is.finite(phy0$edge.length)) || any(phy0$edge.length < 0) || anyDuplicated(phy0$tip.label)) stop('Invalid rooted tree')
if (anyDuplicated(dat0$Taxon) || !all(dat0$Taxon %in% phy0$tip.label) || !all(dat0$Coloniality %in% 0:1) || !all(is.finite(dat0$Length_mm) & dat0$Length_mm > 0) || !all(is.finite(dat0$ln_length_mm)) || any(abs(log(dat0$Length_mm)-dat0$ln_length_mm)>1e-12)) stop('Invalid PGLS data')
if (!all(mem$Kind %in% c('exclude','describe')) || !all(mem$Selected %in% 0:1)) stop('Invalid membership')
rownames(dat0) <- dat0$Taxon
extra <- setdiff(phy0$tip.label,dat0$Taxon)
phy <- if(length(extra)) ape::drop.tip(phy0,extra) else phy0
dat0 <- dat0[phy$tip.label,,drop=FALSE]
get_groups <- function(kind) {
  m <- mem[mem$Kind==kind,,drop=FALSE]
  setNames(lapply(unique(m$Name),function(n) {
    x <- m[m$Name==n,,drop=FALSE]
    if (anyDuplicated(x$Taxon) || !setequal(x$Taxon,dat0$Taxon)) stop('Invalid membership: ',n)
    x$Taxon[x$Selected==1L]
  }),unique(m$Name))
}
scenarios <- get_groups('exclude')
groups <- get_groups('describe')
baseline <- opt[['--baseline']]
if (!baseline %in% names(scenarios) || length(scenarios[[baseline]])!=0L) stop('Invalid baseline')
descriptive <- do.call(rbind,lapply(names(groups),function(g) {
  x <- dat0[groups[[g]],'Length_mm']; if (!length(x)) stop('Empty group: ',g)
  data.frame(Group=g,N=length(x),Min_mm=min(x),Max_mm=max(x),Mean_mm=mean(x))
}))
write.csv(descriptive,path('Descriptive_statistics.csv'),row.names=FALSE)
results <- list()
detailed <- c('Response: ln(length in mm); predictor: coloniality (0=solitary, 1=colonial).',
 'BM is the main covariance model; estimated Pagel lambda is a sensitivity analysis.',
 'Two-sided t tests with N-2 residual df; approximate normal Wald intervals on the log scale.',
 'Exponentiated coefficients represent geometric-mean length ratios.',
 'AIC is not comparable across different OTU sets. Association is not causal.', '')
for (scenario in names(scenarios)) {
  removed <- scenarios[[scenario]]
  local_phy <- if(length(removed)) ape::drop.tip(phy,removed) else phy
  dat <- dat0[local_phy$tip.label,,drop=FALSE]
  stopifnot(identical(dat$Taxon,local_phy$tip.label))
  n0 <- sum(dat$Coloniality==0L); n1 <- sum(dat$Coloniality==1L)
  if(min(n0,n1)<2L) stop('Insufficient observations: ',scenario)
  message(scenario,': N=',nrow(dat),'; solitary=',n0,'; colonial=',n1)
  for (model in c('BM','lambda')) {
    base <- data.frame(Scenario=scenario,Model=model,N=nrow(dat),N_solitary=n0,N_colonial=n1,N_removed=length(removed),Excluded_taxa=paste(sort(removed),collapse='; '))
    fit <- tryCatch(phylolm::phylolm(ln_length_mm~Coloniality,data=dat,phy=local_phy,model=model),error=function(e)e)
    detailed <- c(detailed,paste('=====',scenario,model,'====='))
    if(inherits(fit,'error')) {
      row <- cbind(base,data.frame(beta_log=NA_real_,SE_beta=NA_real_,t_value=NA_real_,p_value=NA_real_,Ratio_colonial_to_solitary=NA_real_,Ratio_CI_lower_Wald=NA_real_,Ratio_CI_upper_Wald=NA_real_,logLik=NA_real_,AIC=NA_real_,Pagels_lambda=NA_real_,Error=conditionMessage(fit)))
      detailed <- c(detailed,conditionMessage(fit),'')
    } else {
      b <- unname(stats::coef(fit)['Coloniality']); se <- sqrt(stats::vcov(fit)['Coloniality','Coloniality'])
      tval <- b/se; pval <- 2*stats::pt(abs(tval),df=nrow(dat)-2L,lower.tail=FALSE)
      ci <- b+c(-1,1)*stats::qnorm(.975)*se
      row <- cbind(base,data.frame(beta_log=b,SE_beta=se,t_value=tval,p_value=pval,Ratio_colonial_to_solitary=exp(b),Ratio_CI_lower_Wald=exp(ci[1]),Ratio_CI_upper_Wald=exp(ci[2]),logLik=as.numeric(stats::logLik(fit)),AIC=stats::AIC(fit),Pagels_lambda=if(model=='lambda') as.numeric(fit$optpar) else 1,Error=''))
      detailed <- c(detailed,capture.output(summary(fit)),'')
    }
    results[[length(results)+1L]] <- row
  }
}
res <- do.call(rbind,results)
res$Delta_beta_vs_full <- NA_real_
for(model in c('BM','lambda')) {
  i <- res$Model==model; b <- res$beta_log[i & res$Scenario==baseline]
  if(length(b)==1L && is.finite(b)) res$Delta_beta_vs_full[i] <- res$beta_log[i]-b
}
write.csv(res,path('PGLS_results.csv'),row.names=FALSE)
writeLines(detailed,path('PGLS_model_summaries.txt'))
writeLines(capture.output(sessionInfo()),path('R_session_info.txt'))
print(descriptive,row.names=FALSE)
print(res[,c('Scenario','Model','N','beta_log','SE_beta','t_value','p_value','Ratio_colonial_to_solitary','Pagels_lambda','AIC','Error')],row.names=FALSE)
if(any(nzchar(res$Error)) || any(!is.finite(res$beta_log)) || any(!is.finite(res$SE_beta)) || any(!is.finite(res$p_value))) stop('One or more model fits failed or were nonfinite')
