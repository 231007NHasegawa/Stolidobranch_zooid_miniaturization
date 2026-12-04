#!/usr/bin/env Rscript
# Conditional probability of specified ancestral-state combinations, given
# observed tip states and a fixed two-state Mk model saved by joint_ASR.R.
# Usage: Rscript joint_state_probability.R [--results-dir output/phytools]
#        [--targets joint_probability_targets.tsv] [--output path.csv]
options(stringsAsFactors = FALSE)
fail <- function(...) stop(paste0(...), call. = FALSE)
if (!requireNamespace('phytools', quietly = TRUE)) fail('Install phytools before reading the saved fit objects.')
if (!requireNamespace('ape', quietly = TRUE)) fail('Install ape.')
args <- commandArgs(trailingOnly = TRUE)
opt <- list(results = 'output/phytools', targets = 'joint_probability_targets.tsv', output = NULL)
while (length(args)) {
  if (length(args) < 2L) fail('Missing argument value: ', args[1L])
  key <- switch(args[1L], '--results-dir' = 'results', '--targets' = 'targets', '--output' = 'output', NULL)
  if (is.null(key)) fail('Unknown argument: ', args[1L])
  opt[[key]] <- args[2L]
  args <- args[-c(1L,2L)]
}
if (is.null(opt$output)) opt$output <- file.path(opt$results, 'joint_state_probabilities.csv')
if (!file.exists(opt$targets)) fail('Target file not found: ', opt$targets)
targets <- read.delim(opt$targets, colClasses = 'character', check.names = FALSE, na.strings = NULL)
if (!all(c('trait','nodes') %in% names(targets)) || !nrow(targets)) fail('Targets must contain trait and nodes columns and at least one row.')
if (!'states' %in% names(targets)) targets$states <- ''
if (any(!grepl('^[A-Za-z][A-Za-z0-9_]*$', targets$trait))) fail('Invalid trait identifier.')
split_csv <- function(x) trimws(strsplit(x, ',', fixed = TRUE)[[1L]])

read_model <- function(trait) {
  path <- file.path(opt$results, trait, 'analysis_objects.rds')
  if (!file.exists(path)) fail('Missing RDS: ', path)
  a <- readRDS(path)
  phy <- a$tree; fit <- a$fit; dat <- a$trait_input; nr <- a$node_results
  if (!inherits(phy, 'phylo') || !ape::is.rooted(phy) || !ape::is.binary(phy)) fail(trait, ': expected rooted bifurcating tree')
  nt <- length(phy$tip.label); nn <- nt + phy$Nnode
  edge <- phy$edge; bl <- phy$edge.length
  if (length(bl) != nrow(edge) || any(!is.finite(bl)) || any(bl < 0)) fail(trait, ': invalid branch lengths')
  if (!all(c('trait','node_id','ape_node','joint_state','state0','state1','marginal_P_state1') %in% names(nr))) fail(trait, ': missing node result columns')
  if (!all(nr$trait == trait) || nrow(nr) != phy$Nnode || anyDuplicated(nr$node_id) || !setequal(nr$ape_node, seq.int(nt+1L,nn))) fail(trait, ': invalid node mapping')
  states <- as.character(fit$states)
  if (length(states) != 2L || anyDuplicated(states) || !all(nr$state0 == states[1L]) || !all(nr$state1 == states[2L])) fail(trait, ': inconsistent state ordering')
  if (anyDuplicated(dat$taxon) || !setequal(dat$taxon, phy$tip.label)) fail(trait, ': inconsistent tip coding')
  obs <- as.character(dat$state[match(phy$tip.label, dat$taxon)])
  if (any(!obs %in% c(states, '-', '?'))) fail(trait, ': invalid tip state')
  pi <- fit$pi
  if (!is.null(names(pi))) pi <- pi[states]
  pi <- as.numeric(pi)
  if (length(pi) != 2L || any(!is.finite(pi)) || any(pi < 0) || abs(sum(pi)-1) > 1e-10) fail(trait, ': invalid root probabilities')
  if (any(abs(pi - 0.5) > 1e-10)) fail(trait, ': saved fit does not have equal root probabilities')
  im <- fit$index.matrix; rates <- fit$rates
  if (!identical(dim(im), c(2L,2L)) || length(rates) != 2L || any(!is.finite(rates)) || any(rates < 0) || !setequal(c(im[1,2],im[2,1]),1:2)) fail(trait, ': invalid ARD rate matrix')
  q01 <- rates[im[1,2]]; q10 <- rates[im[2,1]]; qsum <- q01 + q10
  transition <- function(t) {
    if (qsum == 0) return(diag(2L))
    f <- -expm1(-qsum*t)
    p01 <- q01/qsum*f; p10 <- q10/qsum*f
    matrix(c(1-p01,p10,p01,1-p10),2L,2L)
  }
  P <- lapply(bl, transition)
  kids <- split(seq_len(nrow(edge)), edge[,1])
  root <- setdiff(edge[,1],edge[,2])
  if (length(root) != 1L) fail(trait, ': invalid root')
  tip_lik <- lapply(obs, function(x) if (x %in% c('-', '?')) c(1,1) else as.numeric(states == x))
  # Scaling each partial likelihood prevents underflow in large trees.
  log_likelihood <- function(constraint = integer(nn)) {
    visit <- function(node) {
      if (node <= nt) return(list(v = tip_lik[[node]], logscale = 0))
      v <- c(1,1); logscale <- 0
      for (e in kids[[as.character(node)]]) {
        z <- visit(edge[e,2]); v <- v * as.vector(P[[e]] %*% z$v)
        logscale <- logscale + z$logscale
      }
      if (constraint[node] != 0L) v[-constraint[node]] <- 0
      m <- max(v)
      if (m == 0 || !is.finite(logscale)) return(list(v=c(0,0), logscale=-Inf))
      list(v=v/m, logscale=logscale+log(m))
    }
    z <- visit(root)
    log(sum(pi*z$v)) + z$logscale
  }
  ll <- log_likelihood(); fit_ll <- as.numeric(stats::logLik(fit))
  if (!is.finite(ll) || length(fit_ll) != 1L || !is.finite(fit_ll) || abs(ll-fit_ll) > 1e-6) fail(trait, ': pruning log-likelihood does not match saved fit (', ll, ' vs ', fit_ll, ')')
  list(nr=nr, states=states, nn=nn, q01=q01, q10=q10, ll=ll, fit_ll=fit_ll, likelihood=log_likelihood)
}

cache <- list(); rows <- vector('list', nrow(targets))
for (i in seq_len(nrow(targets))) {
  tr <- targets$trait[i]
  if (is.null(cache[[tr]])) cache[[tr]] <- read_model(tr)
  m <- cache[[tr]]; nodes <- split_csv(targets$nodes[i])
  ix <- match(nodes,m$nr$node_id)
  if (!length(nodes) || anyNA(ix) || anyDuplicated(nodes)) fail(tr, ': invalid or duplicated target nodes')
  requested <- targets$states[i]
  s <- if (is.na(requested) || !nzchar(trimws(requested))) as.character(m$nr$joint_state[ix]) else split_csv(requested)
  codes <- match(s,m$states)
  if (length(s) != length(nodes) || anyNA(codes)) fail(tr, ': target states must be the saved state codes, one per node')
  ids <- m$nr$ape_node[ix]
  mask <- integer(m$nn); mask[ids] <- codes
  llc <- m$likelihood(mask)
  p <- exp(llc-m$ll)
  if (!is.finite(p) || p < 0 || p > 1+1e-10) fail(tr, ': invalid joint probability')
  p <- min(1,p)
  marginal <- vapply(ids, function(id) {x <- integer(m$nn); x[id] <- 2L; exp(m$likelihood(x)-m$ll)}, numeric(1L))
  delta <- max(abs(marginal - m$nr$marginal_P_state1[ix]))
  if (!is.finite(delta) || delta > 1e-6) fail(tr, ': pruning marginal probabilities do not match saved phytools results')
  rows[[i]] <- data.frame(trait=tr, nodes=paste(nodes,collapse=','), states=paste(s,collapse=','), states_binary=paste(codes-1L,collapse=','), joint_probability=p, joint_probability_percent=100*p, marginal_presence=paste(sprintf('%.12g',marginal),collapse=','), q01=m$q01, q10=m$q10, logLik_unconstrained=m$ll, logLik_constrained=llc, saved_fit_logLik=m$fit_ll, max_marginal_abs_difference=delta)
}
dir.create(dirname(opt$output), recursive=TRUE, showWarnings=FALSE)
write.csv(do.call(rbind,rows),opt$output,row.names=FALSE)
message('Results written to: ',opt$output)
