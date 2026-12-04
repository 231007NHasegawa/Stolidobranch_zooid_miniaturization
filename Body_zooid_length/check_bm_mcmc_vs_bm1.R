#!/usr/bin/env Rscript
# Compare BayesTraits Continuous Random Walk MCMC ancestral-state posterior samples
# with mvMORPH BM1 maximum-likelihood ancestral estimates at the same nodes.
# All computations use BASE R only. The original analysis is on ln(length in mm).
# This is a descriptive consistency check, NOT an equivalence test.

usage <- function() {
  cat(paste(c(
    "Usage (run from the directory containing all inputs):",
    "  Rscript check_bm_mcmc_vs_bm1.R",
    "  Rscript check_bm_mcmc_vs_bm1.R --logs 'Step2_run*.Log.txt' --out BM_MCMC_BM1_check",
    "",
    "Required files:",
    "  Ancestral_nodes_all_models.csv       v6 output; must contain Model=BM1",
    "  Figure2B_10nodes.csv               Step 5 summary (defines the ten node IDs)",
    "  FIVE BayesTraits Step 2 MCMC *.Log.txt files containing sampled ancestral",
    "    states for all ten nodes. The script auto-finds *.Log.txt if --logs omitted.",
    "",
    "Options:",
    "  --bm FILE          default: Ancestral_nodes_all_models.csv",
    "  --summary FILE     default: Figure2B_10nodes.csv",
    "  --logs PATTERN     wildcard, e.g. 'Step2_run*.Log.txt', or comma-separated files",
    "  --burnin INTEGER   default: 25000000; Iteration column is required",
    "  --trace-scale ln|raw   default: ln (BayesTraits input was ln(length in mm))",
    "  --out DIR          default: BM_MCMC_BM1_check",
    "  --help",
    "",
    "Output CSV files include all ten node-specific percentiles, run-level summaries,",
    "MCMC-to-Step-5 consistency checks, and input-log diagnostics.",
    "Also writes an exact EAP-minus-BM1 decomposition and a lognormal approximation check.",
    "IMPORTANT: Figure3A_posterior_samples.csv contains only N19 and N20 and cannot",
    "replace five full Step 2 ancestral-state logs for this ten-node comparison."
  ), collapse = "\n"), "\n")
}

parse_args <- function(argv) {
  opt <- list(bm = "Ancestral_nodes_all_models.csv",
              summary = "Figure2B_10nodes.csv", logs = NULL,
              burnin = "25000000", `trace-scale` = "ln",
              out = "BM_MCMC_BM1_check")
  if ("--help" %in% argv) { usage(); quit(status = 0) }
  if (length(argv) %% 2 != 0) stop("Each --option needs a value. Run --help.")
  if (length(argv)) for (i in seq(1L, length(argv), by = 2L)) {
    key <- sub("^--", "", argv[i])
    if (!startsWith(argv[i], "--") || !(key %in% names(opt)))
      stop("Unknown option: ", argv[i], ". Run --help.")
    opt[[key]] <- argv[i + 1L]
  }
  if (!(opt[["trace-scale"]] %in% c("ln", "raw")))
    stop("--trace-scale must be 'ln' or 'raw'")
  opt$burnin <- suppressWarnings(as.numeric(opt$burnin))
  if (!is.finite(opt$burnin) || opt$burnin < 0) stop("Invalid --burnin")
  opt
}

read_csv_strict <- function(path, required) {
  if (!file.exists(path)) stop("Missing input file: ", path)
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                fileEncoding = "UTF-8-BOM")
  absent <- setdiff(required, names(x))
  if (length(absent)) stop("File ", path, " lacks columns: ", paste(absent, collapse = ", "))
  x
}

get_logs <- function(selector) {
  if (is.null(selector)) {
    z <- list.files(".", pattern = "\\.Log\\.txt$", ignore.case = TRUE,
                    full.names = TRUE)
  } else if (grepl("[*?]", selector)) {
    z <- Sys.glob(selector)
  } else {
    z <- trimws(strsplit(selector, ",", fixed = TRUE)[[1L]])
  }
  z <- unique(z)
  z <- z[file.exists(z)]
  if (length(z) != 5L) {
    stop("Expected exactly five BayesTraits Step 2 MCMC logs; found ", length(z),
         ". Use --logs 'Step2_run*.Log.txt' (or a comma-separated list).\n",
         "Found: ", paste(basename(z), collapse = ", "))
  }
  z
}

# BayesTraits headers can include prefixes/suffixes such as 'N19', 'N19 (MRCA)',
# 'AncestralState-N19'. Avoid matching N19 when only N190 exists.
node_column <- function(columns, id) {
  ci <- trimws(columns)
  exact <- which(toupper(ci) == toupper(id) | toupper(ci) == toupper(paste0("Est ", id, " - 1")))
  if (length(exact) == 1L) return(exact)
  norm <- toupper(gsub("[^A-Za-z0-9]", "", ci))
  embedded <- which(grepl(paste0("(^|[^A-Za-z0-9])", id, "([^0-9]|$)"),
                         ci, ignore.case = TRUE, perl = TRUE) |
                    endsWith(norm, toupper(id)))
  if (length(embedded) == 1L) return(embedded)
  if (!length(embedded)) return(NA_integer_)
  stop("Ambiguous column for ", id, ": ", paste(ci[embedded], collapse = " | "))
}

find_header <- function(file, ids) {
  cn <- base::file(file, open = "r")
  on.exit(close(cn))
  probe <- readLines(cn, n = 1500L, warn = FALSE)
  if (length(probe) == 0L) stop("Empty logfile: ", file)
  for (i in seq_along(probe)) {
    line <- sub("^\\ufeff", "", probe[i])
    is_tab <- grepl("\t", line, fixed = TRUE)
    fields <- if (is_tab) strsplit(line, "\t", fixed = TRUE)[[1L]] else
      strsplit(trimws(line), "[[:space:]]+")[[1L]]
    if (length(fields) < length(ids) + 1L) next
    hits <- vapply(ids, function(id) {
      j <- tryCatch(node_column(fields, id), error = function(e) NA_integer_)
      !is.na(j)
    }, logical(1L))
    if (all(hits)) return(list(skip = i - 1L, sep = if (is_tab) "\t" else ""))
  }
  stop("Could not find a table header listing all ten Nxx columns in: ", file,
       "\nCheck that this is a STEP 2 ancestral-state MCMC .Log.txt file.")
}

read_step2_log <- function(file, ids, burnin, sample_scale) {
  h <- find_header(file, ids)
  tab <- tryCatch(read.table(file, header = TRUE, sep = h$sep,
                   skip = h$skip, quote = "", comment.char = "",
                   check.names = FALSE, stringsAsFactors = FALSE,
                   fill = TRUE, blank.lines.skip = TRUE),
        error = function(e) stop("Cannot parse ", file, ": ", conditionMessage(e)))
  names(tab) <- sub("^\\ufeff", "", names(tab))
  cols <- vapply(ids, function(id) node_column(names(tab), id), integer(1L))
  if (anyNA(cols)) stop("Missing node column(s) in ", file, ": ",
                        paste(ids[is.na(cols)], collapse = ", "))
  iter_cols <- which(gsub("[^a-z]", "", tolower(names(tab))) %in%
                       c("iteration", "iterations", "iter", "generation", "generations"))
  if (length(iter_cols) > 1) stop("Ambiguous iteration columns in ", file)
  iteration <- if (length(iter_cols) == 1L)
    suppressWarnings(as.numeric(tab[[iter_cols]])) else rep(NA_real_, nrow(tab))
  keep <- rep(TRUE, nrow(tab))
  if (length(iter_cols) == 1L) {
    keep <- is.finite(iteration) & iteration > burnin
  } else {
    stop("No Iteration column recognized in ", file,
         "; cannot verify burn-in removal. Detected first columns: ",
         paste(head(names(tab), 8L), collapse = ", "))
  }
  vals <- sapply(cols, function(j) suppressWarnings(as.numeric(tab[[j]])))
  if (!is.matrix(vals)) vals <- matrix(vals, ncol = length(ids))
  colnames(vals) <- ids
  keep <- keep & apply(is.finite(vals), 1, all)
  n_kept <- sum(keep)
  expected <- seq(burnin + 1000, 100000000, by = 1000)
  if (n_kept != length(expected) || !identical(as.numeric(iteration[keep]), as.numeric(expected)))
    stop("Incomplete, duplicate, or unexpected MCMC iterations in ", file)
  res <- vals[keep, , drop = FALSE]
  if (sample_scale == "raw") {
    if (any(res <= 0)) stop("Raw lengths must be positive in: ", file)
    res <- log(res)
  }
  list(samples_ln = res,
       info = data.frame(File = basename(file),
                         Header_line = h$skip + 1L,
                         Has_iteration = length(iter_cols) == 1L,
                         Original_rows = nrow(tab),
                         Rows_retained = n_kept,
                         Iteration_min_retained = if (length(iter_cols)) min(iteration[keep]) else NA_real_,
                         Iteration_max_retained = if (length(iter_cols)) max(iteration[keep]) else NA_real_,
                         Sample_scale_entered = sample_scale,
                         stringsAsFactors = FALSE))
}

percentile_midrank <- function(samples, point) {
  # Midrank empirical CDF: 50 corresponds to the empirical median.
  100 * (sum(samples < point) + 0.5 * sum(samples == point)) / length(samples)
}

pct_difference <- function(x, reference) 100 * (x / reference - 1)

main <- function() {
  o <- parse_args(commandArgs(trailingOnly = TRUE))
  ml <- read_csv_strict(o$bm, c("Model", "Node_ID", "Estimate_analysis_scale", "Estimate_original_scale"))
  summ <- read_csv_strict(o$summary, c("Node_ID", "Mean_EAP_5runs_mm", "CrI_lower95_mm", "CrI_upper95_mm", "Diagnostic_OK"))
  ids <- as.character(summ$Node_ID)
  if (length(ids) != 10L || anyDuplicated(ids)) {
    stop("Expected exactly 10 unique node IDs in ", o$summary, "; found: ",
         paste(ids, collapse = ", "))
  }
  ok <- tolower(as.character(summ$Diagnostic_OK)) %in% c("true", "t", "1")
  if (any(!ok)) stop("Non-converged MCMC nodes in requested ten: ", paste(ids[!ok], collapse = ", "))
  ml <- ml[ml$Model == "BM1" & ml$Node_ID %in% ids, , drop = FALSE]
  if (nrow(ml) != length(ids) || anyDuplicated(ml$Node_ID))
    stop("BM1 ancestral estimates must have exactly one record per requested node")
  ml <- ml[match(ids, ml$Node_ID), , drop = FALSE]
  ml_ln <- suppressWarnings(as.numeric(ml$Estimate_analysis_scale))
  ml_mm <- suppressWarnings(as.numeric(ml$Estimate_original_scale))
  if (any(!is.finite(ml_ln)) || any(!is.finite(ml_mm) | ml_mm <= 0)) stop("Invalid BM1 ancestral estimates")
  if (any(abs(ml_ln - log(ml_mm)) > 1e-5))
    stop("BM1 ML columns are not related by natural log. Check analysis scale and files.")
  
  tags <- if ("BayesTraits_tag" %in% names(summ)) as.character(summ$BayesTraits_tag) else ids
  if (anyNA(tags) || any(!nzchar(tags)) || anyDuplicated(tags)) stop("Invalid BayesTraits tags")
  log_files <- get_logs(o$logs)
  cat("Reading ", length(log_files), " BayesTraits Step 2 MCMC log files...\n", sep = "")
  run_data <- lapply(log_files, function(f) {
    cat("  ", basename(f), "\n", sep = "")
    read_step2_log(f, tags, o$burnin, o[["trace-scale"]])
  })
  run_labels <- paste0("Run", seq_along(log_files))
  names(run_data) <- run_labels
  samples_by_node <- lapply(seq_along(ids), function(j) unlist(lapply(run_data, function(r) r$samples_ln[, j]), use.names = FALSE))
  names(samples_by_node) <- ids
  n_per_run <- vapply(run_data, function(r) nrow(r$samples_ln), integer(1L))
  if (min(n_per_run) / max(n_per_run) < 0.95)
    warning("Run sample counts differ by more than 5%; check log completeness")
  
  node_rows <- vector("list", length(ids))
  run_rows <- vector("list", length(ids) * length(log_files))
  r_index <- 0L
  for (j in seq_along(ids)) {
    id <- ids[j]
    xx <- samples_by_node[[id]]  # log-transformed MCMC samples (pooled five runs)
    raw_xx <- exp(xx)
    per_run_eap <- vapply(run_data, function(r) mean(exp(r$samples_ln[, j])), numeric(1L))
    q_mm <- as.numeric(quantile(raw_xx, c(.025, .5, .975), names = FALSE))
    eap_five <- mean(per_run_eap)
    eap_pooled <- mean(raw_xx)
    mean_ln <- mean(xx)
    var_ln <- var(xx)
    exp_mean_ln <- exp(mean_ln)
    lognormal_mean <- exp(mean_ln + var_ln / 2)

    # Exact algebraic decomposition (all values in mm):
    # EAP_5runs - BM1 = (EAP_5runs - pooled_EAP)
    #                   + (pooled_EAP - exp(mean(log MCMC)))
    #                   + (exp(mean(log MCMC)) - BM1).
    # The middle term is the exact Jensen gap, which quantifies the effect
    # of taking the arithmetic mean AFTER exponentiating log-scale samples.
    # The first term records any difference between equal-run averaging and
    # pooled-sample averaging (zero if each run has the same number of samples).
    run_weighting_gap <- eap_five - eap_pooled
    jensen_gap <- eap_pooled - exp_mean_ln
    log_center_gap <- exp_mean_ln - ml_mm[j]
    total_gap <- eap_five - ml_mm[j]
    decomp_residual <- total_gap - (run_weighting_gap + jensen_gap + log_center_gap)
    jensen_share <- if (abs(total_gap) > 1e-12) 100 * jensen_gap / total_gap else NA_real_
    ref_eap <- as.numeric(summ$Mean_EAP_5runs_mm[j])
    ref_lo <- as.numeric(summ$CrI_lower95_mm[j])
    ref_hi <- as.numeric(summ$CrI_upper95_mm[j])
    node_rows[[j]] <- data.frame(
      Node_ID = id,
      BM1_ML_ln = ml_ln[j], BM1_ML_mm = ml_mm[j],
      MCMC_n_pooled = length(xx),
      MCMC_mean_ln = mean_ln, MCMC_median_ln = median(xx), MCMC_sd_ln = sd(xx),
      MCMC_median_mm = q_mm[2L],
      MCMC_mean_EAP_5runs_mm = eap_five,
      MCMC_CrI_lower95_mm = q_mm[1L], MCMC_CrI_upper95_mm = q_mm[3L],
      BM1_percentile_in_MCMC = percentile_midrank(xx, ml_ln[j]),
      BM1_minus_MCMC_median_ln = ml_ln[j] - median(xx),
      BM1_minus_MCMC_median_mm = ml_mm[j] - q_mm[2L],
      BM1_vs_MCMC_median_pct = pct_difference(ml_mm[j], q_mm[2L]),
      BM1_vs_MCMC_EAP_pct = pct_difference(ml_mm[j], eap_five),
      Lognormal_approx_MCMC_mean_mm = lognormal_mean,
      # Components of the exact difference between EAP and BM1.
      MCMC_exp_mean_ln_mm = exp_mean_ln,
      MCMC_pooled_EAP_mm = eap_pooled,
      EAP_minus_BM1_mm = total_gap,
      Backtransform_Jensen_gap_mm = jensen_gap,
      Log_center_gap_mm = log_center_gap,
      Run_weighting_gap_mm = run_weighting_gap,
      Backtransform_Jensen_share_of_EAP_minus_BM1_pct = jensen_share,
      Decomposition_residual_mm = decomp_residual,
      # Check how well the lognormal approximation reproduces the MCMC EAP.
      Lognormal_approx_minus_pooled_EAP_mm = lognormal_mean - eap_pooled,
      Lognormal_approx_vs_pooled_EAP_pct = pct_difference(lognormal_mean, eap_pooled),
      Lognormal_predicted_Jensen_gap_mm = lognormal_mean - exp_mean_ln,
      BM1_within_MCMC_95CrI = ml_mm[j] >= q_mm[1L] && ml_mm[j] <= q_mm[3L],
      Step5_EAP_mm = ref_eap,
      Step5_CrI_lower95_mm = ref_lo,
      Step5_CrI_upper95_mm = ref_hi,
      EAP_vs_Step5_pct = pct_difference(eap_five, ref_eap),
      CrI_lower_vs_Step5_pct = pct_difference(q_mm[1L], ref_lo),
      CrI_upper_vs_Step5_pct = pct_difference(q_mm[3L], ref_hi),
      stringsAsFactors = FALSE)
    for (r in seq_along(run_data)) {
      rx <- run_data[[r]]$samples_ln[, j]
      r_index <- r_index + 1L
      run_rows[[r_index]] <- data.frame(Node_ID = id,
        Run = run_labels[r], File = basename(log_files[r]),
        MCMC_n = length(rx), MCMC_EAP_mm = mean(exp(rx)),
        MCMC_median_ln = median(rx),
        BM1_percentile_in_this_run = percentile_midrank(rx, ml_ln[j]),
        BM1_minus_run_median_ln = ml_ln[j] - median(rx),
        stringsAsFactors = FALSE)
    }
  }
  node_summary <- do.call(rbind, node_rows)
  run_summary <- do.call(rbind, run_rows)
  file_diag <- do.call(rbind, lapply(run_data, `[[`, "info"))
  file_diag$Run <- run_labels
  file_diag <- file_diag[c("Run", "File", setdiff(names(file_diag), c("Run", "File")))]
  
  # A mismatch here means we have probably loaded the wrong log files, wrong scale,
  # wrong burn-in, or a different version of the Step 5 analysis.
  mismatch <- apply(abs(as.matrix(node_summary[c("EAP_vs_Step5_pct", "CrI_lower_vs_Step5_pct", "CrI_upper_vs_Step5_pct")])), 1, max) > 2
  node_summary$Trace_matches_Step5_within_2pct <- !mismatch
  if (any(mismatch)) {
    warning("Step 2 traces differ from Step 5 reference by >2% at node(s): ",
            paste(node_summary$Node_ID[mismatch], collapse = ", "),
            ". DO NOT interpret percentile ranks until files/scale/runs are checked.")
  }
  if (!dir.exists(o$out)) dir.create(o$out, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(o$out)) stop("Could not create output directory: ", o$out)
  if (any(abs(node_summary$Decomposition_residual_mm) > 1e-8))
    stop("Back-transformation decomposition identity did not hold. Check calculations.")
  if (any(node_summary$Backtransform_Jensen_gap_mm < -1e-8))
    stop("Negative Jensen gap encountered, which is impossible for finite log samples.")

  write.csv(node_summary, file.path(o$out, "BM_MCMC_vs_BM1_10nodes.csv"), row.names = FALSE, na = "")
  decomp_cols <- c("Node_ID", "BM1_ML_mm", "MCMC_mean_EAP_5runs_mm",
                   "MCMC_exp_mean_ln_mm", "MCMC_pooled_EAP_mm",
                   "EAP_minus_BM1_mm", "Backtransform_Jensen_gap_mm",
                   "Log_center_gap_mm", "Run_weighting_gap_mm",
                   "Backtransform_Jensen_share_of_EAP_minus_BM1_pct",
                   "Lognormal_approx_MCMC_mean_mm",
                   "Lognormal_approx_minus_pooled_EAP_mm",
                   "Lognormal_approx_vs_pooled_EAP_pct",
                   "Lognormal_predicted_Jensen_gap_mm",
                   "Decomposition_residual_mm")
  write.csv(node_summary[decomp_cols],
            file.path(o$out, "Backtransformation_decomposition_10nodes.csv"),
            row.names = FALSE, na = "")
  write.csv(run_summary, file.path(o$out, "BM_MCMC_vs_BM1_by_run.csv"), row.names = FALSE, na = "")
  write.csv(file_diag, file.path(o$out, "Input_log_diagnostics.csv"), row.names = FALSE, na = "")
  capture.output({
    cat("BM-MCMC vs BM1 ML: descriptive consistency check\n")
    cat("The underlying model is BM for both; estimators differ (MCMC posterior vs ML).\n")
    cat("The BayesTraits Step 2 log samples and BM1 ML are compared on the LOG SCALE.\n")
    cat("BM1_percentile_in_MCMC = 100 * empirical posterior CDF(BM1 ln estimate).\n")
    cat("A percentile close to 50 means the BM1 point estimate is close to the posterior median.\n")
    cat("A 45-55% interval is a descriptive guide, NOT a significance or equivalence criterion.\n")
    cat("The 95% CrI belongs only to the BM-MCMC posterior; do not interpret it as a model test.\n")
    cat("MCMC mean EAP is mean(exp(samples)) over runs; BM1 is exp(ML log estimate).\n")
    cat("Step 5 checks should be near zero; values >2% require file/scale verification.\n")
    cat("Exact decomposition (mm): EAP5 - BM1 = run-weighting gap + Jensen gap + log-center gap.\n")
    cat("Jensen gap = pooled mean(exp(log samples)) - exp(mean(log samples)); always >= 0.\n")
    cat("Jensen share = 100 * Jensen gap / (EAP5 - BM1). It can exceed 100% if\n")
    cat("  the log-center gap offsets some of the Jensen gap; it is NOT a probability.\n")
    cat("Lognormal approximation: exp(mean(ln samples) + var(ln samples)/2).\n")
    cat("  This approximation need not equal the empirical EAP exactly.\n\n")
    cat("Input MCMC logs:\n")
    print(file_diag)
    cat("\nTen-node summary:\n")
    print(node_summary[c("Node_ID", "BM1_percentile_in_MCMC",
          "BM1_vs_MCMC_median_pct", "BM1_vs_MCMC_EAP_pct", "EAP_vs_Step5_pct")], row.names=FALSE)
    cat("\nBack-transformation decomposition:\n")
    print(node_summary[c("Node_ID", "EAP_minus_BM1_mm",
          "Backtransform_Jensen_gap_mm", "Log_center_gap_mm",
          "Backtransform_Jensen_share_of_EAP_minus_BM1_pct",
          "Lognormal_approx_vs_pooled_EAP_pct")], row.names = FALSE)
    cat("\nStep 5 consistency check (>2% difference): ",
        if (any(mismatch)) paste(node_summary$Node_ID[mismatch], collapse=", ") else "PASS",
        "\n", sep="")
  }, file = file.path(o$out, "READ_ME_FIRST.txt"))
  cat("\nCompleted. Outputs in: ", normalizePath(o$out), "\n", sep = "")
  cat("  BM_MCMC_vs_BM1_10nodes.csv\n  Backtransformation_decomposition_10nodes.csv\n  BM_MCMC_vs_BM1_by_run.csv\n")
  cat("  Input_log_diagnostics.csv\n  READ_ME_FIRST.txt\n")
  if (any(mismatch)) stop("Step 5 values disagree; inspect READ_ME_FIRST.txt.")
}

tryCatch(main(), error = function(e) {
  message("ERROR: ", conditionMessage(e))
  quit(status = 1L)
})
