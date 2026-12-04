#!/usr/bin/env Rscript
# Generic phylogenetic model sensitivity analysis of ONE continuous trait.
# Models: BM1 (single-rate Brownian), BMS (two-rate BM = mvMORPH BMM), OU1.
# Requires: ape, phytools, mvMORPH. Use --help for command-line arguments.
# Outputs use maximum-likelihood fits and conditional GLS ancestral estimates;
# they are NOT Bayesian posterior estimates or posterior credible intervals.

usage <- function() {
  cat(paste(c(
    "Usage:",
    "  Rscript model_sensitivity.R --tree TREE --data CSV --clade-file FILE --value-col COLUMN --out DIRECTORY [OPTIONS]",
    "  Rscript model_sensitivity.R --tree TREE --data CSV --clade-node NODE_ID --tags COMMANDS --value-col COLUMN --out DIRECTORY [OPTIONS]",
    "",
    "Required:",
    "  --tree          Rooted, fully bifurcating Newick or NEXUS tree (branch lengths > 0)",
    "  --data          CSV with one row per tree tip; missing trait values may be NA/blank/-/?",
    "  --clade-file    Text file with one focal-clade tip name per line, or CSV with a Taxon column",
    "  --clade-node    Existing internal node ID from --tags (alternative to --clade-file)",
    "  --value-col     Numeric column containing the continuous trait",
    "  --out           NEW output directory (must be empty/nonexistent)",
    "",
    "Optional:",
    "  --tags FILE         BayesTraits AddTag / AddMRCA commands; missing node IDs auto-filled",
    "  --taxon-col NAME    Taxon-name CSV column (default: Taxon)",
    "  --input-scale X     raw or ln (default: raw)",
    "  --analysis-scale X  raw or ln (default: raw); raw->ln takes natural log",
    "  --stem-regime X     outside or inside (default: outside), BMS rate on focal stem",
    "  --include-stem X    true or false (default: true), stem in edge comparison",
    "  --tree-format X     auto, nexus, or newick (default: auto)",
    "  --seed INTEGER      RNG seed (default: 20261118)",
    "  --fit-method X      rpf, inverse, or pseudoinverse (default: inverse)",
    "  OU1 root states: BOTH root=FALSE and root=TRUE are fitted and reported.",
    "  --ou-optimizer X    auto, L-BFGS-B, or Nelder-Mead (default: auto)",
    "  --ou-maxit INT      Maximum optimizer iterations per OU attempt (default: 20000)",
    "  --validate-only     Validate inputs, mapping, and regimes; do not fit models",
    "  --help              Print this help",
    "",
    "Note: Both OU root parameterizations are retained in the SAME output tables.",
    "      Four fitted configurations: BM1, BMS, OU1_rootFALSE, OU1_rootTRUE.",
    "Output percent changes are computed only when both endpoints are positive."
  ), collapse = "\n"), "\n")
}

parse_args <- function(args) {
  opts <- list("tree" = NULL, "data" = NULL, "clade-file" = NULL,
               "clade-node" = NULL, "value-col" = NULL, "out" = NULL,
               "tags" = NULL, "taxon-col" = "Taxon", "input-scale" = "raw",
               "analysis-scale" = "raw", "stem-regime" = "outside",
               "include-stem" = "true", "tree-format" = "auto", "seed" = "20261118",
               "fit-method" = "inverse",
               "ou-optimizer" = "auto", "ou-maxit" = "20000",
               "validate-only" = FALSE)
  if ("--help" %in% args || length(args) == 0L) { usage(); quit(status = 0) }
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a == "--validate-only") { opts[["validate-only"]] <- TRUE; i <- i + 1L; next }
    if (!startsWith(a, "--")) stop("Unknown argument: ", a)
    key <- substring(a, 3L)
    if (!(key %in% names(opts)) || key == "validate-only") stop("Unknown option: ", a)
    if (i == length(args) || startsWith(args[i + 1L], "--")) stop("Missing value after ", a)
    opts[[key]] <- args[i + 1L]; i <- i + 2L
  }
  for (key in c("tree", "data", "value-col", "out")) {
    if (is.null(opts[[key]]) || !nzchar(opts[[key]])) stop("Missing --", key)
  }
  if (xor(is.null(opts[["clade-file"]]), is.null(opts[["clade-node"]])) == FALSE) {
    stop("Specify exactly one of --clade-file or --clade-node")
  }
  if (!is.null(opts[["clade-node"]]) && is.null(opts[["tags"]])) {
    stop("--clade-node requires --tags")
  }
  for (key in c("input-scale", "analysis-scale")) {
    if (!opts[[key]] %in% c("raw", "ln")) stop("--", key, " must be raw or ln")
  }
  if (opts[["input-scale"]] == "ln" && opts[["analysis-scale"]] == "raw") {
    stop("ln input must use --analysis-scale ln (no implicit exp conversion)")
  }
  if (!opts[["stem-regime"]] %in% c("inside", "outside")) stop("--stem-regime: use inside/outside")
  if (!opts[["include-stem"]] %in% c("true", "false")) stop("--include-stem: use true/false")
  if (!opts[["tree-format"]] %in% c("auto", "nexus", "newick")) stop("--tree-format: use auto/nexus/newick")
  if (!opts[["fit-method"]] %in% c("rpf", "inverse", "pseudoinverse")) stop("--fit-method: use rpf/inverse/pseudoinverse")
  if (!opts[["ou-optimizer"]] %in% c("auto", "L-BFGS-B", "Nelder-Mead")) {
    stop("--ou-optimizer must be auto, L-BFGS-B, or Nelder-Mead")
  }
  m <- suppressWarnings(as.integer(opts[["ou-maxit"]]))
  if (length(m) != 1L || is.na(m) || m < 100L || m > 1000000L) {
    stop("--ou-maxit must be an integer between 100 and 1000000")
  }
  opts[["ou-maxit"]] <- m
  seed <- suppressWarnings(as.integer(opts[["seed"]]))
  if (length(seed) != 1L || is.na(seed) || seed < 0L) stop("--seed must be a non-negative integer")
  opts[["seed"]] <- seed
  opts
}

check_file <- function(path, role) {
  if (!file.exists(path) || dir.exists(path)) stop("Missing ", role, " file: ", path)
}
read_tree <- function(path, format) {
  if (format == "auto") {
    probe <- readLines(path, n = 20L, warn = FALSE)
    format <- if (any(grepl("#NEXUS|begin[[:space:]]+trees", probe, ignore.case = TRUE))) "nexus" else "newick"
  }
  tr <- if (format == "nexus") ape::read.nexus(path) else ape::read.tree(path)
  if (inherits(tr, "multiPhylo") || !inherits(tr, "phylo")) stop("Provide exactly ONE phylogenetic tree")
  if (length(tr$tip.label) < 4L) stop("At least four tips are required")
  if (any(!nzchar(tr$tip.label)) || anyDuplicated(tr$tip.label)) stop("Tree tip labels must be nonempty and unique")
  if (!ape::is.rooted(tr)) stop("Tree must be rooted")
  if (!ape::is.binary(tr)) stop("Tree must be fully bifurcating (polytomies are not handled)")
  if (is.null(tr$edge.length) || any(!is.finite(tr$edge.length)) || any(tr$edge.length <= 0)) {
    stop("All tree branches must have strictly positive finite lengths")
  }
  tr
}

descendant_tips <- function(tr, node) {
  n <- length(tr$tip.label)
  if (node <= n) return(tr$tip.label[node])
  ape::extract.clade(tr, node)$tip.label
}

parse_node_tags <- function(tr, path = NULL) {
  n <- length(tr$tip.label)
  ids <- as.character((n + 1L):(n + tr$Nnode))
  result <- data.frame(APE_node = as.integer(ids), Node_ID = sprintf("I%0*d", max(3L, nchar(tr$Nnode)), seq_len(tr$Nnode)),
                       Source = "auto", Tag_tip_1 = "", Tag_tip_2 = "", stringsAsFactors = FALSE)
  if (is.null(path)) return(result)
  lines <- trimws(readLines(path, warn = FALSE))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  tags <- strsplit(grep("^AddTag[[:space:]]+", lines, value = TRUE), "[[:space:]]+")
  mrcas <- strsplit(grep("^AddMRCA[[:space:]]+", lines, value = TRUE), "[[:space:]]+")
  if (!length(tags)) stop("No AddTag lines in --tags file")
  if (any(lengths(tags) != 4L)) stop("AddTag commands must be: AddTag LABEL TIP1 TIP2")
  tag_ids <- vapply(tags, `[[`, character(1), 2L)
  if (anyDuplicated(tag_ids)) stop("Repeated AddTag node IDs")
  if (any(lengths(mrcas) != 3L)) stop("AddMRCA commands must be: AddMRCA LABEL TAG_LABEL")
  mrca_ids <- vapply(mrcas, `[[`, character(1), 2L)
  mrca_tags <- vapply(mrcas, `[[`, character(1), 3L)
  if (anyDuplicated(mrca_ids) || !setequal(mrca_ids, tag_ids) || !all(mrca_ids == mrca_tags)) {
    stop("AddMRCA lines must match each AddTag LABEL exactly once")
  }
  mapped <- integer(length(tags))
  for (i in seq_along(tags)) {
    two <- tags[[i]][3:4]
    if (length(unique(two)) != 2L || !all(two %in% tr$tip.label)) {
      stop("Invalid/duplicate AddTag taxa for ", tag_ids[i])
    }
    m <- ape::getMRCA(tr, two)
    if (is.null(m) || m <= n) stop("AddTag did not map to an internal node: ", tag_ids[i])
    mapped[i] <- as.integer(m)
  }
  if (anyDuplicated(mapped)) stop("Multiple AddTag labels resolve to the SAME ancestor: ", paste(tag_ids[duplicated(mapped)], collapse = ", "))
  idx <- match(mapped, result$APE_node)
  result$Node_ID[idx] <- tag_ids
  result$Source[idx] <- "BayesTraits"
  result$Tag_tip_1[idx] <- vapply(tags, `[[`, character(1), 3L)
  result$Tag_tip_2[idx] <- vapply(tags, `[[`, character(1), 4L)
  if (anyDuplicated(result$Node_ID)) {
    # Automatic ID collision is rare but possible if supplied tags resemble Ixxx.
    auto <- which(result$Source == "auto")
    result$Node_ID[auto] <- paste0("AUTO_", result$APE_node[auto])
    if (anyDuplicated(result$Node_ID)) stop("Node ID collision between supplied and automatic labels")
  }
  result
}

read_clade <- function(path, taxon_col = "Taxon") {
  if (grepl("\\.csv$", path, ignore.case = TRUE)) {
    tab <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!(taxon_col %in% names(tab))) stop("Clade CSV needs column '", taxon_col, "'")
    result <- trimws(as.character(tab[[taxon_col]]))
  } else {
    result <- trimws(readLines(path, warn = FALSE))
    result <- result[nzchar(result) & !startsWith(result, "#")]
  }
  if (length(result) < 2L || anyNA(result) || any(!nzchar(result)) || anyDuplicated(result)) {
    stop("Clade list needs >=2 unique, nonempty species labels")
  }
  result
}

read_trait <- function(path, tips, taxon_col, value_col, input_scale, analysis_scale) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!(taxon_col %in% names(d)) || !(value_col %in% names(d))) {
    stop("Trait CSV missing --taxon-col or --value-col; available: ", paste(names(d), collapse = ", "))
  }
  taxa <- trimws(as.character(d[[taxon_col]]))
  if (anyNA(taxa) || any(!nzchar(taxa)) || anyDuplicated(taxa) || !setequal(taxa, tips)) {
    stop("Trait CSV must have exactly one row for EACH tree tip (missing values are permitted)")
  }
  raw <- trimws(as.character(d[[value_col]]))
  raw[is.na(raw) | raw %in% c("", "NA", "NaN", "-", "?", "null", "NULL")] <- NA_character_
  values <- suppressWarnings(as.numeric(raw))
  if (any(!is.na(raw) & (!is.finite(values) | is.na(values)))) {
    bad <- taxa[!is.na(raw) & (!is.finite(values) | is.na(values))]
    stop("Non-numeric or infinite trait values for: ", paste(bad, collapse = ", "))
  }
  names(values) <- taxa
  values <- values[tips]
  if (analysis_scale == "ln" && input_scale == "raw") {
    if (any(!is.na(values) & values <= 0)) stop("Natural log requires positive observed values")
    values <- log(values)
  }
  if (sum(is.finite(values)) < 4L) stop("At least four observed trait values required")
  matrix(values, ncol = 1L, dimnames = list(tips, "trait"))
}

write_csv <- function(d, out, name) write.csv(d, file.path(out, name), row.names = FALSE, na = "")
fit_one <- function(name, expr) {
  message("Fitting ", name, " ...")
  # Keep the pre-unwind call stack if mvMORPH raises an error.  The generic
  # outer tryCatch at the end of the script otherwise hides its origin.
  fit <- tryCatch(
    withCallingHandlers(expr, error = function(e) {
      calls <- sys.calls()
      rendered <- vapply(calls, function(cl) paste(deparse(cl, width.cutoff = 140L), collapse = " "), character(1))
      tail_n <- min(22L, length(rendered))
      message("\n===== ", name, " diagnostic call stack (last ", tail_n, " calls) =====")
      for (i in seq.int(max(1L, length(rendered) - tail_n + 1L), length(rendered))) {
        message(sprintf("[%02d] %s", i, rendered[i]))
      }
      message("===== end of diagnostic call stack =====\n")
    }),
    error = function(e) stop(name, ": ", conditionMessage(e), call. = FALSE)
  )
  if (is.null(fit$LogLik) || !is.finite(as.numeric(fit$LogLik)[1])) stop(name, " returned invalid log-likelihood")
  if (!is.null(fit$convergence) && length(fit$convergence)) {
    cv <- suppressWarnings(as.numeric(fit$convergence)[1])
    if (is.finite(cv) && cv != 0) stop(name, " optimizer did not converge (code ", cv, ")")
  }
  fit
}


# Refit the SAME OU1 model by more than one numerical optimization algorithm.
# This does not change the biological model, the likelihood or the root option.
# A nonzero optimizer convergence code is never accepted merely because the
# Hessian diagnostic prints "a reliable solution has been reached".
fit_ou_with_retries <- function(tr, vals, opts, out, root_value) {
  if (!identical(root_value, TRUE) && !identical(root_value, FALSE)) stop("Invalid OU root state")
  model_label <- if (root_value) "OU1_rootTRUE" else "OU1_rootFALSE"
  methods <- if (identical(opts[["ou-optimizer"]], "auto")) {
    c("L-BFGS-B", "Nelder-Mead")
  } else opts[["ou-optimizer"]]
  attempts <- vector("list", length(methods))
  successful_fits <- list()
  successful_ll <- numeric(0)
  for (i in seq_along(methods)) {
    opt <- methods[i]
    message("Fitting ", model_label, " [", opt, "] ...")
    ans <- tryCatch(
      mvMORPH::mvOU(
        tr, vals, model = "OU1", method = opts[["fit-method"]],
        param = list(root = root_value, vcv = "fixedRoot", decomp = "cholesky"),
        optimization = opt, control = list(maxit = opts[["ou-maxit"]]),
        diagnostic = TRUE, echo = FALSE
      ),
      error = function(e) e
    )
    if (inherits(ans, "error")) {
      status <- NA_integer_
      ll <- NA_real_
      hessian <- NA_character_
      msg <- conditionMessage(ans)
    } else {
      status <- if (!is.null(ans$convergence) && length(ans$convergence) == 1L) {
        suppressWarnings(as.integer(ans$convergence))
      } else NA_integer_
      ll <- if (!is.null(ans$LogLik) && length(ans$LogLik) == 1L) {
        suppressWarnings(as.numeric(ans$LogLik))
      } else NA_real_
      hessian <- if (!is.null(ans$hess.values)) paste(ans$hess.values, collapse = ";") else ""
      msg <- if (!is.null(ans$param$opt$message)) {
        paste(as.character(ans$param$opt$message), collapse = " ")
      } else ""
    }
    ok <- !is.na(status) && status == 0L && is.finite(ll)
    attempts[[i]] <- data.frame(
      Model = model_label, OU_root_independent = root_value, Attempt = i,
      Optimizer = opt, Convergence_code = status,
      LogLik = ll, Hessian_diagnostic = hessian,
      Accepted = ok, Optimizer_message = msg, stringsAsFactors = FALSE
    )
    message(model_label, " [", opt, "]: convergence=", if (is.na(status)) "NA" else status,
            "; LogLik=", if (is.finite(ll)) format(ll, digits=10) else "NA",
            "; accepted=", ok)
    if (ok) {
      successful_fits[[opt]] <- ans
      successful_ll[opt] <- ll
    }
  }
  attempts <- do.call(rbind, attempts)
  write_csv(attempts, out, paste0(model_label, "_fit_attempts.csv"))
  if (!length(successful_fits)) {
    stop(model_label, ": no optimizer reached convergence=0 with finite LogLik. ",
         "See ", model_label, "_fit_attempts.csv. A non-converged fit must not be reported.")
  }
  if (length(successful_ll) > 1L && diff(range(successful_ll)) > 1e-3) {
    warning(model_label, " converged with different log-likelihoods across optimizers; ",
            "inspect ", model_label, "_fit_attempts.csv for a possible local optimum")
  }
  best_optimizer <- names(successful_ll)[which.max(successful_ll)]
  message("Selected ", model_label, " fit: ", best_optimizer, " (best converged LogLik=",
          format(successful_ll[[best_optimizer]], digits = 10), ")")
  fit <- successful_fits[[best_optimizer]]
  attr(fit, "accepted_optimizer") <- best_optimizer
  fit
}

main <- function() {
  o <- parse_args(commandArgs(trailingOnly = TRUE))
  for (k in c("tree", "data", "clade-file", "tags")) if (!is.null(o[[k]])) check_file(o[[k]], k)
  out <- o[["out"]]
  if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE)) > 0L) {
    stop("Output directory is not empty; choose a NEW --out to avoid mixing results: ", out)
  }
  needed <- c("ape", "phytools", "mvMORPH")
  absent <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(absent)) stop("Install required R packages: ", paste(absent, collapse = ", "))
  set.seed(o[["seed"]])
  tr <- read_tree(o[["tree"]], o[["tree-format"]])
  n <- length(tr$tip.label)
  maps <- parse_node_tags(tr, o[["tags"]])
  vals <- read_trait(o[["data"]], tr$tip.label, o[["taxon-col"]], o[["value-col"]], o[["input-scale"]], o[["analysis-scale"]])
  obs <- sum(is.finite(vals[, 1]))
  miss <- tr$tip.label[is.na(vals[, 1])]

  if (!is.null(o[["clade-file"]])) {
    focal_taxa <- read_clade(o[["clade-file"]], o[["taxon-col"]])
    if (!all(focal_taxa %in% tr$tip.label)) stop("Focal-clade species absent from tree: ", paste(setdiff(focal_taxa, tr$tip.label), collapse = ", "))
    focal_node <- ape::getMRCA(tr, focal_taxa)
    if (!setequal(focal_taxa, descendant_tips(tr, focal_node))) {
      stop("The supplied taxa are NOT the complete descendants of a monophyletic clade. Check clade file and tree")
    }
  } else {
    p <- match(o[["clade-node"]], maps$Node_ID)
    if (is.na(p) || maps$Source[p] != "BayesTraits") stop("Unknown --clade-node tag: ", o[["clade-node"]])
    focal_node <- maps$APE_node[p]
    focal_taxa <- descendant_tips(tr, focal_node)
  }
  if (focal_node == n + 1L) stop("Focal clade cannot be the entire tree; there must be an outside regime")
  if (length(focal_taxa) < 2L || length(focal_taxa) >= n) stop("Focal clade must contain 2..(n-1) taxa")
  if (sum(!is.na(vals[focal_taxa, 1])) < 2L || sum(!is.na(vals[setdiff(tr$tip.label, focal_taxa), 1])) < 2L) {
    stop("At least two observed species within AND outside the focal clade are required")
  }
  par_edge <- which(tr$edge[, 2] == focal_node)
  if (length(par_edge) != 1L) stop("Focal ancestor has no unique stem edge")
  parent_node <- tr$edge[par_edge, 1]
  focal_id <- maps$Node_ID[match(focal_node, maps$APE_node)]
  parent_id <- maps$Node_ID[match(parent_node, maps$APE_node)]
  mapped <- phytools::paintSubTree(tr, node = focal_node, state = "Inside", anc.state = "Outside",
                                   stem = o[["stem-regime"]] == "inside")
  if (!setequal(colnames(mapped$mapped.edge), c("Inside", "Outside"))) stop("BMS mapping did not produce exactly two regimes")
  if (!isTRUE(all.equal(unname(rowSums(mapped$mapped.edge)), unname(mapped$edge.length),
                        tolerance = 1e-7, check.attributes = FALSE))) stop("Mapped regime lengths differ from branch lengths")
  inside_time <- mapped$mapped.edge[, "Inside"]
  if (sum(inside_time > 0) == 0L || sum(mapped$mapped.edge[, "Outside"] > 0) == 0L) {
    stop("BMS did not assign both Inside and Outside branch lengths")
  }
  # Verify the exact two-regime assignment on EVERY edge (not just the stem).
  descendants_of <- function(node) {
    ch <- tr$edge[tr$edge[, 1] == node, 2]
    if (!length(ch)) return(integer(0))
    c(ch, unlist(lapply(ch, descendants_of), use.names = FALSE))
  }
  expected_inside_children <- descendants_of(focal_node)
  if (o[["stem-regime"]] == "inside") expected_inside_children <- c(focal_node, expected_inside_children)
  expected_inside_length <- ifelse(tr$edge[, 2] %in% expected_inside_children, tr$edge.length, 0)
  if (any(abs(inside_time - expected_inside_length) > 1e-7)) {
    stop("Unexpected BMS regime mapping: some branches assigned to the wrong regime")
  }

  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  maps$Descendant_count <- vapply(maps$APE_node, function(x) length(descendant_tips(tr, x)), integer(1))
  maps$Descendant_taxa <- vapply(maps$APE_node, function(x) paste(sort(descendant_tips(tr, x)), collapse = ";"), character(1))
  maps$Contains_missing_tip <- vapply(maps$APE_node, function(x) any(descendant_tips(tr, x) %in% miss), logical(1))
  write_csv(maps, out, "Node_mapping.csv")
  focus <- data.frame(Focal_node_ID = focal_id, Focal_APE_node = focal_node,
                      Parent_node_ID = parent_id, Parent_APE_node = parent_node,
                      Focal_tip_count = length(focal_taxa),
                      Focal_taxa = paste(sort(focal_taxa), collapse = ";"),
                      Stem_BMS_regime = o[["stem-regime"]], stringsAsFactors = FALSE)
  write_csv(focus, out, "Focal_clade_definition.csv")
  write_csv(data.frame(APE_edge_index = seq_len(nrow(tr$edge)), Parent_APE = tr$edge[, 1],
                       Child_APE = tr$edge[, 2], Length = tr$edge.length,
                       Inside_length = mapped$mapped.edge[, "Inside"],
                       Outside_length = mapped$mapped.edge[, "Outside"]), out, "Regime_map_edges.csv")
  write_csv(data.frame(Taxon = tr$tip.label, Value_on_analysis_scale = vals[, 1],
                       Observed = is.finite(vals[, 1]), stringsAsFactors = FALSE), out, "Observed_trait_data.csv")
  paths <- c(o[["tree"]], o[["data"]], o[["clade-file"]], o[["tags"]]); paths <- paths[!vapply(paths, is.null, logical(1))]
  write_csv(data.frame(Role = c("tree", "data", if (!is.null(o[["clade-file"]])) "clade" else NULL,
                                if (!is.null(o[["tags"]])) "tags" else NULL),
                       File = paths, MD5 = unname(tools::md5sum(paths))), out, "Input_manifest.csv")
  write_csv(data.frame(Option = names(o), Value = vapply(o, function(x) if (is.null(x)) "" else as.character(x), character(1))),
            out, "Parameters.csv")
  writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
  message("Validated: ", n, " tips, ", tr$Nnode, " nodes, ", obs, " observed values, ", length(miss), " missing")
  message("Fit method: ", o[["fit-method"]], "; OU variants: root=FALSE and root=TRUE")
  message("Focal clade: ", focal_id, " (", length(focal_taxa), " tips); parent: ", parent_id)
  if (o[["validate-only"]]) { message("Validation finished. No models were fitted. Output: ", out); return(invisible(NULL)) }

  fits <- list(
    BM1 = fit_one("BM1", mvMORPH::mvBM(tr, vals, model = "BM1", method = o[["fit-method"]], param = list(constraint = FALSE, smean = TRUE, trend = FALSE), diagnostic = TRUE, echo = FALSE)),
    BMS = fit_one("BMS", mvMORPH::mvBM(mapped, vals, model = "BMM", method = o[["fit-method"]], param = list(constraint = FALSE, smean = TRUE, trend = FALSE), diagnostic = TRUE, echo = FALSE))
  )
  # Retain the two successful BM fits if the OU optimization ultimately fails.
  saveRDS(fits, file.path(out, "Fitted_BM1_BMS.rds"))
  # Two separate OU1 parameterizations, with unambiguous names everywhere.
  # The same tree, trait values, covariance parameterization and optimizers
  # are used for both root assumptions.
  fits[["OU1_rootFALSE"]] <- fit_ou_with_retries(tr, vals, o, out, FALSE)
  fits[["OU1_rootTRUE"]] <- fit_ou_with_retries(tr, vals, o, out, TRUE)
  attempts <- rbind(
    read.csv(file.path(out, "OU1_rootFALSE_fit_attempts.csv"), check.names = FALSE),
    read.csv(file.path(out, "OU1_rootTRUE_fit_attempts.csv"), check.names = FALSE)
  )
  write_csv(attempts, out, "OU1_fit_attempts.csv")

  model_table <- do.call(rbind, lapply(names(fits), function(nm) {
    f <- fits[[nm]]
    LL <- as.numeric(f$LogLik)[1]
    AIC <- as.numeric(f$AIC)[1]
    if (!is.finite(AIC)) stop("Missing AIC for ", nm)
    k0 <- (AIC + 2 * LL) / 2
    if (abs(k0 - round(k0)) > 1e-5 || k0 <= 0) stop("Cannot infer model parameter count for ", nm)
    k <- as.integer(round(k0))
    corrected <- if (obs > k + 1L) AIC + (2 * k * (k + 1))/(obs - k - 1L) else NA_real_
    data.frame(Model = nm, N_tree_tips = n, N_observed = obs, N_missing = length(miss),
               K = k, LogLik = LL, AIC = AIC, AICc = corrected, stringsAsFactors = FALSE)
  }))
  basis <- if (all(is.finite(model_table$AICc))) "AICc" else "AIC"
  if (basis == "AIC") warning("AICc is not defined for every model; comparing models by AIC instead")
  metric <- model_table[[basis]]
  model_table$Comparison_basis <- basis
  model_table$Delta <- metric - min(metric)
  z <- exp(-0.5 * model_table$Delta)
  model_table$Weight <- z / sum(z)
  write_csv(model_table, out, "Model_comparison.csv")
  # Primary comparison excludes the independent-root sensitivity variant.
  primary <- model_table[model_table$Model != "OU1_rootTRUE", , drop = FALSE]
  primary_basis <- if (all(is.finite(primary$AICc))) "AICc" else "AIC"
  primary$Comparison_basis <- primary_basis
  primary$Delta <- primary[[primary_basis]] - min(primary[[primary_basis]])
  weights <- exp(-0.5 * primary$Delta)
  primary$Weight <- weights / sum(weights)
  write_csv(primary, out, "Model_comparison_primary.csv")

  # Store BOTH OU parameterizations in a single, clearly labeled CSV.
  ou_parameter_rows <- lapply(c("OU1_rootFALSE", "OU1_rootTRUE"), function(nm) {
    fit <- fits[[nm]]
    root_independent <- identical(nm, "OU1_rootTRUE")
    if (is.null(fit$param$root) || !identical(fit$param$root, root_independent)) {
      stop("OU root state stored by fitted model does not match ", nm)
    }
    theta <- as.numeric(fit$theta)
    alpha <- as.numeric(fit$alpha)
    sigma <- as.numeric(fit$sigma)
    if (!length(theta) || !length(alpha) || !length(sigma) ||
        any(!is.finite(c(theta, alpha, sigma)))) stop("Invalid OU parameters in ", nm)
    data.frame(
      Model = nm, OU_root_independent = root_independent,
      OU_root_assumption = if (root_independent)
        "root state independently estimated from optimum" else
        "root state constrained equal to optimum",
      Theta_values_analysis_scale = paste(format(theta, digits = 12L), collapse = ";"),
      Theta_count = length(theta),
      Alpha_values = paste(format(alpha, digits = 12L), collapse = ";"),
      Sigma_values = paste(format(sigma, digits = 12L), collapse = ";"),
      LogLik = as.numeric(fit$LogLik)[1],
      AICc = model_table$AICc[match(nm, model_table$Model)],
      Convergence_code = as.integer(fit$convergence)[1],
      Selected_optimizer = as.character(attr(fit, "accepted_optimizer")),
      stringsAsFactors = FALSE
    )
  })
  write_csv(do.call(rbind, ou_parameter_rows), out, "OU1_parameters.csv")

  # Report Brownian rate estimates without requiring readers to open an RDS.
  bm_rate_rows <- data.frame(
    Model = c("BM1", "BMS", "BMS"),
    Regime = c("All", "Outside", "Inside"),
    Sigma2_on_analysis_scale = c(
      as.numeric(fits[["BM1"]]$sigma)[1],
      as.numeric(fits[["BMS"]]$sigma[, , "Outside"])[1],
      as.numeric(fits[["BMS"]]$sigma[, , "Inside"])[1]
    ), stringsAsFactors = FALSE
  )
  write_csv(bm_rate_rows, out, "BM_rate_parameters.csv")

  to_original <- function(x) {
    y <- if (o[["analysis-scale"]] == "ln") exp(x) else x
    if (any(!is.finite(y))) warning("Nonfinite back-transformed estimate; inspect model parameters")
    y
  }
  anc_all <- list(); tips_all <- list(); anc_by_model <- list(); tip_by_model <- list()
  for (nm in names(fits)) {
    use_tree <- if (nm == "BMS") mapped else tr
    a <- mvMORPH::estim(use_tree, vals, fits[[nm]], asr = TRUE)
    est <- as.matrix(a$estimates); se <- as.matrix(a$se)
    nodekeys <- as.character(maps$APE_node)
    if (is.null(rownames(est)) || is.null(rownames(se)) || !all(nodekeys %in% rownames(est)) ||
        !all(nodekeys %in% rownames(se)) || ncol(est) != 1L || ncol(se) != 1L) {
      stop("Unexpected ancestral node IDs/dimensions returned for ", nm)
    }
    v <- as.numeric(est[nodekeys, 1]); s <- as.numeric(se[nodekeys, 1])
    if (any(!is.finite(v)) || any(!is.finite(s)) || any(s < 0)) stop("Invalid GLS estimates for ", nm)
    anc_by_model[[nm]] <- setNames(v, maps$Node_ID)
    anc_all[[nm]] <- data.frame(Model = nm, Node_ID = maps$Node_ID, APE_node = maps$APE_node,
                                Estimate_analysis_scale = v, Conditional_SE_analysis_scale = s,
                                Estimate_original_scale = to_original(v),
                                Approx_lower95_original_scale = to_original(v - 1.96*s),
                                Approx_upper95_original_scale = to_original(v + 1.96*s),
                                Missing_descendant = maps$Contains_missing_tip,
                                stringsAsFactors = FALSE)
    filled <- vals[, 1]
    if (anyNA(filled)) {
      im <- mvMORPH::estim(use_tree, vals, fits[[nm]], asr = FALSE)
      imv <- as.matrix(im$estimates)
      if (is.null(rownames(imv)) || !all(tr$tip.label %in% rownames(imv)) || ncol(imv) != 1L) {
        stop("Unexpected imputed tip layout for ", nm)
      }
      filled <- as.numeric(imv[tr$tip.label, 1]); names(filled) <- tr$tip.label
    } else names(filled) <- tr$tip.label
    if (any(!is.finite(filled))) stop("Missing/nonfinite imputed tip estimates for ", nm)
    tip_by_model[[nm]] <- filled
    tips_all[[nm]] <- data.frame(Model = nm, Taxon = tr$tip.label,
                                 Observed_or_imputed = ifelse(is.na(vals[, 1]), "imputed", "observed"),
                                 Estimate_analysis_scale = unname(filled),
                                 Estimate_original_scale = to_original(unname(filled)),
                                 stringsAsFactors = FALSE)
  }
  write_csv(do.call(rbind, anc_all), out, "Ancestral_nodes_all_models.csv")
  write_csv(do.call(rbind, tips_all), out, "Tips_observed_or_imputed_by_model.csv")
  focal_rows <- do.call(rbind, anc_all)
  write_csv(focal_rows[focal_rows$Node_ID %in% c(focal_id, parent_id), ], out, "Focal_ancestor_estimates.csv")

  # Collect the full set of edges strictly inside the focal clade, optionally with its stem.
  descendant_nodes <- function(node) {
    children <- tr$edge[tr$edge[, 1] == node, 2]
    if (!length(children)) return(integer(0))
    c(children, unlist(lapply(children, descendant_nodes), use.names = FALSE))
  }
  edge_children <- descendant_nodes(focal_node)
  if (o[["include-stem"]] == "true") edge_children <- c(focal_node, edge_children)
  edge_indices <- which(tr$edge[, 2] %in% edge_children)
  expected_edges <- 2L * length(focal_taxa) - 2L + as.integer(o[["include-stem"]] == "true")
  if (length(edge_indices) != expected_edges) stop("Unexpected edge count: ", length(edge_indices), " expected ", expected_edges)
  id_of <- function(node) if (node <= n) tr$tip.label[node] else maps$Node_ID[match(node, maps$APE_node)]
  state_of <- function(node, nm) if (node <= n) unname(tip_by_model[[nm]][tr$tip.label[node]]) else unname(anc_by_model[[nm]][id_of(node)])
  edges <- do.call(rbind, lapply(names(fits), function(nm) {
    do.call(rbind, lapply(edge_indices, function(j) {
      par <- tr$edge[j, 1]; child <- tr$edge[j, 2]
      a <- state_of(par, nm); b <- state_of(child, nm)
      ao <- to_original(a); bo <- to_original(b)
      pct <- if (is.finite(ao) && is.finite(bo) && ao > 0 && bo > 0) 100 * (bo/ao - 1) else NA_real_
      data.frame(Model = nm, Edge_index = j,
                 Parent_ID_or_taxon = id_of(par), Child_ID_or_taxon = id_of(child),
                 Is_focal_stem = child == focal_node,
                 Child_is_missing_tip = child <= n && is.na(vals[tr$tip.label[child], 1]),
                 Parent_estimate_analysis_scale = a, Child_estimate_analysis_scale = b,
                 Delta_analysis_scale = b - a,
                 Parent_original_scale = ao, Child_original_scale = bo,
                 Relative_change_percent = pct, stringsAsFactors = FALSE)
    }))
  }))
  write_csv(edges, out, "Focal_clade_edges_all_models.csv")

  # In addition to the focal edges, record every edge of the input tree.
  # An unobserved tip is imputed for model fitting/ASR but its terminal edge
  # is NOT treated as observed evidence in the all-tree direction comparison.
  all_edges <- do.call(rbind, lapply(names(fits), function(nm) {
    do.call(rbind, lapply(seq_len(nrow(tr$edge)), function(j) {
      par <- tr$edge[j, 1]; child <- tr$edge[j, 2]
      a <- state_of(par, nm); b <- state_of(child, nm)
      ao <- to_original(a); bo <- to_original(b)
      missing_tip <- child <= n && is.na(vals[tr$tip.label[child], 1])
      pct <- if (!missing_tip && is.finite(ao) && is.finite(bo) && ao > 0 && bo > 0) {
        100 * (bo / ao - 1)
      } else NA_real_
      data.frame(Model = nm, Edge_index = j,
                 Parent_ID_or_taxon = id_of(par), Child_ID_or_taxon = id_of(child),
                 Is_focal_stem = child == focal_node,
                 Is_in_focal_edges = j %in% edge_indices,
                 BMS_regime = if (mapped$mapped.edge[j, "Inside"] > 0) "Inside" else "Outside",
                 Child_is_missing_tip = missing_tip,
                 Parent_estimate_analysis_scale = a, Child_estimate_analysis_scale = b,
                 Delta_analysis_scale = if (missing_tip) NA_real_ else b - a,
                 Parent_original_scale = ao, Child_original_scale = bo,
                 Relative_change_percent = pct,
                 stringsAsFactors = FALSE)
    }))
  }))
  write_csv(all_edges, out, "All_tree_edges_all_models.csv")
  # Simple reproducible summary by tree region and model, excluding imputed-tip edges.
  edge_summary <- do.call(rbind, lapply(split(all_edges, all_edges$Model), function(df) {
    do.call(rbind, lapply(c("Full_tree", "Focal_edges", "Outside_focal_edges"), function(area) {
      sub <- switch(area, Full_tree = df, Focal_edges = df[df$Is_in_focal_edges, ],
                    Outside_focal_edges = df[!df$Is_in_focal_edges, ])
      delta <- sub$Relative_change_percent
      data.frame(Model = unique(df$Model), Region = area,
                 N_edges = nrow(sub), N_evaluable = sum(is.finite(delta)),
                 N_decrease = sum(delta < 0, na.rm = TRUE),
                 N_increase = sum(delta > 0, na.rm = TRUE),
                 N_zero = sum(delta == 0, na.rm = TRUE), stringsAsFactors = FALSE)
    }))
  }))
  write_csv(edge_summary, out, "Edge_direction_summary.csv")
  writeLines(c(
    "BM1: single-rate Brownian motion (mvMORPH model='BM1').",
    "BMS: two-rate BM (mvMORPH model='BMM') with independent Inside/Outside variances, shared ancestral mean.",
    paste("Focal stem BMS regime:", o[["stem-regime"]]),
    "OU1_rootFALSE: one optimum, root=FALSE, fixedRoot covariance.",
    "OU1_rootTRUE: one optimum, root=TRUE, fixedRoot covariance with independent root state.",
    "OU1_parameters.csv reports both OU root assumptions and their corresponding estimates.",
    "OU1_fit_attempts.csv and per-variant files record optimization diagnostics; only converged results are retained.",
    "All models use the same ORIGINAL full tree and the same observed tips; missing tips are not pruned.",
    "MISSING tip trait values are inferred conditional on the fitted model (mvMORPH estim).",
    "All internal-node estimates are conditional GLS estimates under ML-fitted model parameters.",
    "Approximate 95% intervals use +/-1.96 conditional GLS SE; they omit model-parameter uncertainty and are NOT Bayesian CrIs.",
    "Model comparison uses AICc when defined for all three models, otherwise uses AIC with a warning.",
    "Regime assignment is assumed fixed, not inferred; BMS is not a test of the evolutionary origin of the chosen regime.",
    "Relative changes are point-estimate ratios on the original scale (only positive endpoints), NOT posterior mean ratios.",
    "All_tree_edges_all_models.csv excludes the unobserved terminal tip from direction counts (NA), though its imputed estimate is shown for transparency.",
    "The model table contains FOUR fits: BM1, BMS, OU1_rootFALSE, OU1_rootTRUE; OU variants differ in the root assumption.",
    "This evaluates model sensitivity; it does not provide Bayesian model probabilities or prove causation."
  ), file.path(out, "Analysis_notes.txt"))
  saveRDS(fits, file.path(out, "Fitted_models.rds"))
  message("Finished: ", normalizePath(out))
  print(model_table)
  invisible(model_table)
}

tryCatch(main(), error = function(e) { message("ERROR: ", conditionMessage(e)); quit(status = 1) })
