#!/usr/bin/env Rscript
# Configuration-driven marginal and joint ML ancestral-state reconstruction.
# Generates its own node lookup using the same ranking rule as binary_trait.py.
# This script is independent of particular taxa, clade names, and node numbers.

options(stringsAsFactors = FALSE)

fail <- function(...) stop(paste0(...), call. = FALSE)

required_packages <- c("ape", "phytools", "jsonlite")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    fail("Required R package is not installed: ", pkg,
         ". Install it with install.packages(c(",
         paste(sprintf("'%s'", required_packages), collapse = ", "), ")).")
  }
}

parse_args <- function(args) {
  out <- list(inputs = "input", results = "output", config = "config.json",
              traits = NULL, outdir = NULL)
  i <- 1L
  while (i <= length(args)) {
    a <- args[[i]]
    if (a %in% c("--inputs", "--results-dir", "--config", "--traits", "--outdir")) {
      if (i == length(args)) fail("Missing value after ", a)
      val <- args[[i + 1L]]
      key <- switch(a, "--inputs" = "inputs", "--results-dir" = "results",
                    "--config" = "config", "--traits" = "traits", "--outdir" = "outdir")
      out[[key]] <- val
      i <- i + 2L
    } else {
      fail("Unknown argument: ", a,
           "\nUsage: Rscript joint_ASR.R [--inputs input] [--results-dir output] [--config config.json] [--traits trait1,trait2] [--outdir output/phytools]")
    }
  }
  out
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
inputs_dir <- normalizePath(args$inputs, mustWork = TRUE)
dir.create(args$results, recursive = TRUE, showWarnings = FALSE)
results_dir <- normalizePath(args$results, mustWork = TRUE)
config_file <- normalizePath(args$config, mustWork = TRUE)
reference_lookup_file <- file.path(results_dir, "node_lookup.tsv")
tree_file <- file.path(inputs_dir, "tree.nexus")
if (!file.exists(tree_file)) fail("Tree file not found: ", tree_file)
out_root <- if (is.null(args$outdir)) file.path(results_dir, "phytools") else args$outdir
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
out_root <- normalizePath(out_root, mustWork = TRUE)

config <- jsonlite::fromJSON(config_file, simplifyVector = FALSE)
if (is.null(config$traits) || !length(config$traits)) fail("config.json must contain a non-empty 'traits' object.")
trait_names <- names(config$traits)
if (is.null(trait_names) || any(!nzchar(trait_names)) || anyDuplicated(trait_names)) {
  fail("Trait identifiers in config.json must be unique and non-empty.")
}
trait_states <- lapply(config$traits, function(x) {
  st <- unlist(x$states, use.names = FALSE)
  if (length(st) != 2L || anyNA(st) || any(!nzchar(st)) || anyDuplicated(st)) {
    fail("Each trait must define exactly two distinct non-empty state codes in config.json.")
  }
  as.character(st)
})
if (!is.null(args$traits)) {
  selected <- unique(trimws(strsplit(args$traits, ",", fixed = TRUE)[[1L]]))
  unknown <- setdiff(selected, trait_names)
  if (!length(selected) || length(unknown)) fail("Unknown or empty trait selection: ", paste(unknown, collapse = ", "))
  trait_names <- trait_names[trait_names %in% selected]
}

phy <- ape::read.nexus(tree_file)
if (inherits(phy, "multiPhylo")) fail("tree.nexus must contain exactly one tree.")
if (!ape::is.rooted(phy)) fail("The input tree must be rooted.")
if (!ape::is.binary(phy)) fail("The input tree must be fully bifurcating.")
if (is.null(phy$edge.length) || any(!is.finite(phy$edge.length)) || any(phy$edge.length < 0)) {
  fail("The input tree must have finite, non-negative branch lengths.")
}
if (anyDuplicated(phy$tip.label)) fail("The input tree contains duplicated tip labels.")
ntip <- ape::Ntip(phy)
nnode <- phy$Nnode

# Reproduce binary_trait.py::build_node_tags: distance, depth, ASCII
# descendant signature. Accumulate distance in root-to-node order.
if (any(!grepl("^[A-Za-z0-9_.-]+$", phy$tip.label))) {
  fail("Tip names must use letters/digits/_.- only.")
}
if (nnode != ntip - 1L) fail("Unexpected internal node count.")
internal_nodes <- seq.int(ntip + 1L, ntip + nnode)
root <- setdiff(phy$edge[, 1L], phy$edge[, 2L])
if (length(root) != 1L) fail("Expected exactly one root.")
children <- split(seq_len(nrow(phy$edge)), phy$edge[, 1L])
distances <- numeric(ntip + nnode)
depths <- integer(ntip + nnode)
descendants <- vector("list", ntip + nnode)
visit <- function(node, distance, depth) {
  distances[node] <<- distance
  depths[node] <<- depth
  if (node <= ntip) {
    descendants[[node]] <<- phy$tip.label[node]
  } else {
    edges <- children[[as.character(node)]]
    if (length(edges) != 2L) fail("Expected two children per internal node.")
    for (edge in edges) {
      visit(phy$edge[edge, 2L], distance + phy$edge.length[edge], depth + 1L)
    }
    descendants[[node]] <<- sort(
      unlist(descendants[phy$edge[edges, 2L]], use.names = FALSE),
      method = "radix")
  }
}
visit(root, 0, 0L)
signature <- vapply(descendants[internal_nodes], paste, character(1), collapse = ",")
ordered <- internal_nodes[order(distances[internal_nodes], depths[internal_nodes],
                                signature, method = "radix")]
width <- max(2L, nchar(as.character(nnode)))
ids <- sprintf(paste0("N%0", width, "d"), seq_len(nnode))
tags <- sprintf(paste0("T%0", width, "d"), seq_len(nnode))
representative <- function(node, child) {
  edge <- children[[as.character(node)]][child]
  descendants[[phy$edge[edge, 2L]]][1L]
}
lookup <- data.frame(
  node_id = ids, tag_id = tags, is_root = as.integer(ordered == root),
  distance_from_root = sprintf("%.12g", distances[ordered]),
  topological_depth = depths[ordered],
  n_descendant_tips = lengths(descendants[ordered]),
  representative_tip_a = vapply(ordered, representative, character(1), child = 1L),
  representative_tip_b = vapply(ordered, representative, character(1), child = 2L),
  all_descendant_tips = vapply(descendants[ordered], paste, character(1), collapse = ","),
  stringsAsFactors = FALSE)
if (anyDuplicated(lookup$all_descendant_tips)) fail("Duplicate internal node signatures.")

# Compare against previous lookups if present, without requiring them.
check_lookup <- function(path) {
  if (!file.exists(path)) return(invisible(NULL))
  lines <- readLines(path, warn = FALSE)
  # Accept legacy files written with literal backslash-t separators.
  if (length(lines) && !grepl("\t", lines[1L], fixed = TRUE)) {
    lines <- gsub("\\t", "\t", lines, fixed = TRUE)
  }
  old <- utils::read.delim(text = paste(lines, collapse = "\n"), check.names = FALSE,
                           stringsAsFactors = FALSE, colClasses = "character")
  if (!all(c("node_id", "all_descendant_tips") %in% names(old)) ||
      nrow(old) != nnode || anyDuplicated(old$node_id) ||
      !setequal(old$node_id, lookup$node_id)) {
    fail("Invalid existing node lookup: ", path)
  }
  old <- old[match(lookup$node_id, old$node_id), , drop = FALSE]
  if (!identical(old$all_descendant_tips, lookup$all_descendant_tips)) {
    fail("Generated node IDs differ from existing lookup: ", path,
         ". Review the tree and use a fresh results directory.")
  }
  message("Node identifiers verified against: ", path)
}
lookup_file <- file.path(out_root, "node_lookup.tsv")
check_lookup(reference_lookup_file)
check_lookup(lookup_file)
utils::write.table(lookup, lookup_file, sep = "\t", quote = FALSE, row.names = FALSE)
lookup$ape_node <- ordered
node_by_ape <- setNames(lookup$node_id, as.character(lookup$ape_node))

read_trait <- function(trait, states) {
  path <- file.path(inputs_dir, trait, "trait_data.txt")
  if (!file.exists(path)) fail("Trait input not found: ", path)
  dat <- utils::read.table(path, header = FALSE, sep = "", quote = "", comment.char = "",
                           colClasses = "character", fileEncoding = "UTF-8-BOM")
  if (ncol(dat) != 2L) fail(trait, ": expected two columns (taxon and state), without a header.")
  names(dat) <- c("taxon", "state")
  if (anyDuplicated(dat$taxon) || !setequal(dat$taxon, phy$tip.label)) {
    fail(trait, ": taxon labels must match tree tip labels exactly.")
  }
  valid <- c(states, "-", "?")
  if (any(!dat$state %in% valid)) {
    fail(trait, ": invalid state code(s): ", paste(setdiff(unique(dat$state), valid), collapse = ", "))
  }
  if (!all(states %in% dat$state)) fail(trait, ": both states must be represented among the tips.")
  dat <- dat[match(phy$tip.label, dat$taxon), , drop = FALSE]
  X <- matrix(0, nrow = ntip, ncol = 2L, dimnames = list(phy$tip.label, states))
  for (i in seq_len(ntip)) {
    if (dat$state[i] %in% c("-", "?")) X[i, ] <- c(1, 1)
    else X[i, dat$state[i]] <- 1
  }
  list(dat = dat, X = X, path = path)
}

extract_joint <- function(x) {
  z <- x$ace
  if (is.data.frame(z)) {
    if ("state" %in% names(z)) vals <- as.character(z[["state"]])
    else if (ncol(z) == 1L) vals <- as.character(z[[1L]])
    else fail("Unexpected multi-column phytools joint state output.")
    names(vals) <- rownames(z)
  } else if (is.matrix(z)) {
    if (ncol(z) != 1L) fail("Unexpected multi-column phytools joint state matrix.")
    vals <- as.character(z[, 1L]); names(vals) <- rownames(z)
  } else {
    vals <- as.character(z); names(vals) <- names(z)
  }
  if (is.null(names(vals))) fail("phytools joint output does not identify internal nodes.")
  vals
}

fit_trait <- function(trait) {
  states <- trait_states[[trait]]
  s0 <- states[[1L]]; s1 <- states[[2L]]
  obj <- read_trait(trait, states)
  message("\n=== ", trait, " (", s0, " / ", s1, ") ===")
  fit <- phytools::fitMk(phy, obj$X, model = "ARD", pi = "equal")
  if (length(fit$rates) != 2L || any(!is.finite(fit$rates))) fail(trait, ": invalid fitted transition rates.")
  marginal <- phytools::ancr(fit, type = "marginal")
  joint <- phytools::ancr(fit, type = "joint")
  M <- as.matrix(marginal$ace)
  if (is.null(rownames(M)) || !all(states %in% colnames(M))) fail(trait, ": unexpected marginal ASR output.")
  J <- extract_joint(joint)
  keys <- as.character(lookup$ape_node)
  if (!all(keys %in% rownames(M)) || !all(keys %in% names(J))) fail(trait, ": phytools node IDs do not match the tree.")
  J <- J[keys]
  if (anyNA(J) || any(!J %in% states)) fail(trait, ": unexpected joint state code.")

  out <- lookup[, intersect(c("node_id", "ape_node", "n_descendant_tips", "all_descendant_tips"), names(lookup)), drop = FALSE]
  out$trait <- trait
  out$state0 <- s0
  out$state1 <- s1
  out$joint_state <- unname(J)
  out$marginal_P_state0 <- as.numeric(M[keys, s0])
  out$marginal_P_state1 <- as.numeric(M[keys, s1])
  out$marginal_favored_state <- ifelse(out$marginal_P_state1 > out$marginal_P_state0, s1,
                                ifelse(out$marginal_P_state1 < out$marginal_P_state0, s0, "tie"))
  out$joint_vs_marginal_agree <- ifelse(out$marginal_favored_state == "tie", NA,
                                        out$joint_state == out$marginal_favored_state)
  out <- out[, c("trait", "state0", "state1", setdiff(names(out), c("trait", "state0", "state1"))), drop = FALSE]

  summary <- data.frame(
    trait = trait, state0 = s0, state1 = s1, n_tips = ntip, n_internal = nnode,
    n_tip_state0 = sum(obj$dat$state == s0), n_tip_state1 = sum(obj$dat$state == s1),
    n_tip_unknown = sum(obj$dat$state %in% c("-", "?")),
    n_joint_vs_marginal_agree = sum(out$joint_vs_marginal_agree, na.rm = TRUE),
    n_joint_vs_marginal_disagree = sum(!out$joint_vs_marginal_agree, na.rm = TRUE),
    logLik = as.numeric(stats::logLik(fit)),
    root_prior_state0 = 0.5, root_prior_state1 = 0.5,
    stringsAsFactors = FALSE
  )
  outdir <- file.path(out_root, trait)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(out, file.path(outdir, "ancestral_states_all_nodes.csv"), row.names = FALSE)
  utils::write.csv(summary, file.path(outdir, "summary.csv"), row.names = FALSE)
  saveRDS(list(tree = phy, trait_input = obj$dat, fit = fit, marginal = marginal,
               joint = joint, node_results = out, summary = summary),
          file.path(outdir, "analysis_objects.rds"))
  writeLines(c(
    paste("Trait:", trait), paste("State 0:", s0), paste("State 1:", s1),
    paste("R:", R.version.string), paste("ape:", as.character(utils::packageVersion("ape"))),
    paste("phytools:", as.character(utils::packageVersion("phytools"))),
    "Model: two-state Mk model with independently estimated transition rates (ARD).",
    "Marginal and joint ancestral states estimated using phytools::ancr.",
    "Root prior: equal (0.5, 0.5).",
    "Unknown tip states '-' and '?' were represented by likelihood vector (1, 1).",
    "Internal nodes Nxx were mapped by exact descendant-tip sets.",
    paste("Tree MD5:", unname(tools::md5sum(tree_file))),
    paste("Trait input MD5:", unname(tools::md5sum(obj$path))),
    paste("Node lookup MD5:", unname(tools::md5sum(lookup_file)))
  ), file.path(outdir, "RUN_INFORMATION.txt"))
  message("Completed ", trait, ": ", nrow(out), " internal nodes.")
  list(nodes = out, summary = summary)
}

all_results <- list(); errors <- character()
for (trait in trait_names) {
  result <- tryCatch(fit_trait(trait), error = function(e) {
    msg <- paste0(trait, ": ", conditionMessage(e))
    message("ERROR: ", msg)
    errors <<- c(errors, msg)
    NULL
  })
  if (!is.null(result)) all_results[[trait]] <- result
}
if (length(all_results)) {
  all_nodes <- do.call(rbind, lapply(all_results, `[[`, "nodes"))
  all_summaries <- do.call(rbind, lapply(all_results, `[[`, "summary"))
  utils::write.csv(all_nodes, file.path(out_root, "marginal_joint_ML_all_traits.csv"), row.names = FALSE)
  utils::write.csv(all_summaries, file.path(out_root, "summary_all_traits.csv"), row.names = FALSE)
  state_matrix <- data.frame(node_id = lookup$node_id, stringsAsFactors = FALSE)
  for (trait in names(all_results)) {
    node_dat <- all_results[[trait]]$nodes
    state_matrix[[paste0(trait, "_joint_state")]] <- node_dat$joint_state
    state_matrix[[paste0(trait, "_marginal_P_state1")]] <- node_dat$marginal_P_state1
  }
  utils::write.csv(state_matrix, file.path(out_root, "state_matrix_all_nodes.csv"), row.names = FALSE)
}
status <- c(
  paste("Completed:", paste(names(all_results), collapse = ", ")),
  if (length(errors)) paste("Failed:", paste(errors, collapse = "; ")) else "Failed: none",
  paste("Tips:", ntip), paste("Internal nodes:", nnode),
  paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
)
writeLines(status, file.path(out_root, "RUN_STATUS.txt"))
if (length(errors)) fail("One or more traits failed. See ", file.path(out_root, "RUN_STATUS.txt"))
message("All selected traits completed. Output: ", out_root)
