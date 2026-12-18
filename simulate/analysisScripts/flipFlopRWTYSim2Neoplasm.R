#!/usr/bin/env Rscript

# Analyze one simulated condition from one or more PHYFUM MCMC chains.
usage <- function() {
  cat(paste0(
    "Usage: Rscript flipFlopRWTYSim2Neoplasm.R [--include-pop-size]\n",
    "       [--simulation-dir DIR | --parameters FILE]\n",
    "       burnin_proportion n_cores base_output_dir chain1.trees [chain2.trees ...]\n"
  ))
}

parseArguments <- function(args) {
  config <- list(includePopSize = FALSE, simulationDir = NULL, parameters = NULL)
  positional <- character()
  while (length(args)) {
    option <- args[1]
    args <- args[-1]
    if (option == "--include-pop-size") {
      config$includePopSize <- TRUE
    } else if (option %in% c("--simulation-dir", "--parameters")) {
      if (!length(args) || startsWith(args[1], "--")) stop("Missing path for ", option)
      key <- if (option == "--simulation-dir") "simulationDir" else "parameters"
      config[[key]] <- args[1]
      args <- args[-1]
    } else if (startsWith(option, "--")) {
      stop("Unknown option: ", option)
    } else {
      positional <- c(positional, option)
    }
  }
  if (length(positional) < 4L) {
    usage()
    stop("Expected a burn-in proportion, processor count, output directory, and tree traces.")
  }
  if (!is.null(config$parameters) && !is.null(config$simulationDir)) {
    stop("Use either --parameters or --simulation-dir.")
  }
  config$burnin <- suppressWarnings(as.numeric(positional[1]))
  config$cores <- suppressWarnings(as.numeric(positional[2]))
  if (!is.finite(config$burnin) || config$burnin < 0 || config$burnin >= 1) {
    stop("Burn-in must be a proportion in [0, 1).")
  }
  if (!is.finite(config$cores) || config$cores < 1 || config$cores != floor(config$cores)) {
    stop("Processor count must be a positive integer.")
  }
  config$output <- positional[3]
  config$trees <- positional[-(1:3)]
  if (any(!endsWith(config$trees, ".trees"))) stop("Expected .trees input files.")
  config$trees <- normalizePath(config$trees, mustWork = TRUE)
  if (anyDuplicated(config$trees)) stop("Each chain must have a distinct tree trace.")
  config$logs <- sub("\\.trees$", ".log", config$trees)
  if (!all(file.exists(config$logs))) {
    stop("Missing matching log files: ", paste(config$logs[!file.exists(config$logs)], collapse = ", "))
  }
  config
}

findParameters <- function(config) {
  if (!is.null(config$parameters)) return(normalizePath(config$parameters, mustWork = TRUE))
  directories <- if (is.null(config$simulationDir)) {
    dirname(config$trees)
  } else {
    c(config$simulationDir, list.dirs(config$simulationDir, recursive = FALSE))
  }
  candidates <- list.files(unique(directories), pattern = "Parameters\\.json$", full.names = TRUE)
  if (!length(candidates)) {
    stop("No simulation JSON files found. Use --simulation-dir or --parameters.")
  }
  prefixes <- sub("Parameters\\.json$", "", basename(candidates))
  traceNames <- sub("\\.trees$", "", basename(config$trees))
  matches <- lapply(traceNames, function(traceName) {
    # Match complete simulation prefixes so a longer trace stem can carry a suffix.
    boundary <- nchar(prefixes) + 1L
    matching <- which(traceName == prefixes |
                        (startsWith(traceName, prefixes) &
                         substring(traceName, boundary, boundary) %in% c("_", "-", ".")))
    if (!length(matching)) {
      stop("No simulation JSON matched ", traceName, ". Use --simulation-dir or --parameters.")
    }
    candidates[matching[nchar(prefixes[matching]) == max(nchar(prefixes[matching]))]]
  })
  matches <- unique(normalizePath(unlist(matches), mustWork = TRUE))
  if (length(matches) != 1L) {
    stop("Tree traces matched multiple simulation JSON files. Use --parameters to identify one simulation.")
  }
  matches
}

readSimulation <- function(path) {
  metadata <- jsonlite::fromJSON(path)
  value <- function(key) {
    x <- metadata[[key]]
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
      stop("Expected a finite numeric '", key, "' in ", path)
    }
    x
  }
  name <- sub("Parameters\\.json$", "", basename(path))
  if (!is.null(metadata$output)) name <- metadata$output
  treeFile <- file.path(dirname(path), paste0(name, ".tree"))
  if (!file.exists(treeFile)) stop("Missing simulated tree: ", treeFile)
  tree <- ape::read.tree(treeFile)
  if (!inherits(tree, "phylo") || is.null(tree$root.edge) || is.null(tree$edge.length)) {
    stop("Expected one simulated Newick tree with an explicit stem and edge lengths: ", treeFile)
  }

  # The Newick root edge spans both phases before the sampled crypts' MRCA.
  H <- value("time")
  A <- value("origin_to_lca")
  stem <- value("root_height")
  B <- value("lca_to_mrca_years")
  crown <- value("tree_time")
  tips <- ape::node.depth.edgelength(tree)[seq_len(ape::Ntip(tree))]
  sameTime <- function(x, y) all(abs(x - y) <= 1e-8 * max(1, H))
  if (H <= 0 || crown <= 0 || A < 0 || B < 0 || !sameTime(stem, tree$root.edge) ||
      !sameTime(A + B, stem) || !sameTime(crown + stem, H) || !sameTime(tips, crown)) {
    stop("Inconsistent founder, stem, or crown timing in ", path, " and ", treeFile)
  }
  Ne <- value("eff_pop_size")
  generation <- value("generation_time")
  if (Ne <= 0 || generation <= 0) stop("Population size and generation time must be positive.")
  if (value("samples") != ape::Ntip(tree)) stop("Simulated tip count differs from the JSON.")
  truth <- c(
    flipflop.lambda = value("lam"), flipflop.mu = value("mu"), flipflop.gamma = value("gamma"),
    flipflop.nu = value("nu"), flipflop.zeta = value("zeta"),
    errorModel.deltaOffset = value("delta"), errorModel.etaOffset = value("eta"),
    errorModel.kappaScale = value("kappa"), lca.height = H - A,
    lca.branch = B, founder.duration = A, constant.popSize = Ne * generation
  )
  # Keep simulation settings in each CSV to support combining conditions.
  settings <- as.list(c(truth, alignment.stemCells = value("S"), nleaves = value("samples"),
                        nsites = value("N"), seed = value("seed"), origin.height = H,
                        origin.to.mrca = stem, true.root.height = crown,
                        effective.population.size = Ne, generation.time = generation))
  list(name = name, settings = c(list(simulation = name), settings), truth = truth, tree = tree)
}

readChain <- function(treeFile, logFile, trueTree) {
  trees <- ape::read.nexus(treeFile, force.multi = TRUE)
  # BEAST writes comment lines before the header, with a variable line count.
  trace <- read.delim(logFile, comment.char = "#", check.names = FALSE)
  # Also accept logs from the neoplasm example before the LCA IDs were standardized.
  aliases <- c(luca_height = "lca.height", luca_branch = "lca.branch", lca_fraction = "lca.fraction")
  for (old in intersect(names(aliases), names(trace))) {
    names(trace)[names(trace) == old] <- aliases[[old]]
  }
  if (anyDuplicated(names(trace))) stop("Duplicate parameter columns in ", logFile)
  # Supply the fixed founder timing for trace columns that were omitted.
  if (!"lca.fraction" %in% names(trace)) trace$lca.fraction <- rep(1, nrow(trace))
  if (!"founder.duration" %in% names(trace)) trace$founder.duration <- rep(0, nrow(trace))
  if (!length(trees) || is.null(names(trees)) || any(!grepl("^STATE_[0-9]+$", names(trees)))) {
    stop("Expected a BEAST tree trace with STATE_ labels in ", treeFile)
  }
  states <- as.numeric(sub("^STATE_", "", names(trees)))
  if (!is.numeric(trace$state) || !identical(as.numeric(trace$state), states) ||
      length(states) < 2L || states[1] < 0 || any(diff(states) <= 0) ||
      length(unique(diff(states))) != 1L) {
    stop("Tree and parameter states must match and use a regular sampling interval: ", treeFile)
  }
  if (!all(vapply(trees, function(tree) setequal(tree$tip.label, trueTree$tip.label), logical(1)))) {
    stop("Tree trace tip labels differ from the simulated tree: ", treeFile)
  }
  # RWTY calculates topology diagnostics on unrooted trees, as in the old analysis.
  trees <- structure(lapply(trees, ape::unroot), class = "multiPhylo")
  structure(list(trees = trees, ptable = trace, gens.per.tree = diff(states)[1]),
            class = "rwty.chain")
}

parameterResults <- function(tables, parameters, truth) {
  rows <- lapply(parameters, function(param) {
    draws <- do.call(cbind, lapply(tables, function(table) table[[param]]))
    values <- as.vector(draws)
    estimate <- mean(values)
    interval <- HDInterval::hdi(values, credMass = 0.95)
    trueValue <- if (param %in% names(truth)) truth[[param]] else NA_real_
    # Constant traces have no estimable mixing statistic. R-hat needs multiple chains.
    canEstimateESS <- nrow(draws) >= 4L && length(unique(values)) > 1L
    data.frame(
      param = param, trueValue = trueValue,
      withinHDI = trueValue >= interval[1] && trueValue <= interval[2],
      rr = if (is.na(trueValue) || trueValue == 0) NA_real_ else (estimate - trueValue) / trueValue,
      Rhat = if (canEstimateESS && ncol(draws) > 1L) rstan::Rhat(draws) else NA_real_,
      essB = if (canEstimateESS) rstan::ess_bulk(draws) else NA_real_,
      essT = if (canEstimateESS) rstan::ess_tail(draws) else NA_real_,
      mean = estimate, median = median(values), HDILower = interval[1], HDIUpper = interval[2]
    )
  })
  do.call(rbind, rows)
}

runTool <- function(command, arguments) {
  executable <- Sys.which(command)
  if (!nzchar(executable)) stop("Required BEAST tool is missing from PATH: ", command)
  output <- system2(executable, shQuote(arguments), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(output, "status"))) {
    stop(command, " failed:\n", paste(output, collapse = "\n"))
  }
}

estimateMCC <- function(files, burninState, path) {
  combined <- tempfile("combined-", fileext = ".trees", tmpdir = dirname(path))
  annotated <- tempfile("mcc-", fileext = ".tree", tmpdir = dirname(path))
  on.exit(unlink(c(combined, annotated)))
  runTool("logcombiner", c("-trees", "-burnin", format(burninState, scientific = FALSE), files, combined))
  runTool("treeannotator", c("-heights", "mean", combined, annotated))
  tree <- ape::read.nexus(annotated)
  if (!file.rename(annotated, path)) stop("Could not save MCC tree to ", path)
  tree
}

defaultPrior <- function(param) {
  # These marginal priors are shared by both generator modes. Timing depends
  # on the prior coordinate and tree, and the usual population prior is improper.
  halfNormal <- function(sd) {
    list(x = qnorm(c(0.5025, 0.9975), sd = sd), density = function(x) 2 * dnorm(x, sd = sd))
  }
  beta <- function(a, b) {
    list(x = qbeta(c(0.005, 0.995), a, b), density = function(x) dbeta(x, a, b))
  }
  switch(param,
    flipflop.lambda = halfNormal(1), flipflop.mu = halfNormal(0.05),
    flipflop.gamma = halfNormal(0.05), flipflop.nu = halfNormal(0.05),
    flipflop.zeta = halfNormal(0.05),
    errorModel.deltaOffset = beta(5, 95), errorModel.etaOffset = beta(95, 5),
    errorModel.kappaScale = list(x = qlnorm(c(0.005, 0.995), 4.56, 0.3),
                                 density = function(x) dlnorm(x, 4.56, 0.3))
  )
}

writeDensities <- function(tables, results, path) {
  if (!nrow(results)) return(invisible(NULL))
  data <- data.table::rbindlist(tables, idcol = "chain")
  data[, chain := factor(chain)]
  grDevices::pdf(path, width = 7, height = 7)
  on.exit(grDevices::dev.off())
  for (i in seq_len(nrow(results))) {
    row <- results[i, ]
    param <- row$param
    plot <- ggplot(data, aes(x = .data[[param]], color = chain, fill = chain)) +
      geom_vline(xintercept = row$mean, linetype = "dashed") +
      labs(title = param, x = "Parameter value", y = "Density",
           subtitle = sprintf("Posterior mean %.4g", row$mean)) +
      cowplot::theme_cowplot()
    varying <- vapply(tables, function(table) length(unique(table[[param]])) > 1L, logical(1))
    if (any(varying)) {
      plot <- plot + geom_density(data = data[chain %in% names(tables)[varying]], alpha = 0.3)
    }
    if (!all(varying)) {
      fixed <- unique(data[chain %in% names(tables)[!varying], c("chain", param), with = FALSE])
      plot <- plot + geom_vline(data = fixed, aes(xintercept = .data[[param]], color = chain))
    }
    if (!is.na(row$trueValue)) {
      plot <- plot + geom_vline(xintercept = row$trueValue, color = "red")
    }
    prior <- defaultPrior(param)
    if (!is.null(prior)) {
      x <- seq(prior$x[1], prior$x[2], length.out = 500L)
      plot <- plot + geom_line(data = data.frame(x = x, density = prior$density(x)),
                               aes(x, density), inherit.aes = FALSE, color = "grey45")
    }
    print(plot)
  }
}

writeMixingPlots <- function(chains, parameters, treeParams, topologyVaries, outDir) {
  # Plot construction can open a graphics device before the named files are written.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  n <- length(chains[[1]]$trees)
  if (topologyVaries) {
    window <- min(20L, floor(n / 2))
    plots <- c(
      if (n >= 200L) rwty::makeplot.autocorr(chains),
      rwty::makeplot.splitfreqs.sliding(chains, window.size = window),
      rwty::makeplot.acsf.sliding(chains, window.size = window),
      rwty::makeplot.splitfreqs.cumulative(chains, window.size = window),
      rwty::makeplot.acsf.cumulative(chains, window.size = window),
      rwty::makeplot.treespace(chains, n.points = min(100L, n), fill.color = "posterior"),
      if (length(chains) > 1L) {
        c(rwty::makeplot.asdsf(chains, window.size = window), rwty::makeplot.splitfreq.matrix(chains))
      }
    )
    grDevices::pdf(file.path(outDir, "plotsRWTY.pdf"), width = 10, height = 7)
    tryCatch({
      for (plot in plots) if (inherits(plot, "ggplot")) print(plot)
    }, finally = grDevices::dev.off())
  }

  # RWTY's pair density requires a variable trace in both dimensions.
  candidates <- c(setdiff(parameters, "coalescent"), treeParams)
  for (name in names(chains)) {
    chain <- chains[[name]]
    varying <- candidates[vapply(chain$ptable[candidates], function(x) var(x) > 0, logical(1))]
    if (length(varying) < 2L) next
    plot <- rwty::makeplot.pairs(chains[name], params = varying, includeTopology = FALSE)[[1]]
    suppressMessages(ggplot2::ggsave(
      file.path(outDir, paste0("plotCorrelations.", name, ".jpeg")),
      plot, width = 12, height = 12, dpi = 100
    ))
  }
}

main <- function(args) {
  if (!length(args) || any(args %in% c("-h", "--help"))) {
    usage()
    return(invisible(NULL))
  }
  config <- parseArguments(args)
  suppressPackageStartupMessages(library(ggplot2))
  data.table::setDTthreads(config$cores)
  # RWTY reads the number of processors from this global variable.
  assign("rwty.processors", config$cores, envir = .GlobalEnv)
  simulation <- readSimulation(findParameters(config))
  run <- simulation$name
  outDir <- file.path(config$output, run)
  dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(outDir)) stop("Could not create output directory: ", outDir)

  chains <- Map(readChain, config$trees, config$logs, MoreArgs = list(trueTree = simulation$tree))
  names(chains) <- paste0("Chain.", seq_along(chains))
  first <- chains[[1]]$ptable
  for (chain in chains) {
    if (!identical(chain$ptable$state, first$state) || !setequal(names(chain$ptable), names(first))) {
      stop("All chains must share the same logged states and parameter columns.")
    }
  }
  required <- c("likelihood", setdiff(names(simulation$truth),
                                     c("flipflop.nu", "flipflop.zeta", "constant.popSize")))
  if (config$includePopSize) required <- c(required, "constant.popSize")
  if (!all(required %in% names(first))) {
    stop("Missing trace columns: ", paste(setdiff(required, names(first)), collapse = ", "))
  }
  retained <- which(first$state >= max(first$state) * config$burnin)
  if (length(retained) < 4L) stop("At least four samples per chain must remain after burn-in.")
  parameters <- setdiff(names(first), c("state", "alignment.stemCells", "clock.rate"))
  chains <- lapply(chains, function(chain) {
    chain$trees <- chain$trees[retained]
    chain$ptable <- chain$ptable[retained, c("state", parameters), drop = FALSE]
    if (!all(vapply(chain$ptable, function(x) is.numeric(x) && all(is.finite(x)), logical(1)))) {
      stop("Post-burn-in trace parameters must be finite and numeric.")
    }
    chain
  })

  truth <- simulation$truth
  if (!config$includePopSize) truth <- truth[names(truth) != "constant.popSize"]
  trueTree <- ape::unroot(simulation$tree)
  trueTree$root.edge <- NULL
  treeParams <- c("normalized.RF", "normalized.wRF")
  chains <- lapply(chains, function(chain) {
    chain$ptable$normalized.RF <- vapply(chain$trees, function(tree) {
      phangorn::RF.dist(trueTree, tree, normalize = TRUE, rooted = FALSE)
    }, numeric(1))
    chain$ptable$normalized.wRF <- vapply(chain$trees, function(tree) {
      phangorn::wRF.dist(trueTree, tree, normalize = TRUE, rooted = FALSE)
    }, numeric(1))
    chain
  })
  tables <- lapply(chains, function(chain) chain$ptable)
  continuous <- parameterResults(tables, parameters, truth)
  treeResults <- parameterResults(tables, treeParams, setNames(c(0, 0), treeParams))
  results <- rbind(continuous, treeResults)
  mcc <- estimateMCC(config$trees, first$state[retained[1]], file.path(outDir, paste0(run, "_MCC.tree")))
  crown <- simulation$tree
  crown$root.edge <- NULL

  topologyESS <- list(approx = NA_character_, pseudo = NA_real_)
  merged <- chains[[1]]
  merged$trees <- structure(unlist(lapply(chains, function(chain) chain$trees), recursive = FALSE),
                            class = "multiPhylo")
  merged$ptable <- NULL
  topologyVaries <- any(vapply(merged$trees, function(tree) {
    phangorn::RF.dist(merged$trees[[1]], tree, rooted = FALSE) > 0
  }, logical(1)))
  if (topologyVaries) {
    # RWTY reserves 100 trees for its autocorrelation estimate and needs at
    # least another 20 for the sampling intervals used by approximate ESS.
    interval <- min(100L, length(merged$trees) - 100L)
    if (interval >= 20L) {
      approx <- rwty::topological.approx.ess(merged, treedist = "RF", max.sampling.interval = interval)
      topologyESS$approx <- if (approx$operator[1] == "=") approx$approx.ess[1]
                            else paste0(approx$operator[1], approx$approx.ess[1])
    }
    pseudo <- rwty::topological.pseudo.ess(merged, treedist = "RF")
    topologyESS$pseudo <- mean(pseudo[[1]])
  }

  withTruth <- continuous$param %in% names(truth)
  writeDensities(tables, continuous[withTruth, ], file.path(outDir, "plotsEstimatedContinuousParameters.pdf"))
  writeDensities(tables, continuous[!withTruth, ], file.path(outDir, "plotsOtherContinuousParameters.pdf"))
  writeDensities(tables, treeResults, file.path(outDir, "plotsTreeAccuracyParameters.pdf"))
  writeMixingPlots(chains, parameters, treeParams, topologyVaries, outDir)

  likelihood <- unlist(lapply(tables, function(table) table$likelihood), use.names = FALSE)
  definedRR <- results$rr[!is.na(results$rr)]
  coverage <- results$withinHDI[!is.na(results$withinHDI)]
  summary <- c(simulation$settings, list(
    RFdist = phangorn::RF.dist(crown, mcc, normalize = TRUE, rooted = TRUE),
    wRFdist = phangorn::wRF.dist(crown, mcc, normalize = TRUE, rooted = TRUE),
    approxTopologyESS = topologyESS[["approx"]], pseudoTopologyESS = topologyESS[["pseudo"]],
    lML = LaplacesDemon::LML(LL = likelihood, method = "HME")$LML,
    AICm = 2 * var(likelihood) - 2 * mean(likelihood),
    maxRR = if (length(definedRR)) definedRR[which.max(abs(definedRR))] else NA_real_,
    allWithinHDI = if (length(coverage)) all(coverage) else NA,
    maxRhat = if (any(is.finite(results$Rhat))) max(results$Rhat[is.finite(results$Rhat)]) else NA_real_,
    minESSb = if (any(is.finite(results$essB))) min(results$essB[is.finite(results$essB)]) else NA_real_
  ))
  write.csv(cbind(as.data.frame(simulation$settings), results),
            file.path(outDir, paste0(run, "_detailed.csv")), row.names = FALSE)
  write.csv(as.data.frame(summary), file.path(outDir, paste0(run, "_summary.csv")), row.names = FALSE)
  message("Saved analysis in ", outDir)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
