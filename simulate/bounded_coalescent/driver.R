# All randomness in this process comes from the recorded, derived tree seed.
.libPaths(c(commandArgs(trailingOnly = TRUE)[1], .libPaths()))
request <- jsonlite::fromJSON(file("stdin"), simplifyVector = FALSE)
if (!requireNamespace("BoundedCoalescent", quietly = TRUE)) {
  stop("Install the pinned backend: python simulate/install_bounded_coalescent.py")
}
description <- packageDescription("BoundedCoalescent")
if (!identical(description$PhyfumRevision, request$revision) ||
    !identical(description$PhyfumPatch, request$numerical_patch)) {
  stop("BoundedCoalescent revision/numerical patch mismatch; rerun the installer")
}
suppressPackageStartupMessages(library(BoundedCoalescent))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(request$seed)

metadata <- list(
  backend = "BoundedCoalescent", backend_version = description$Version,
  backend_revision = description$PhyfumRevision, numerical_patch = description$PhyfumPatch,
  r_version = R.version.string, r_seed = request$seed,
  r_dependencies = lapply(c("ape", "Rcpp", "jsonlite"), function(x) as.character(packageVersion(x)))
)
names(metadata$r_dependencies) <- c("ape", "Rcpp", "jsonlite")

if (request$mode == "probabilities") {
  result <- lapply(request$cases, function(case) {
    vapply(seq_len(case$n), function(j) coalescent_probability(case$n, j, case$time, case$scale), 0.0)
  })
  cat(jsonlite::toJSON(list(rows = result, metadata = metadata), digits = 17, auto_unbox = TRUE))
} else if (request$mode == "pilot") {
  results <- lapply(request$cases, function(case) {
    row <- vapply(seq_len(case$n), function(j) coalescent_probability(case$n, j, case$upper, case$scale), 0.0)
    plower <- if (case$lower == 0) 0 else coalescent_probability(case$n, 1L, case$lower, case$scale)
    sampled <- bounded_sample_times(0, case$n, case$scale, -case$upper,
                                   nsam = request$count, method = "direct")
    list(row = row, lower_probability = plower,
         accepted = sum(-sampled$times[, 1] >= case$lower),
         min_time = min(-sampled$times), max_crown = max(-sampled$times[, 1]),
         invalid = sum(!is.finite(sampled$times)) + sum(!is.finite(sampled$likelihood)) + sum(sampled$likelihood <= 0))
  })
  cat(jsonlite::toJSON(list(cases = results, metadata = metadata), digits = 17, auto_unbox = TRUE))
} else {
  n <- request$samples
  scale <- request$pairwise_time_scale_years
  lower <- request$crown_bounds_years[[1]]
  upper <- request$crown_bounds_years[[2]]
  probability_upper <- coalescent_probability(n, 1L, upper, scale)
  probability_lower <- if (lower == 0) 0 else coalescent_probability(n, 1L, lower, scale)
  interval_probability <- probability_upper - probability_lower
  if (!is.finite(interval_probability) || interval_probability <= 0 || probability_upper <= 0) {
    stop("Crown interval probability could not be resolved numerically; the event must not be treated as impossible")
  }
  metadata$upper_bound_probability <- probability_upper
  metadata$interval_probability <- interval_probability
  metadata$bounded_draw_acceptance_probability <- interval_probability / probability_upper
  proposals <- 0L
  draws <- list()
  while (length(draws) < request$count && proposals < request$max_attempts) {
    proposals <- proposals + 1L
    # Sampling date zero and bound -upper follow the package's calendar convention.
    sampled <- bounded_sample_phylo(0, n, scale, -upper, nsam = 1, method = "direct")
    if (any(!is.finite(sampled$coalescence_times)) ||
        any(!is.finite(sampled$likelihood)) || any(sampled$likelihood <= 0)) {
      stop("Direct bounded sampler returned nonfinite times or invalid likelihood diagnostics")
    }
    phy <- sampled$phylo
    crown <- -phy$root.time
    if (!is.finite(crown) || crown <= 0 || crown > upper || any(!is.finite(phy$edge.length)) || any(phy$edge.length < 0)) {
      stop("Direct bounded sampler returned an invalid crown; branches were not altered")
    }
    if (crown < lower) next
    # The package's initial root.edge reaches the sampling bound, not the origin.
    # Replace only this stem. Every sampled crown edge is preserved numerically.
    stem <- request$requested_total_age_years - crown
    phy$root.edge <- stem
    draws[[length(draws) + 1L]] <- list(
      newick = ape::write.tree(phy, digits = 17), crown_height_years = crown,
      stem_duration_years = stem, total_age_years = crown + stem,
      crown_branch_length_years = sum(phy$edge.length),
      coalescence_times_years = -as.numeric(sampled$coalescence_times),
      sampler_likelihood = sampled$likelihood
    )
  }
  if (length(draws) != request$count) {
    stop(sprintf("Bounded-draw attempt budget exhausted after %d proposals (%d accepted); predicted acceptance %.8g",
                 proposals, length(draws), metadata$bounded_draw_acceptance_probability))
  }
  metadata$bounded_draw_proposals <- proposals
  metadata$draws <- draws
  cat(jsonlite::toJSON(metadata, digits = 17, auto_unbox = TRUE))
}
