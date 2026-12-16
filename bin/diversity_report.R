#!/usr/bin/env Rscript
## diversity_report.R -- combine the plan and its shards into the analysis results:
## closest-pipeline rankings, null pair contrasts, variance decomposition, CSVs and the
## .rds that holds the same objects.
##
## Ported from compareDiversity R/steps.R::{assemble_null, write_report},
## R/plotting.R::{stat_and_null, tail_pvalue, minp_adjust, compare_pairwise_to_null,
## rank_closest_pipelines} and R/variance_analysis.R. Same values as the analysis' own
## report step.
##
## --plots (the default) also draws the curated figures into plots/ and writes one MultiQC
## custom-content file <base>_diversity_mqc.html holding the alignment tables, the figures
## and a methods blurb; --no-plots leaves both out. Base R graphics only, so the pinned
## r-base + data.table + optparse image needs no extra packages.
##
## Usage:
##   diversity_report.R --plan set1.plan.rds --out set1.rds set1.shard_1.rds set1.shard_2.rds
##
## --plan, --out and at least one shard are required. --focal-pipeline ranks the other
## pipelines against that one and restricts the tests to pairs involving it;
## --correction is minP (Westfall-Young, default) or bonferroni.
##
## Outputs, named after --out:
##   <base>_closest_pipelines_<level>.csv   per group: rank the neighbours of a pipeline
##   <base>_pair_contrasts_<level>.csv      paired null contrasts beta(AB) - beta(BC)
##   <base>_summary.csv                     filtered means, variance decomposition
##   <base>.rds                             the same objects as one named list, for further
##                                          analysis in R: readRDS() rather than load(), so
##                                          nothing lands in the global environment unasked
##   plots/<base>_*.png                     curated figures (--plots)
##   <base>_diversity_mqc.html              MultiQC custom content: tables, figures, methods
## <level> is total, by_population, by_superpopulation and the _byvariant variants.
##
## The summary CSV leaves out the run timestamp compareDiversity writes, so a rerun with
## the same inputs gives the same file.

suppressPackageStartupMessages(library(data.table))

HILL_COLS <- c("TD_gamma", "TD_alpha", "TD_beta", "local_similarity", "region_similarity")

## The shards are already normalised by diversity_shard.R, so this only guards the values the
## report computes itself (means, differences, contrasts). Same rule, same precision: see the
## measurement in diversity_shard.R for why 10 and not 14.
## Keep in sync with round_doubles() and DIGITS in diversity_plan.R and diversity_shard.R.
DIGITS <- 10L

round_doubles <- function(x) {
  if (is.data.frame(x)) {          # before is.list(): a data.frame is a list too
    for (j in which(vapply(x, is.double, logical(1)))) x[[j]] <- signif(x[[j]], DIGITS)
    return(x)
  }
  if (is.double(x)) return(signif(x, DIGITS))
  if (is.list(x)) return(lapply(x, round_doubles))
  x
}

## ===========================================================================
## P-values -- R/plotting.R
## ===========================================================================

## Statistic and null, matched by sample set: the statistic is the mean over sample sets of
## the filtered value minus that set's null mean, so a sample set's own level drops out.
stat_and_null <- function(f, n, f_set = rep(1L, length(f)), n_set = rep(1L, length(n)), n_v = NULL) {
  if (is.null(n_v)) n_v <- ave(seq_along(n), n_set, FUN = seq_along)
  okn <- !is.na(n); n <- n[okn]; n_set <- as.character(n_set[okn]); n_v <- n_v[okn]
  okf <- !is.na(f); f <- f[okf]; f_set <- as.character(f_set[okf])
  mu <- tapply(n, n_set, mean)
  keep <- f_set %in% names(mu)
  if (!any(keep)) return(NULL)
  sets <- unique(f_set[keep])
  dev <- matrix(NA_real_, max(n_v), length(sets))
  for (j in seq_along(sets)) { i <- n_set == sets[j]; dev[n_v[i], j] <- n[i] - mu[sets[j]] }
  list(stat = mean(f[keep] - mu[f_set[keep]]), null = rowMeans(dev),
       filtered_mean = mean(f[keep]), null_mean = mean(mu[f_set[keep]]))
}

## Empirical p-value of a statistic against its null draws, (b + 1) / (B + 1):
##   greater: filtered MORE diverse/divergent than the null, b = #(draws >= T)
##   less:    filtered LESS diverse than the null,           b = #(draws <= T)
##   two.sided (default): equal-tailed, min(1, 2 * min(greater, less)); valid for a skewed
##            null, but the smallest P is 2 / (B + 1)
tail_pvalue <- function(stat, null, alternative = getOption("compareDiversity.alternative", "two.sided")) {
  null <- null[!is.na(null)]; B <- length(null)
  if (B == 0 || is.na(stat)) return(NA_real_)
  upper <- (sum(null >= stat) + 1) / (B + 1)
  lower <- (sum(null <= stat) + 1) / (B + 1)
  switch(alternative, greater = upper, less = lower, two.sided = min(1, 2 * min(upper, lower)),
         stop("alternative must be greater, less or two.sided"))
}

#' Westfall-Young single-step minP adjustment from the joint null
#'
#' Every null draw (variant set) gives a value for every test in the family, from the
#' same sampled variants, so the draws carry the dependence between tests (pairs sharing a
#' pipeline, nested groups). Each draw's value and each observed statistic are scored the
#' same way, as tail proportions within {observed, null draws} of their test (q; for the
#' observed statistic this is its unadjusted P); minP_v is the smallest q
#' of draw v over the tests. The adjusted p-value of test t is
#' (#(v: minP_v <= q_t) + 1) / (B + 1), and never less than its unadjusted P. Controls the
#' family-wise error rate, and is much less conservative than Bonferroni when the tests are
#' correlated; with independent tests it behaves like Bonferroni/Sidak.
#' Westfall & Young (1993), Resampling-Based Multiple Testing, Wiley; Dudoit, Shaffer &
#' Boldrick (2003), Statistical Science 18:71-103.
minp_adjust <- function(stats, nulls, alternative = getOption("compareDiversity.alternative", "two.sided")) {
  nulls <- matrix(nulls, ncol = length(stats))
  tails <- function(up, lo) switch(alternative, greater = up, less = lo, two.sided = pmin(1, 2 * pmin(up, lo)),
                                   stop("alternative must be greater, less or two.sided"))
  q_obs <- numeric(length(stats))
  pstar <- matrix(NA_real_, nrow(nulls), ncol(nulls))
  for (t in seq_along(stats)) {
    x <- nulls[, t]; ok <- !is.na(x); B <- sum(ok); xs <- sort(x[ok]); o <- stats[t]
    if (is.na(o) || B == 0) { q_obs[t] <- NA_real_; next }
    ## every value is scored within the pool {observed, draws} of this test, so that under the
    ## null the observed statistic is exchangeable with the draws: q = #(pool >= value) / (B + 1)
    ge <- function(v) (B - findInterval(v, xs, left.open = TRUE) + (o >= v)) / (B + 1)
    le <- function(v) (findInterval(v, xs) + (o <= v)) / (B + 1)
    q_obs[t] <- tails(ge(o), le(o))
    pstar[ok, t] <- tails(ge(x[ok]), le(x[ok]))
  }
  minp <- suppressWarnings(apply(pstar, 1, min, na.rm = TRUE))
  minp <- minp[is.finite(minp)]
  adj <- vapply(q_obs, function(q) if (is.na(q)) NA_real_ else (sum(minp <= q) + 1) / (length(minp) + 1), numeric(1))
  raw <- vapply(seq_along(stats), function(t) tail_pvalue(stats[t], nulls[, t], alternative), numeric(1))
  pmax(adj, raw)
}

sample_set_of <- function(d) if ("sample_set_id" %in% names(d)) d$sample_set_id else rep(1L, nrow(d))

## ===========================================================================
## Pairs vs the null -- R/plotting.R
## ===========================================================================

#' Compare every pipeline pair's filtered beta to its null distribution
#'
#' @param filtered_pw,null_pw Named lists of group -> data.frame (site1, site2, TD_beta);
#'   null frames also carry sample_set_id and variant_set_id
#' @param focal Optional pipeline name; if given, only pairs involving it are kept (and
#'   only those are in the multiple-testing family)
#' @param correction "minP" (Westfall-Young, from the joint null; default) or "bonferroni"
#' @return Data frame with one row per group and ordered pipeline pair (both orientations):
#'   Group, Group1, Group2, Filtered, Null (mean), Difference, P (empirical, see
#'   tail_pvalue), P_adj (over all pairs and groups of the level). NULL if nothing to compare.
compare_pairwise_to_null <- function(filtered_pw, null_pw, focal = NULL,
                                     correction = getOption("compareDiversity.correction", "minP")) {
  pair_key <- function(d) paste(pmin(d$site1, d$site2), pmax(d$site1, d$site2), sep = "|")

  common <- intersect(names(filtered_pw), names(null_pw))
  if (length(common) == 0 && length(filtered_pw) > 0 && length(null_pw) > 0) {
    warning("No group names in common between filtered and null: ", paste(head(names(filtered_pw), 3), collapse = ", "),
            " vs ", paste(head(names(null_pw), 3), collapse = ", "))
  }
  rows <- list(); nulls <- list()
  for (g in common) {
    f <- filtered_pw[[g]]; n <- null_pw[[g]]
    if (!is.data.frame(f) || !is.data.frame(n)) next
    f <- f[f$site1 != f$site2, ]; n <- n[n$site1 != n$site2, ]
    if (!is.null(focal)) {
      f <- f[f$site1 == focal | f$site2 == focal, ]; n <- n[n$site1 == focal | n$site2 == focal, ]
    }
    fk <- pair_key(f); nk <- pair_key(n)
    pairs <- intersect(unique(fk), unique(nk))
    if (length(pairs) < length(unique(fk))) {
      warning(g, ": pairs missing from the null (check pipeline names): ", paste(setdiff(unique(fk), nk), collapse = ", "))
    }
    fs <- sample_set_of(f); ns <- sample_set_of(n)
    nv <- if ("variant_set_id" %in% names(n)) n$variant_set_id else NULL
    for (k in pairs) {
      sn <- stat_and_null(f$TD_beta[fk == k], n$TD_beta[nk == k], fs[fk == k], ns[nk == k],
                          if (is.null(nv)) NULL else nv[nk == k])
      if (is.null(sn)) next
      rows[[length(rows) + 1]] <- data.frame(Group = g, pair = k,
        Filtered = sn$filtered_mean, Null = sn$null_mean,
        Stat = sn$stat, P = tail_pvalue(sn$stat, sn$null), stringsAsFactors = FALSE)
      nulls[[length(nulls) + 1]] <- sn$null
    }
  }
  if (length(rows) == 0) return(NULL)
  d <- do.call(rbind, rows)
  rownames(d) <- NULL
  d$Difference <- d$Filtered - d$Null
  d$P_adj <- if (correction == "bonferroni") pmin(d$P * nrow(d), 1) else {
    V <- max(lengths(nulls))
    minp_adjust(d$Stat, sapply(nulls, function(x) c(x, rep(NA_real_, V - length(x)))))
  }
  d$Stat <- NULL
  parts <- strsplit(d$pair, "|", fixed = TRUE)
  d$Group1 <- vapply(parts, `[`, "", 1)
  d$Group2 <- vapply(parts, `[`, "", 2)
  d$pair <- NULL
  rbind(d, transform(d, Group1 = Group2, Group2 = Group1))
}

#' Rank, for each pipeline, the other pipelines by filtered pairwise beta
#'
#' Lower beta = more similar (rank 1 = closest). Also reports whether each pair is
#' closer or farther than the null expects.
rank_closest_pipelines <- function(long, focal = NULL) {
  if (!is.null(focal)) long <- long[long$Group1 == focal, ]
  out <- data.frame(Group = long$Group, Pipeline = long$Group1, Neighbour = long$Group2,
                    Filtered_Beta = long$Filtered, Null_Mean_Beta = long$Null,
                    Difference = long$Difference, P = long$P, P_adj = long$P_adj,
                    stringsAsFactors = FALSE)
  out$Rank <- ave(out$Filtered_Beta, out$Group, out$Pipeline,
                  FUN = function(x) rank(x, ties.method = "min"))
  sig <- out$P_adj < 0.05
  out$Versus_Null <- switch(getOption("compareDiversity.alternative", "two.sided"),
    greater = ifelse(sig, "farther than null", "not farther than null"),
    less = ifelse(sig, "closer than null", "not closer than null"),
    two.sided = ifelse(!sig, "as expected", ifelse(out$Difference < 0, "closer than null", "farther than null")))
  out <- out[order(out$Group, out$Pipeline, out$Rank), ]
  rownames(out) <- NULL
  out[, c("Group", "Pipeline", "Rank", "Neighbour", "Filtered_Beta", "Null_Mean_Beta",
          "Difference", "P", "P_adj", "Versus_Null")]
}

## ===========================================================================
## Variance decomposition -- R/variance_analysis.R
## ===========================================================================

#' Decompose null variance into between- and within-sample-set components
#'
#' @param df Null data frame with the metric column and `sample_set_id`
#' @return List with variance components and proportions (one-way ANOVA sums of squares)
decompose_variance <- function(df, metric_column = "TD_beta") {
  if (!is.data.frame(df) || !all(c(metric_column, "sample_set_id") %in% names(df))) return(NULL)
  ok <- !is.na(df[[metric_column]])
  v <- df[[metric_column]][ok]; g <- df$sample_set_id[ok]
  if (length(v) < 2) return(NULL)
  total_SS <- sum((v - mean(v))^2)
  within_SS <- sum((v - ave(v, g))^2)
  between_SS <- total_SS - within_SS
  list(
    total_variance = total_SS / (length(v) - 1),
    between_sample_variance = between_SS / (length(v) - 1),
    within_sample_variance = within_SS / (length(v) - 1),
    prop_sample = between_SS / total_SS,
    prop_variant = within_SS / total_SS
  )
}

analyze_variance_decomposition <- function(NullHillValues, metric_column = "TD_beta") {
  per_group <- function(x) if (is.null(x)) NULL else lapply(x, decompose_variance, metric_column = metric_column)
  list(
    TotalData = decompose_variance(NullHillValues$TotalData, metric_column),
    SplitByPopulation = per_group(NullHillValues$SplitByPopulation),
    SplitBySuperPopulation = per_group(NullHillValues$SplitBySuperPopulation)
  )
}

print_variance_summary <- function(variance_decomposition) {
  cat("\n=== Variance Decomposition Analysis ===\n")
  if (!is.null(variance_decomposition$TotalData)) {
    cat("\nTotal Data Variance Decomposition:\n")
    cat(sprintf("  Total variance: %.6f\n", variance_decomposition$TotalData$total_variance))
    cat(sprintf("  Between-sample variance: %.6f (%.1f%%)\n",
                variance_decomposition$TotalData$between_sample_variance,
                variance_decomposition$TotalData$prop_sample * 100))
    cat(sprintf("  Within-sample (variant) variance: %.6f (%.1f%%)\n",
                variance_decomposition$TotalData$within_sample_variance,
                variance_decomposition$TotalData$prop_variant * 100))
  }
  for (level in c("SplitByPopulation", "SplitBySuperPopulation")) {
    if (is.null(variance_decomposition[[level]])) next
    cat(sprintf("\nPer-%s Variance Decomposition:\n", sub("^SplitBy", "", level)))
    for (g in names(variance_decomposition[[level]])) {
      vd <- variance_decomposition[[level]][[g]]
      if (!is.null(vd)) cat(sprintf("  %s: %.1f%% sample, %.1f%% variant\n", g, vd$prop_sample * 100, vd$prop_variant * 100))
    }
  }
  cat("=====================================\n\n")
}

#' Summary CSV: filtered means per group, the variance decomposition, run shape
write_summary_file <- function(outputfile, numSampleSets, numVariantSets,
                               variance_decomposition, FilteredHillValues) {
  base_name <- sub("\\.(rds|RData)$", "", outputfile)
  csv_file <- paste0(base_name, "_summary.csv")
  row <- function(category, metric, value) data.frame(Category = category, Metric = metric,
                                                     Value = as.character(value), stringsAsFactors = FALSE)

  out <- list(row("General", "Output_File", basename(outputfile)),
              row("General", "Sample_Sets", numSampleSets),
              row("General", "Variant_Sets", numVariantSets),
              row("General", "Total_Replicates", numSampleSets * numVariantSets))

  ## Filtered means per group: a per-group counterpart of the plan's summary.csv.
  for (level in c("SplitByPopulation", "SplitBySuperPopulation")) {
    groups <- FilteredHillValues[[level]]
    if (is.null(groups)) next
    label <- sub("^SplitBy", "Filtered_", level)
    for (g in names(groups)) {
      d <- groups[[g]]
      if (!is.data.frame(d) || nrow(d) == 0) next
      for (stat in c("n_replicates", "mean_TD_gamma", "sd_TD_gamma", "mean_TD_alpha", "sd_TD_alpha",
                     "mean_TD_beta", "sd_TD_beta", "var_TD_beta")) {
        value <- switch(stat,
                        n_replicates = nrow(d),
                        mean_TD_gamma = mean(d$TD_gamma, na.rm = TRUE), sd_TD_gamma = sd(d$TD_gamma, na.rm = TRUE),
                        mean_TD_alpha = mean(d$TD_alpha, na.rm = TRUE), sd_TD_alpha = sd(d$TD_alpha, na.rm = TRUE),
                        mean_TD_beta = mean(d$TD_beta, na.rm = TRUE), sd_TD_beta = sd(d$TD_beta, na.rm = TRUE),
                        var_TD_beta = var(d$TD_beta, na.rm = TRUE))
        out[[length(out) + 1L]] <- row(paste0(label, "_", g), stat, signif(value, 6))
      }
    }
  }

  if (!is.null(variance_decomposition)) {
    td <- variance_decomposition$TotalData
    if (!is.null(td)) {
      out[[length(out) + 1L]] <- row("Total_Variance", "Total", signif(td$total_variance, 6))
      out[[length(out) + 1L]] <- row("Total_Variance", "Between_Sample", signif(td$between_sample_variance, 6))
      out[[length(out) + 1L]] <- row("Total_Variance", "Between_Sample_Pct", signif(td$prop_sample * 100, 3))
      out[[length(out) + 1L]] <- row("Total_Variance", "Within_Sample_Variant", signif(td$within_sample_variance, 6))
      out[[length(out) + 1L]] <- row("Total_Variance", "Within_Sample_Variant_Pct", signif(td$prop_variant * 100, 3))
    }
    for (level in c("SplitByPopulation", "SplitBySuperPopulation")) {
      for (g in names(variance_decomposition[[level]])) {
        vd <- variance_decomposition[[level]][[g]]
        if (is.null(vd)) next
        category <- paste0("Null_Variance_", sub("^SplitBy", "", level), "_", g)
        out[[length(out) + 1L]] <- row(category, "Sample_Variance_Pct", signif(vd$prop_sample * 100, 3))
        out[[length(out) + 1L]] <- row(category, "Variant_Variance_Pct", signif(vd$prop_variant * 100, 3))
      }
    }
  }

  write.csv(do.call(rbind, out), csv_file, row.names = FALSE)
  message("Summary CSV saved to: ", csv_file)
  invisible(csv_file)
}

#' Paired contrasts between pipeline pairs in the null distribution
#'
#' For every two pipeline pairs in a group (e.g. AB vs BC), takes d = beta_AB - beta_BC
#' within each null replicate (paired: both come from the same sampled variants/samples).
#' The spread of d across replicates is the null's own sampling variability.
#'
#' @param null_pw Named list (group -> data.frame with site1, site2, TD_beta, replicate)
#' @param focal Optional pipeline name; if given, only pairs involving it are contrasted
#'   ("is my pipeline closer to B than to C?"), which also shrinks the Bonferroni count
#' @return Data frame, one row per group and contrast: Mean_Diff, 95% interval of d,
#'   Prop_Positive, two-sided empirical sign p-value (P) and Bonferroni P_adj across all
#'   contrasts. NULL if there is nothing to compare.
pairwise_null_contrasts <- function(null_pw, focal = NULL) {
  rows <- lapply(names(null_pw), function(g) {
    n <- null_pw[[g]]
    if (!is.data.frame(n) || !"replicate" %in% names(n)) return(NULL)
    n <- n[n$site1 != n$site2, ]
    if (!is.null(focal)) n <- n[n$site1 == focal | n$site2 == focal, ]
    key <- paste(pmin(n$site1, n$site2), pmax(n$site1, n$site2), sep = "-")
    w <- tapply(n$TD_beta, list(n$replicate, key), mean)  # replicates x pairs
    w <- w[, colSums(!is.na(w)) > 0, drop = FALSE]
    if (ncol(w) < 2) return(NULL)
    combos <- combn(colnames(w), 2, simplify = FALSE)
    do.call(rbind, lapply(combos, function(cc) {
      d <- w[, cc[1]] - w[, cc[2]]
      d <- d[!is.na(d)]
      B <- length(d)
      if (B < 2) return(NULL)
      data.frame(Group = g, Pair1 = cc[1], Pair2 = cc[2], N_Replicates = B,
                 Mean_Diff = mean(d),
                 Lower95 = unname(quantile(d, 0.025)), Upper95 = unname(quantile(d, 0.975)),
                 Prop_Positive = mean(d > 0),
                 P = min(2 * (min(sum(d > 0), sum(d < 0)) + 1) / (B + 1), 1),
                 stringsAsFactors = FALSE)
    }))
  })
  out <- do.call(rbind, rows)
  if (is.null(out) || nrow(out) == 0) return(NULL)
  rownames(out) <- NULL
  out$P_adj <- pmin(out$P * nrow(out), 1)
  out
}

## ===========================================================================
## Plots and the MultiQC section
##
## Base R graphics only: this task runs in the pinned r-base + data.table + optparse image,
## so no ggplot2, no pals and no base64enc. The figures are drawn with graphics/grDevices and
## inlined into one HTML custom-content file by a small base64 encoder below. Every figure is
## guarded, so a failing graphics device or an empty group costs that figure only -- never the
## CSVs, the rds or the rest of the MultiQC section.
## ===========================================================================

HILL_LABELS <- c(TD_gamma = "gamma", TD_alpha = "alpha", TD_beta = "beta")

finite <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[is.finite(x)]
}

## cairo is what conda-forge r-base ships. Falls back to the default device with a warning
## rather than killing the task on a build without it.
open_png <- function(file, width, height, dpi) {
  if (isTRUE(capabilities("cairo")))
    grDevices::png(file, width = width, height = height, units = "in", res = dpi,
                   bg = "white", type = "cairo")
  else {
    warning("cairo is not available; using the default png device", call. = FALSE)
    grDevices::png(file, width = width, height = height, units = "in", res = dpi, bg = "white")
  }
}

## Draw into a file; whatever goes wrong stays with that one file.
save_figure <- function(file, width, height, dpi, draw) {
  ok <- tryCatch({
    open_png(file, width, height, dpi)
    on.exit(grDevices::dev.off(), add = TRUE)
    draw()
    TRUE
  }, error = function(e) {
    message("  figure failed (", basename(file), "): ", conditionMessage(e))
    FALSE
  })
  if (!isTRUE(ok) || !file.exists(file)) {
    if (file.exists(file)) unlink(file)
    return(FALSE)
  }
  message("  Saved: ", file)
  TRUE
}

plot_colours <- function(n) {
  if (n <= 0) return(character(0))
  grDevices::hcl.colors(n, if (n <= 8) "Dark 3" else "Dynamic")
}

## Caption for the comparison figures: what the dashed line is and how wide the null spreads.
## Deliberately no p-value -- the tables carry the same P/P_adj as the CSVs, and a figure
## subtitle computed a second way would quietly disagree with them.
null_note <- function(null_values, filtered_value) {
  q <- if (length(null_values) > 1) stats::quantile(null_values, c(0.025, 0.975), names = FALSE) else c(NA, NA)
  paste0("filtered ", signif(filtered_value, 4),
         " | null median ", signif(stats::median(null_values), 4),
         " [", signif(q[1], 4), ", ", signif(q[2], 4), "]",
         " | ", length(null_values), " null draws")
}

#' Null beta density, with the filtered value marked
plot_null_density <- function(null_df, filtered_df, file, dpi) {
  n <- finite(null_df$TD_beta)
  f <- finite(if (is.data.frame(filtered_df)) filtered_df$TD_beta else filtered_df)
  if (length(n) < 3 || length(unique(n)) < 2) return(FALSE)
  save_figure(file, 9, 6, dpi, function() {
    graphics::par(mar = c(4.5, 4.5, 4, 1))
    graphics::plot(stats::density(n), col = "#0072B2", lwd = 2,
                   main = "Null distribution of beta", xlab = "beta (TD_beta)", ylab = "density")
    if (length(f) > 0) {
      graphics::abline(v = mean(f), col = "#D55E00", lwd = 2, lty = 2)
      graphics::legend("topright", bty = "n", lwd = c(2, 2), lty = c(1, 2),
                       col = c("#0072B2", "#D55E00"),
                       legend = c(sprintf("null (%d draws)", length(n)),
                                  sprintf("filtered (mean %.4f)", mean(f))))
      graphics::mtext(null_note(n, mean(f)), side = 3, line = 0.2, cex = 0.75, col = "grey30")
    }
  })
}

#' Null beta densities of every group in one panel
## A group whose null draws are all the same value has no density to draw (beta is capped at 1, so
## a saturated group is exactly 1 for every draw). Dropping those groups silently made a figure
## show one of three populations; they are drawn as a point mass and labelled instead.
plot_group_densities <- function(null_groups, file, dpi, title) {
  n <- finite(unlist(lapply(null_groups, function(d) d$TD_beta)))
  if (length(null_groups) < 1 || length(n) < 3) return(FALSE)
  save_figure(file, 9, 6, dpi, function() {
    graphics::par(mar = c(6.5, 4.5, 4, 1))
    cols <- plot_colours(length(null_groups))
    dens <- list(); points_at <- list()
    for (g in names(null_groups)) {
      v <- finite(null_groups[[g]]$TD_beta)
      if (length(v) == 0) { dens[[g]] <- NULL; next }
      if (length(unique(v)) < 2) { points_at[[g]] <- mean(v); dens[[g]] <- NULL; next }
      dens[[g]] <- stats::density(v)
    }
    if (length(dens) == 0 && length(points_at) == 0) return(invisible(NULL))
    xs <- n
    if (length(points_at) > 0) xs <- c(xs, unlist(points_at))
    ymax <- 0
    for (d in dens) ymax <- max(ymax, d$y)
    if (!is.finite(ymax)) ymax <- 1
    graphics::plot(NA, xlim = range(xs), ylim = c(0, ymax), xlab = "beta (TD_beta)",
                   ylab = "density", main = title)
    i <- 0; drawn <- character(0); col_of <- character(0); spikes <- character(0)
    for (g in names(null_groups)) {
      i <- i + 1
      if (!is.null(dens[[g]])) {
        graphics::lines(dens[[g]], col = cols[i], lwd = 2)
      } else if (!is.null(points_at[[g]])) {
        ## One value for every draw: a spike, not a distribution.
        graphics::segments(points_at[[g]], 0, points_at[[g]], ymax * 0.85, col = cols[i], lwd = 2.5)
        spikes <- c(spikes, sprintf("%s at %g", g, points_at[[g]]))
      } else next
      drawn <- c(drawn, g); col_of <- c(col_of, cols[i])
    }
    graphics::legend("topright", bty = "n", lwd = 2, col = col_of, legend = drawn, cex = 0.85)
    if (length(spikes) > 0)
      graphics::mtext(paste0("all draws equal for ", paste(spikes, collapse = ", "), " (spike)"),
                      side = 1, line = 4.2, cex = 0.7, col = "grey30")
  })
}

#' Per group: null beta histogram with the filtered value as a dashed line
plot_group_comparisons <- function(null_groups, filtered_groups, file, dpi, max_groups = 6,
                                   title = "Filtered beta (dashed) against the null") {
  keys <- intersect(names(null_groups), names(filtered_groups))
  if (length(keys) == 0) return(FALSE)
  keys <- keys[order(nchar(keys), keys)]
  keys <- keys[seq_len(min(length(keys), max_groups))]
  nc <- min(2, length(keys)); nr <- ceiling(length(keys) / nc)
  save_figure(file, 6 * nc, 4.5 * nr, dpi, function() {
    graphics::par(mfrow = c(nr, nc), mar = c(5.5, 4.5, 3, 1), oma = c(0, 0, 2, 0))
    drawn <- 0
    for (g in keys) {
      n <- finite(null_groups[[g]]$TD_beta)
      fg <- filtered_groups[[g]]
      f <- finite(if (is.data.frame(fg)) fg$TD_beta else fg)
      f_mean <- if (length(f) > 0 && any(is.finite(f))) mean(f[is.finite(f)]) else NA_real_
      if (length(n) < 3) { graphics::plot.new(); next }
      drawn <- drawn + 1
      note <- null_note(n, f_mean)
      if (length(unique(n)) < 2) {
        ## hist() would pad a constant vector to [0, value] and draw one bar across the whole
        ## panel, which reads as a broad distribution. Show the single value instead.
        graphics::plot(NA, xlim = c(n[1] - 0.5, n[1] + 0.5), ylim = c(0, 1), xlab = "",
                       ylab = "", main = g, axes = FALSE, cex.main = 0.95)
        graphics::rect(n[1] - 0.06, 0, n[1] + 0.06, 0.9, col = "#56B4E9", border = "white")
        graphics::axis(1, at = n[1], labels = format(n[1], digits = 4))
        graphics::axis(2, at = c(0, 1), labels = c(0, length(n)), las = 2)
        graphics::box()
        graphics::mtext("every null draw equal", side = 3, line = 0.1, cex = 0.7, col = "grey30")
      } else {
        graphics::hist(n, breaks = 30, col = "#56B4E9", border = "white",
                       main = g, xlab = "beta (TD_beta)", ylab = "null draws",
                       cex.main = 0.95, cex.lab = 0.8)
      }
      ## A handful of draws is not a distribution: show them as points rather than a shape.
      if (length(n) < 20) graphics::rug(n, col = "#0072B2", lwd = 2, ticksize = 0.12)
      if (is.finite(f_mean))
        graphics::abline(v = f_mean, col = "#D55E00", lwd = 2, lty = 2)
      else
        graphics::mtext("filtered value undefined (NaN)", side = 1, line = 3.2, cex = 0.7,
                        col = "#D55E00")
      graphics::mtext(note, side = 1, line = 4.2, cex = 0.6, col = "grey30")
    }
    if (drawn == 0) { graphics::plot.new(); return(invisible(NULL)) }
    graphics::mtext(title, side = 3, line = 0.3, outer = TRUE, font = 2, cex = 0.9)
  })
}

#' Filtered beta against the null mean beta, one point per pipeline pair
plot_effect_scatter <- function(align, file, dpi, title = "Filtered vs null mean beta") {
  if (is.null(align) || nrow(align) == 0) return(FALSE)
  x <- finite(align$Null_Mean_Beta); y <- finite(align$Filtered_Beta)
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 1) return(FALSE)
  save_figure(file, 7, 6.5, dpi, function() {
    graphics::par(mar = c(4.5, 4.5, 3, 1))
    lim <- range(c(x[ok], y[ok]))
    graphics::plot(x[ok], y[ok], pch = 19, col = "#0072B2", xlim = lim, ylim = lim,
                   xlab = "null mean beta", ylab = "filtered beta", main = title)
    graphics::abline(0, 1, lty = 2, col = "grey40")
    graphics::abline(h = mean(y[ok]), v = mean(x[ok]), col = "grey85")
    graphics::legend("topleft", bty = "n", lty = 2, col = "grey40", legend = "x = y (no difference)")
    graphics::mtext(paste0(nrow(align), " pipeline pairs; below the line = closer than the null expects"),
                    side = 3, line = 0.2, cex = 0.7, col = "grey30")
  })
}

#' Pairwise beta difference heatmap, one panel per group, * where P_adj < 0.05
plot_pairwise_heatmap <- function(align, file, dpi, title, max_groups = 6) {
  if (is.null(align) || nrow(align) == 0) return(FALSE)
  groups <- unique(align$Group)
  groups <- groups[order(nchar(groups), groups)]
  groups <- groups[seq_len(min(length(groups), max_groups))]
  nc <- min(2, length(groups)); nr <- ceiling(length(groups) / nc)
  save_figure(file, 6 * nc, 5 * nr, dpi, function() {
    graphics::par(mfrow = c(nr, nc), mar = c(6, 6, 3.5, 1), oma = c(0, 0, 2, 0))
    pal <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
    for (g in groups) {
      d <- align[align$Group == g, ]
      labs <- sort(unique(c(d$Pipeline, d$Neighbour)))
      k <- length(labs)
      if (k < 2) { graphics::plot.new(); next }
      m <- matrix(NA_real_, k, k, dimnames = list(labs, labs))
      sig <- matrix(FALSE, k, k, dimnames = list(labs, labs))
      for (i in seq_len(nrow(d))) {
        m[d$Pipeline[i], d$Neighbour[i]] <- d$Difference[i]
        sig[d$Pipeline[i], d$Neighbour[i]] <- !is.na(d$P_adj[i]) && d$P_adj[i] < 0.05
      }
      lim <- max(abs(m), na.rm = TRUE)
      if (!is.finite(lim) || lim == 0) lim <- 1
      graphics::image(seq_len(k), seq_len(k), t(m[k:1, , drop = FALSE]), col = pal,
                      zlim = c(-lim, lim), axes = FALSE, xlab = "", ylab = "", main = g, cex.main = 0.95)
      graphics::axis(1, at = seq_len(k), labels = labs, las = 2, cex.axis = 0.8)
      graphics::axis(2, at = seq_len(k), labels = rev(labs), las = 2, cex.axis = 0.8)
      graphics::box()
      stars <- which(sig, arr.ind = TRUE)
      if (nrow(stars) > 0)
        graphics::text(stars[, 2], k + 1 - stars[, 1], "*", cex = 1.5, col = "grey20")
      graphics::mtext(sprintf("mean diff %.4f", mean(m, na.rm = TRUE)), side = 3, line = 0.1, cex = 0.7, col = "grey30")
    }
    graphics::mtext(paste0(title, "  (filtered - null mean; * = P_adj < 0.05)"),
                    side = 3, line = 0.3, outer = TRUE, font = 2)
  })
}

## ===========================================================================
## MultiQC custom-content file
## ===========================================================================

B64_ALPHABET <- c(LETTERS, letters, as.character(0:9), "+", "/")

## Base64 of a raw vector. Hand-rolled because the report image has no base64enc, and it is
## the only way to get images into an HTML custom-content section, whose leading comment can
## declare the id, section name and parent (a bare PNG cannot carry any of it).
base64_encode <- function(bytes) {
  n <- length(bytes)
  if (n == 0) return("")
  pad <- (3 - n %% 3) %% 3
  b <- c(as.integer(bytes), rep(0L, pad))
  m <- matrix(b, nrow = 3)
  v <- m[1, ] * 65536 + m[2, ] * 256 + m[3, ]
  idx <- rbind(v %/% 262144, (v %/% 4096) %% 64, (v %/% 64) %% 64, v %% 64) + 1L
  out <- B64_ALPHABET[as.vector(idx)]
  if (pad > 0) out[(length(out) - pad + 1):length(out)] <- "="
  paste(out, collapse = "")
}

base64_file <- function(path) base64_encode(readBin(path, "raw", file.size(path)))

html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

## Alignment table as HTML. One row per group, pipeline and neighbour, so nothing is keyed
## twice (a TSV would collapse duplicate labels silently).
as_html_table <- function(align, caption) {
  if (is.null(align) || nrow(align) == 0) return("")
  cols <- c("Group", "Pipeline", "Rank", "Neighbour", "Filtered_Beta", "Null_Mean_Beta",
            "Difference", "P", "P_adj", "Versus_Null")
  cols <- intersect(cols, names(align))
  head <- paste0("<tr>", paste0("<th>", html_escape(cols), "</th>", collapse = ""), "</tr>")
  fmt <- function(v) {
    if (is.numeric(v)) ifelse(is.na(v), "", formatC(v, digits = 4, format = "g"))
    else ifelse(is.na(v), "", html_escape(as.character(v)))
  }
  body <- vapply(seq_len(nrow(align)), function(i) {
    paste0("<tr>", paste0("<td>", fmt(align[[cols[1]]][i]), "</td>", collapse = ""),
           paste0(vapply(cols[-1], function(cn) paste0("<td>", fmt(align[[cn]][i]), "</td>"), ""), collapse = ""),
           "</tr>")
  }, "")
  paste0("<h4>", html_escape(caption), "</h4>",
         "<table class=\"table table-sm table-striped\"><thead>", head, "</thead><tbody>",
         paste0(body, collapse = ""), "</tbody></table>")
}

methods_html <- function(plan, correction) {
  st <- plan$settings
  paste0(
    "<p>Null Hill numbers are drawn by resampling ", st$numVariantSets, " variant set(s)",
    if (!is.null(st$numSampleSets) && st$numSampleSets > 1) paste0(" for each of ", st$numSampleSets, " sample set(s)") else "",
    " from the null distribution; the filtered call set is compared with those draws, never with a fixed expectation.</p>",
    "<p>Pairwise beta of two pipelines is compared to its own null via ", html_escape(correction),
    " adjustment over the pairs of the same level, so <code>P_adj</code> in the tables is the value the CSVs carry. ",
    "A pair with <code>P_adj &lt; 0.05</code> is called closer than or farther than the null expects, ",
    "depending on the sign of the difference.</p>",
    "<p>Lower beta means the two pipelines agree more closely on the variants they called. ",
    "Figures are drawn from the same tables; they annotate no p-value of their own, so the ",
    "caption numbers are descriptive (median, 2.5th and 97.5th percentile of the null draws) and ",
    "the statistical claim is the one in the tables.</p>")
}

#' Write the whole MultiQC payload as one HTML custom content file
## Which group split the plan produced. evaluateSuperPopulation / evaluatePopulation are plan
## settings and the test data has the superpopulation one off, so a curated set that insists on
## superpopulations would silently draw two of its five figures. Prefer the finer split, fall
## back to the coarser one, and let the caller skip the grouped figures if neither exists.
GROUP_LEVELS <- c(superpopulation = "SplitBySuperPopulation", population = "SplitByPopulation")

pick_level <- function(NullHillValues) {
  for (lv in names(GROUP_LEVELS)) {
    groups <- NullHillValues[[GROUP_LEVELS[[lv]]]]
    if (!is.null(groups) && length(groups) > 0) return(lv)
  }
  NULL
}

level_alignment_key <- function(level) paste0("by_", level)

## One short line under each figure heading: what the reader is looking at, in the report.
figure_note <- function(kind, level = NULL) {
  switch(kind,
    null_beta = "Where beta lands when the samples are shuffled. A filtered beta left of this cloud is lower (closer) than chance.",
    null_by_group = paste0("The same cloud split by ", level,
                           ", to show that the null expectation is not one number for all groups."),
    filtered_by_group = paste0("Filtered beta (dashed) against its null draws per ", level,
                               ": how far outside the cloud the filtered value sits."),
    effect = "One point per pipeline pair: under the diagonal means the filtered pair is closer than the null mean predicts.",
    pairwise = paste0("Filtered minus null mean beta per pair and ", level,
                      ". Blue is closer than expected, red farther; * marks P_adj < 0.05."),
    "")
}

write_mqc_html <- function(file, base, plan, alignment_results, figure_files, correction, max_mb = 25) {
  levels <- list(total = "All pipelines", by_superpopulation = "By superpopulation",
                 by_population = "By population")
  tables <- paste0(vapply(names(levels), function(lv) {
    as_html_table(alignment_results[[lv]], paste0("Pipeline alignment — ", levels[[lv]]))
  }, ""), collapse = "")
  figures <- character(0)
  for (nm in names(figure_files)) {
    fig <- figure_files[[nm]]
    p <- if (is.list(fig)) fig$path else fig
    note <- if (is.list(fig)) fig$note else NULL
    if (is.null(p) || !file.exists(p)) next
    figures <- c(figures, paste0("<h4>", html_escape(nm), "</h4>",
                                 if (is.null(note) || !nzchar(note)) "" else paste0("<p>", html_escape(note), "</p>"),
                                 "<div class=\"mqc-custom-content-image\"><img src=\"data:image/png;base64,",
                                 base64_file(p), "\" /></div>"))
  }
  header <- paste0("<!--\n",
                   "id: diversity\n",
                   "section_name: Diversity analysis\n",
                   "description: Null-replicate diversity, pipeline alignment and the filtered-vs-null comparison\n",
                   "-->")   # a PNG cannot carry a header; an HTML custom content file can
  body <- paste0("<p>Diversity analysis of the filtered call set",
                 " (q = ", plan$settings$qHillNumber, ", ", correction, " correction)",
                 ". Full tables are in the <code>closest_pipelines_*.csv</code> files.",
                 "</p>", tables, paste0(figures, collapse = ""),
                 "<h4>Methods</h4>", methods_html(plan, correction))
  writeLines(paste0(header, "\n", body), file, useBytes = TRUE)
  mb <- file.size(file) / 1024^2
  if (mb > max_mb)
    warning(sprintf(paste0("MultiQC diversity payload is %.1f MB (> %d MB): the report stays usable but the ",
                           "MultiQC HTML gets heavy, so drop figures from the curated set."), mb, max_mb), call. = FALSE)
  message("  Saved: ", file, sprintf(" (%.1f MB)", mb))
  invisible(file)
}

## ===========================================================================
## Assemble and report -- R/steps.R
## ===========================================================================

#' Combine shard results into NullHillValues (named list by component; groups by
#' description). Stops if any (sample set, variant set) is missing or duplicated.
assemble_null <- function(shards, plan) {
  st <- plan$settings
  all <- rbindlist(shards)
  got <- unique(all[, .(sample_set_id, variant_set_id)])
  if (nrow(got) != nrow(unique(all[component == "TotalData", .(sample_set_id, variant_set_id)])) ||
      nrow(all[component == "TotalData"]) != nrow(got)) stop("Duplicated replicates across shards")
  want <- CJ(sample_set_id = seq_len(st$numSampleSets), variant_set_id = seq_len(st$numVariantSets))
  miss <- want[!got, on = c("sample_set_id", "variant_set_id")]
  if (nrow(miss) > 0) stop(nrow(miss), " replicates missing from the shards, e.g. sample set ",
                           miss$sample_set_id[1], " variant set ", miss$variant_set_id[1])
  all$replicate <- (all$sample_set_id - 1L) * st$numVariantSets + all$variant_set_id
  setorder(all, sample_set_id, variant_set_id)
  ## Normalise the shard values before anything is derived from them. M_homog is 1/TD_beta,
  ## and dividing an unrounded TD_beta put the result on a different 10-digit grid than the
  ## TD_beta that gets stored: one replicate of a real run ended up with TD_beta
  ## 1.000614884 but M_homog 0.99938549379999997 instead of 0.9993854938, which survived
  ## rounding and kept the rds md5 unstable against drift anywhere upstream.
  all <- round_doubles(all)
  hill <- list()
  for (comp in unique(all$component)) {
    d <- all[component == comp]
    d[, q := st$qHillNumber]
    if (!grepl("^Pairwise", comp)) d[, c("site1", "site2") := NULL][, M_homog := 1 / TD_beta]
    desc <- if (grepl("SuperPopulation", comp)) plan$super_desc else plan$pop_desc
    parts <- lapply(split(d, by = "group", keep.by = FALSE), function(x) as.data.frame(x[, component := NULL]))
    if (comp %in% c("TotalData", "PairwiseTotalData")) {
      hill[[comp]] <- parts[["Overall"]]
    } else {
      names(parts) <- ifelse(is.na(desc[names(parts)]), names(parts), desc[names(parts)])
      hill[[comp]] <- parts
    }
  }
  hill
}

#' Rename a component's groups the way assemble_null does
#'
#' assemble_null names the null groups by description (pop_desc/super_desc) while the plan's
#' FilteredHillValues keep the raw code, so compare_pairwise_to_null's intersect() of the two
#' comes back empty and the by-population / by-superpopulation alignment is silently blank.
#' Renaming the filtered side with the same rule (a code without a description stays itself)
#' is what makes those levels comparable.
desc_names <- function(groups, comp, plan) {
  if (is.null(groups) || comp %in% c("TotalData", "PairwiseTotalData")) return(groups)
  desc <- if (grepl("SuperPopulation", comp)) plan$super_desc else plan$pop_desc
  if (is.null(desc)) return(groups)
  names(groups) <- ifelse(is.na(desc[names(groups)]), names(groups), desc[names(groups)])
  groups
}

relabel_filtered <- function(FilteredHillValues, plan) {
  for (comp in names(FilteredHillValues)) {
    if (is.data.frame(FilteredHillValues[[comp]])) next
    FilteredHillValues[[comp]] <- desc_names(FilteredHillValues[[comp]], comp, plan)
  }
  FilteredHillValues
}

#' Closest-pipeline rankings, null pair contrasts, variance decomposition, .rds, summary,
#' and with `plots = TRUE` the figures plus the MultiQC custom-content file
write_report <- function(plan, NullHillValues, outputfile, focalPipeline = NULL, correction = "minP",
                         plots = TRUE, plot_dir = "plots", plot_dpi = 150) {
  st <- plan$settings
  correction <- match.arg(correction, c("minP", "bonferroni"))
  options(compareDiversity.alternative = st$alternative, compareDiversity.correction = correction)
  FilteredHillValues <- plan$FilteredHillValues
  dir.create(dirname(outputfile), recursive = TRUE, showWarnings = FALSE)
  if (!is.null(focalPipeline) && !focalPipeline %in% plan$pipelines) {
    stop("--focal-pipeline '", focalPipeline, "' not found. Pipelines: ", paste(plan$pipelines, collapse = ", "))
  }
  base <- tools::file_path_sans_ext(outputfile)

  ## Normalise before anything is written, so the CSVs and the rds carry the same digits.
  ## Rounding only at saveRDS() left the tables unrounded and they then disagreed with the
  ## rds field for field (Filtered_Beta 1.2258064516129 in the CSV, 1.225806452 in the rds).
  NullHillValues <- round_doubles(NullHillValues)
  FilteredHillValues <- round_doubles(relabel_filtered(FilteredHillValues, plan))

  variance_decomposition <- NULL
  if (st$numSampleSets > 1) {
    variance_decomposition <- analyze_variance_decomposition(NullHillValues)
    print_variance_summary(variance_decomposition)
  }

  ## Pipeline alignment: rank the other pipelines by filtered pairwise beta (lower = more
  ## similar) and compare each pair to the null
  message("\n=== Pipeline Alignment (closest pipelines) ===")
  levels <- list(total = "PairwiseTotalData", by_population = "PairwiseSplitByPopulation",
                 by_superpopulation = "PairwiseSplitBySuperPopulation",
                 by_population_byvariant = "PairwiseSplitByPopulationByVariant",
                 by_superpopulation_byvariant = "PairwiseSplitBySuperPopulationByVariant")
  as_groups <- function(x, comp) if (comp == "PairwiseTotalData" && !is.null(x)) list(Overall = x) else x
  alignment_results <- list()
  for (level in names(levels)) {
    comp <- levels[[level]]
    long <- compare_pairwise_to_null(as_groups(FilteredHillValues[[comp]], comp), as_groups(NullHillValues[[comp]], comp),
                                     focal = focalPipeline)
    if (is.null(long)) next
    ## Bonferroni: smallest possible P (1/(B + 1) one-sided, 2/(B + 1) two-sided) times the
    ## number of tests. minP: smallest adjusted P is 1/(B + 1) whatever the number of tests.
    n_tests <- nrow(long) / 2
    p_min <- (if (st$alternative == "two.sided") 2 else 1) * n_tests / (st$numVariantSets + 1)
    if (correction == "bonferroni" && p_min > 0.05) {
      warning(sprintf(paste0("%s: with %d tests and %d variant sets the smallest possible P_adj is %.3f, so no pair can be ",
                             "called closer/farther than the null at 0.05. Need numVariantSets >= %d%s."),
                      level, n_tests, st$numVariantSets, min(1, p_min),
                      ceiling((if (st$alternative == "two.sided") 40 else 20) * n_tests),
                      if (is.null(focalPipeline)) " (or use --focal-pipeline)" else ""))
    }
    ## Round before the CSV is written, so the table and the rds disagree in no field.
    alignment_results[[level]] <- round_doubles(rank_closest_pipelines(long, focal = focalPipeline))
    f <- paste0(base, "_closest_pipelines_", level, ".csv")
    write.csv(alignment_results[[level]], f, row.names = FALSE)
    message("  Saved: ", f)
  }

  ## Do pipeline pairs differ from each other in the null? (paired within replicate)
  message("\n=== Null Pairwise Contrasts (e.g. beta(AB) - beta(BC)) ===")
  contrast_results <- list()
  for (level in names(levels)) {
    comp <- levels[[level]]
    contrast_results[[level]] <- round_doubles(pairwise_null_contrasts(as_groups(NullHillValues[[comp]], comp),
                                                                      focal = focalPipeline))
    if (is.null(contrast_results[[level]])) next
    n_tests <- nrow(contrast_results[[level]]); B <- min(contrast_results[[level]]$N_Replicates)
    if (2 * n_tests / (B + 1) > 0.05) {
      warning(sprintf("%s pair contrasts: %d tests with %d replicates, smallest possible P_adj is %.3f (> 0.05)",
                      level, n_tests, B, min(1, 2 * n_tests / (B + 1))))
    }
    f <- paste0(base, "_pair_contrasts_", level, ".csv")
    write.csv(contrast_results[[level]], f, row.names = FALSE)
    message("  Saved: ", f)
  }

  AnalysisMetadata <- c(st[c("numSampleSets", "numVariantSets", "qHillNumber", "downSampleByPop", "downSampleBySuperPop",
                             "evaluatePopulation", "evaluateSuperPopulation", "nullBlocks", "fastQ2", "alternative", "seed")],
                        list(correction = correction, focalPipeline = focalPipeline,
                             totalReplicates = st$numSampleSets * st$numVariantSets, inputs = plan$inputs,
                             null = plan$null_info, variance_decomposition = variance_decomposition))

  ## The rds is the one output whose bytes are not asserted (tests/.nftignore): it is a table
  ## of ~440k doubles, so a couple of ULP of BLAS or long-double drift flips an md5 digit
  ## whenever a value sits on a rounding boundary, and no precision that keeps the science
  ## fixes that. Its content is covered by the closest_pipelines and summary CSVs, which are
  ## still md5-compared and are written from the normalised tables above.
  ## One saveRDS of a named list instead of save(): readRDS() returns the objects for an
  ## explicit assignment, where load() writes into the caller's environment (silently
  ## overwriting same-named objects) and cannot be used for a subdirectory-free read.
  saveRDS(list(NullHillValues = NullHillValues, FilteredHillValues = FilteredHillValues,
               AnalysisMetadata = AnalysisMetadata, alignment_results = alignment_results,
               contrast_results = contrast_results), file = outputfile)
  message("Results saved to ", outputfile)

  if (!is.null(variance_decomposition))
    write_summary_file(outputfile, st$numSampleSets, st$numVariantSets, variance_decomposition, FilteredHillValues)

  ## Everything below is extra: a failure here must not cost the CSVs or the rds above.
  if (isTRUE(plots)) {
    tryCatch(
      make_plots_and_mqc(base, plan, NullHillValues, FilteredHillValues, alignment_results, correction,
                         plot_dir, plot_dpi),
      error = function(e) warning("Plots and the MultiQC section were skipped: ", conditionMessage(e), call. = FALSE))
  }
  invisible(outputfile)
}

#' Curated figures into plot_dir plus the single MultiQC HTML section
make_plots_and_mqc <- function(base, plan, NullHillValues, FilteredHillValues, alignment_results, correction,
                               plot_dir, plot_dpi) {
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  message("\n=== Diversity figures ===")
  fig <- function(nm) file.path(plot_dir, paste0(base, "_", nm, ".png"))
  kept <- list()
  add <- function(label, path, ok, note = NULL)
    if (isTRUE(ok) && file.exists(path)) kept[[label]] <<- list(path = path, note = note)

  null_total <- NullHillValues[["TotalData"]]
  filt_total <- FilteredHillValues[["TotalData"]]
  add("Null distribution of beta", fig("null_density_beta"),
      plot_null_density(null_total, filt_total, fig("null_density_beta"), plot_dpi),
      figure_note("null_beta"))

  ## The plan decides which split exists: the test data runs with evaluateSuperPopulation off
  ## and only has populations, so the grouped figures follow whatever it produced instead of
  ## insisting on superpopulations and dropping out.
  level <- pick_level(NullHillValues)
  if (is.null(level)) {
    message("  no population or superpopulation split in the null; grouped figures skipped")
  } else {
    null_groups <- NullHillValues[[GROUP_LEVELS[[level]]]]
    filt_groups <- FilteredHillValues[[GROUP_LEVELS[[level]]]]
    align <- alignment_results[[level_alignment_key(level)]]
    label <- paste0(level, " ")
    add(paste0("Null beta by ", level), fig(paste0("null_density_", level)),
        plot_group_densities(null_groups, fig(paste0("null_density_", level)), plot_dpi,
                             paste0("Null distribution of beta by ", level)),
        figure_note("null_by_group", level))
    add(paste0("Filtered vs null beta by ", level), fig(paste0("null_vs_filtered_", level)),
        plot_group_comparisons(null_groups, filt_groups, fig(paste0("null_vs_filtered_", level)), plot_dpi,
                               title = paste0("Filtered beta (dashed) against the null, by ", level)),
        figure_note("filtered_by_group", level))
    add(paste0("Pairwise beta difference by ", level), fig(paste0("pairwise_difference_", level)),
        plot_pairwise_heatmap(align, fig(paste0("pairwise_difference_", level)), plot_dpi,
                              paste0("Pairwise beta difference by ", level)),
        figure_note("pairwise", level))
  }

  add("Filtered vs null beta (all pipelines)", fig("effect_total"),
      plot_effect_scatter(alignment_results[["total"]], fig("effect_total"), plot_dpi),
      figure_note("effect"))

  if (length(kept) == 0) {
    message("  no figure could be drawn; writing the tables only")
  }
  write_mqc_html(file.path(dirname(base), paste0(basename(base), "_diversity_mqc.html")),
                 base, plan, alignment_results, kept, correction)
  invisible(kept)
}

## ===========================================================================
## main
## ===========================================================================

## --name value for strings, a bare --name for flags that default to FALSE. The flags are
## listed, so that `<--no-plots> <a shard path>` does not read the path as the flag's value.
BOOLEAN_FLAGS <- c("plots", "no-plots")

args <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  out <- list(); positional <- character(0)
  i <- 1
  while (i <= length(a)) {
    if (grepl("^--", a[i])) {
      k <- sub("^--", "", a[i])
      if (k %in% BOOLEAN_FLAGS) { out[[k]] <- TRUE; i <- i + 1 }
      else if (i < length(a) && !grepl("^--", a[i + 1])) { out[[k]] <- a[i + 1]; i <- i + 2 }
      else { out[[k]] <- TRUE; i <- i + 1 }
    } else { positional <- c(positional, a[i]); i <- i + 1 }
  }
  out$shards <- positional
  out
}

main <- function() {
  opt <- args()
  for (required in c("plan", "out"))
    if (is.null(opt[[required]])) stop("Missing --", required, call. = FALSE)
  if (length(opt$shards) == 0) stop("Give the shard .rds files as trailing arguments", call. = FALSE)

  plan <- readRDS(opt$plan)
  correction <- if (is.null(opt$correction)) "minP" else opt$correction
  focal <- if (is.null(opt[["focal-pipeline"]]) || !nzchar(opt[["focal-pipeline"]])) NULL else opt[["focal-pipeline"]]
  plots <- !isTRUE(opt[["no-plots"]])
  dpi <- if (is.null(opt[["plot-dpi"]])) 150 else as.integer(opt[["plot-dpi"]])
  write_report(plan, assemble_null(lapply(opt$shards, readRDS), plan), opt$out, focal, correction,
               plots = plots, plot_dir = if (is.null(opt[["plot-dir"]])) "plots" else opt[["plot-dir"]],
               plot_dpi = dpi)
  invisible(NULL)
}

if (sys.nframe() == 0L) main()
