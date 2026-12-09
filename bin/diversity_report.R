#!/usr/bin/env Rscript
## diversity_report.R -- combine the plan and its shards into the analysis results:
## closest-pipeline rankings, null pair contrasts, variance decomposition, CSVs and the
## .rds that holds the same objects.
##
## Ported from compareDiversity R/steps.R::{assemble_null, write_report},
## R/plotting.R::{stat_and_null, tail_pvalue, minp_adjust, compare_pairwise_to_null,
## rank_closest_pipelines} and R/variance_analysis.R. Same values as the analysis' own
## report step; plotting is not part of this script.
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
## <level> is total, by_population, by_superpopulation and the _byvariant variants.
##
## The summary CSV leaves out the run timestamp compareDiversity writes, so a rerun with
## the same inputs gives the same file.

## saveRDS format v3 records the session charset in the file, so the same results written
## under a C locale (US-ASCII) and a UTF-8 one hash differently. Pin the charset before
## any string is read or written; a UTF-8 name keeps non-ASCII names intact. Last, keep
## the original locale if no UTF-8 one exists.
for (loc in c("C.UTF-8", "C.utf8")) {
  if (!is.na(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
}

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

#' Closest-pipeline rankings, null pair contrasts, variance decomposition, .rds, summary
write_report <- function(plan, NullHillValues, outputfile, focalPipeline = NULL, correction = "minP") {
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
  FilteredHillValues <- round_doubles(FilteredHillValues)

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
  invisible(outputfile)
}

## ===========================================================================
## main
## ===========================================================================

## --name value for strings, a bare --name for flags that default to FALSE.
args <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  out <- list(); positional <- character(0)
  i <- 1
  while (i <= length(a)) {
    if (grepl("^--", a[i])) {
      k <- sub("^--", "", a[i])
      if (i < length(a) && !grepl("^--", a[i + 1])) { out[[k]] <- a[i + 1]; i <- i + 2 }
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
  write_report(plan, assemble_null(lapply(opt$shards, readRDS), plan), opt$out, focal, correction)
  invisible(NULL)
}

if (sys.nframe() == 0L) main()
