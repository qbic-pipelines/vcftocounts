#!/usr/bin/env Rscript
## plan.R -- settings, sample sets, filtered Hill numbers and the filtered variants'
## positions in the prepared null, for one filtered set. One plan per filtered set.
##
## Writes one .rds: list(settings, pipelines, filtered_data, filtered_var, sample_sets,
## FilteredHillValues, pop_desc, super_desc, null_info). Every later step reads it.
##
## Both inputs are counts2rds output: variants.rds and info.rds from --status full,
## filtered.rds from --status filtered. No VCF is read here.
##
## Ported from compareDiversity R/steps.R::make_plan, R/hill_calculations.R and
## R/data_io.R. Same values as running the analysis' own plan step.
##
## Usage:
##   diversity_plan.R --variants all_samples.variants.rds --info all_samples.info.rds \
##       --filtered all_samples_filtered.filtered.rds --out set1.plan.rds
##
## --variants, --info, --filtered and --out are required. Everything else defaults:
##   --seed 1234  --num-sample-sets 1  --num-variant-sets 10000  --q 2
##   --alternative two.sided|greater|less
##   --evaluate-population  --evaluate-superpopulation  --down-sample-by-pop
##   --down-sample-by-superpop  --fast-q2  --null-blocks
##   -e/--exclude-callers 'A,B'   -s/--include-sex

## saveRDS format v3 records the session charset in the file, so the same plan written
## under a C locale (US-ASCII) and a UTF-8 one hashes differently. Pin the charset before
## any string is read or written; a UTF-8 name keeps non-ASCII names intact. Last, keep
## the original locale if no UTF-8 one exists.
for (loc in c("C.UTF-8", "C.utf8")) {
  if (!is.na(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
}

suppressPackageStartupMessages(library(data.table))

## ===========================================================================
## Helpers -- R/utils.R, R/hill_calculations.R
## ===========================================================================

HILL_COLS <- c("TD_gamma", "TD_alpha", "TD_beta", "local_similarity", "region_similarity")

## Columns that are not pipelines. A stray character column would become a caller.
get_metadata_cols <- function() {
  c("sample_name", "variant_called", "population_code", "super_population_code")
}

sanitize_counts <- function(mat) {
  if (is.null(mat)) return(mat)
  m <- as.matrix(mat)
  storage.mode(m) <- "numeric"
  m[(is.na(m)) | (m < 0)] <- 0
  m
}

pipeline_matrix <- function(df) {
  sanitize_counts(as.matrix(df[, setdiff(colnames(df), get_metadata_cols()), drop = FALSE]))
}


rel_abund <- function(x) x * rep(1 / colSums(x), each = nrow(x))

col_stat <- function(P, q) {
  if (q == 0) colSums(P > 0) else if (q == 1) -colSums(P * log(P + (P == 0))) else colSums(P^q)
}

hill_from <- function(gamma, alpha, N, q) {
  beta <- gamma / alpha
  if (q == 1) {
    local <- region <- (log(N) - log(gamma) + log(alpha)) / log(N)
  } else {
    local <- (N^(1 - q) - beta^(1 - q)) / (N^(1 - q) - 1)
    region <- ((1 / beta)^(1 - q) - (1 / N)^(1 - q)) / (1 - (1 / N)^(1 - q))
  }
  c(gamma, alpha, beta, local, region)
}

hill_set <- function(P, cs, cols, q) {
  N <- length(cols)
  pbar <- if (N == 2) (P[, cols[1]] + P[, cols[2]]) / 2 else rowMeans(P[, cols, drop = FALSE])
  if (q == 0) {
    gamma <- sum(pbar > 0); alpha <- mean(cs[cols])
  } else if (q == 1) {
    gamma <- exp(-sum(pbar * log(pbar + (pbar == 0)))); alpha <- exp(mean(cs[cols]))
  } else {
    gamma <- sum(pbar^q)^(1 / (1 - q)); alpha <- (sum(cs[cols]) / N^q)^(1 / (1 - q)) / N
  }
  hill_from(gamma, alpha, N, q)
}

hill_parti <- function(x, q) {
  P <- rel_abund(x)
  h <- hill_set(P, col_stat(P, q), seq_len(ncol(P)), q)
  data.frame(q = q, TD_gamma = h[1], TD_alpha = h[2], TD_beta = h[3], M_homog = 1 / h[3],
             local_similarity = h[4], region_similarity = h[5])
}

hill_parti_pairwise <- function(x, q) {
  if (ncol(x) < 2L) return(NULL)   # no pair to compare, one caller gives no pairwise value
  P <- rel_abund(x); cs <- col_stat(P, q)
  pr <- combn(ncol(P), 2)
  h <- t(vapply(seq_len(ncol(pr)), function(i) hill_set(P, cs, pr[, i], q), numeric(5)))
  colnames(h) <- HILL_COLS
  data.frame(q = q, site1 = colnames(x)[pr[1, ]], site2 = colnames(x)[pr[2, ]], h)
}

hill_on <- function(x, q, pairwise) {
  ## A group can end up with no row and no caller (every sample of it dropped), and
  ## nrow(NULL) is NULL, not 0, so both cases have to return early.
  if (is.null(x) || nrow(x) == 0 || ncol(x) == 0) return(NULL)
  if (pairwise) hill_parti_pairwise(x, q) else hill_parti(x, q)
}

## ===========================================================================
## Filtered Hill numbers -- R/hill_calculations.R::calculate_filtered_hill
## ===========================================================================

calculate_filtered_hill <- function(filtered_data, qHillNumber, evaluateSuperPopulation,
                                    chunk_sample_sets = NULL,
                                    byVariantPop = FALSE, byVariantSuperPop = FALSE) {
  sets <- if (length(chunk_sample_sets) > 0) chunk_sample_sets else list(NULL)

  over_sets <- function(df, pairwise, byvariant = FALSE) {
    out <- rbindlist(lapply(seq_along(sets), function(s) {
      d <- if (is.null(sets[[s]])) df else df[df$sample_name %in% sets[[s]], , drop = FALSE]
      x <- pipeline_matrix(d)
      if (byvariant) x <- rowsum(x, d$variant_called, reorder = FALSE)   # sum over patients
      r <- hill_on(x, qHillNumber, pairwise)
      if (!is.null(r)) r$sample_set_id <- s
      r
    }))
    if (is.null(out) || nrow(out) == 0) NULL else as.data.frame(out)
  }
  by_group <- function(col, pairwise, byvariant = FALSE) {
    sp <- split(filtered_data, filtered_data[[col]])
    res <- lapply(sp, over_sets, pairwise = pairwise, byvariant = byvariant)
    res[!vapply(res, is.null, logical(1))]
  }

  out <- list(
    TotalData = over_sets(filtered_data, FALSE),
    PairwiseTotalData = over_sets(filtered_data, TRUE),
    SplitByPopulation = by_group("population_code", FALSE),
    PairwiseSplitByPopulation = by_group("population_code", TRUE)
  )
  if (evaluateSuperPopulation) {
    out$SplitBySuperPopulation <- by_group("super_population_code", FALSE)
    out$PairwiseSplitBySuperPopulation <- by_group("super_population_code", TRUE)
  }
  if (byVariantPop) {
    out$SplitByPopulationByVariant <- by_group("population_code", FALSE, TRUE)
    out$PairwiseSplitByPopulationByVariant <- by_group("population_code", TRUE, TRUE)
  }
  if (byVariantSuperPop) {
    out$SplitBySuperPopulationByVariant <- by_group("super_population_code", FALSE, TRUE)
    out$PairwiseSplitBySuperPopulationByVariant <- by_group("super_population_code", TRUE, TRUE)
  }
  out
}

## ===========================================================================
## Filtered set -- R/data_io.R::read_filtered, fed by counts2rds --status filtered
## ===========================================================================

## The tidied call table: sample_name, variant_called, one 0/1/2 column per caller and
## the two population columns. Nothing else is read into it, so no metadata join is needed.
read_filtered <- function(path) {
  filtered_data <- as.data.table(readRDS(path))
  pipelines <- setdiff(names(filtered_data), get_metadata_cols())
  if (anyDuplicated(filtered_data, by = c("sample_name", "variant_called")) > 0)
    filtered_data <- filtered_data[, lapply(.SD, max), by = .(sample_name, variant_called),
                                   .SDcols = pipelines]
  setDF(filtered_data)
  filtered_data
}

## ===========================================================================
## Plan -- R/steps.R::make_plan
## ===========================================================================

set_stream <- function(seed, s) {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  st <- .Random.seed
  for (i in seq_len(s - 1)) st <- parallel::nextRNGStream(st)
  st
}

make_plan <- function(filtered_data, variants, info, st) {
  if (st$downSampleByPop && st$downSampleBySuperPop)
    stop("Choose one of --down-sample-by-pop and --down-sample-by-superpop", call. = FALSE)
  downsample <- st$downSampleByPop || st$downSampleBySuperPop
  st$fastQ2 <- isTRUE(st$fastQ2)
  if (st$fastQ2 && st$qHillNumber != 2) stop("--fast-q2 needs --q-hill-number=2", call. = FALSE)
  if (!downsample && st$numSampleSets > 1) {
    warning("Downsampling is disabled but numSampleSets > 1; using 1", call. = FALSE)
    st$numSampleSets <- 1
  }
  ## Downsampling at a level implies evaluating that level.
  st$evaluatePopulation <- st$evaluatePopulation || st$downSampleByPop
  st$evaluateSuperPopulation <- st$evaluateSuperPopulation || st$downSampleBySuperPop

  ## Sorted, so results do not depend on the input column order.
  pipelines <- sort(setdiff(colnames(filtered_data), get_metadata_cols()))
  filtered_data <- filtered_data[, c(intersect(get_metadata_cols(), colnames(filtered_data)), pipelines)]
  missing <- setdiff(pipelines, info$pipelines)
  if (length(missing) > 0)
    stop("Pipelines in the filtered set but not in the null: ", paste(missing, collapse = ", "), call. = FALSE)

  ## By-variant outputs sum calls over patients, so they need equal group sizes.
  equal_sizes <- function(d, col) length(unique(table(unique(d[, c("sample_name", col)])[[col]]))) == 1
  st$byVariantPop <- st$downSampleByPop || (st$evaluatePopulation &&
    equal_sizes(info$samples, "population_code") && equal_sizes(filtered_data, "population_code"))
  st$byVariantSuperPop <- st$downSampleBySuperPop || (st$evaluateSuperPopulation &&
    equal_sizes(info$samples, "super_population_code") && equal_sizes(filtered_data, "super_population_code"))
  message(sprintf("By-variant outputs: population=%s, superpopulation=%s",
                  st$byVariantPop, st$byVariantSuperPop))

  sample_sets <- NULL
  if (downsample) {
    grp <- if (st$downSampleByPop) info$samples$population_code else info$samples$super_population_code
    groups <- split(info$samples$sample_name, grp)
    min_size <- min(lengths(groups))
    message(sprintf("Downsampling to %d samples per %s (%d groups)", min_size,
                    if (st$downSampleByPop) "population" else "superpopulation", length(groups)))
    if (min_size < 5) warning("Smallest group has only ", min_size, " samples: ",
                              paste(names(groups)[lengths(groups) == min_size], collapse = ", "),
                              call. = FALSE)
    sample_sets <- lapply(seq_len(st$numSampleSets), function(s) {
      assign(".Random.seed", set_stream(st$seed, s), envir = .GlobalEnv)
      unlist(lapply(groups, function(g) g[sample.int(length(g), min_size)]), use.names = FALSE)
    })
  }

  filtered_var <- match(filtered_data$variant_called, variants$id)
  if (anyNA(filtered_var)) warning(uniqueN(filtered_data$variant_called[is.na(filtered_var)]),
                                  " filtered variants are not in the null", call. = FALSE)
  message("Calculating Hill numbers for the filtered data...")
  fh <- calculate_filtered_hill(filtered_data, st$qHillNumber, st$evaluateSuperPopulation, sample_sets,
                                byVariantPop = st$byVariantPop, byVariantSuperPop = st$byVariantSuperPop)
  fh$has_replicates <- !is.null(sample_sets)
  fh$num_replicates <- max(1, length(sample_sets))
  list(settings = st, pipelines = pipelines, filtered_data = filtered_data, filtered_var = filtered_var,
       sample_sets = sample_sets, FilteredHillValues = fh,
       pop_desc = info$pop_desc, super_desc = info$super_desc,
       null_info = info[c("nullCSV", "null_rows", "n_variants")])
}

## ===========================================================================
## main
## ===========================================================================

## --name value for strings, a bare --name for flags that default to FALSE.
args <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  out <- list()
  i <- 1
  while (i <= length(a)) {
    k <- sub("^--", "", a[i])
    if (i < length(a) && !grepl("^--", a[i + 1])) { out[[k]] <- a[i + 1]; i <- i + 2 }
    else { out[[k]] <- TRUE; i <- i + 1 }
  }
  out
}

#' Round every double to 10 significant digits, the same precision diversity_shard.R and
#' diversity_report.R use. Hill numbers are ratios of sums, so their last bits depend on
#' the BLAS and the build and differ between machines. 14 digits was not enough: injected
#' ULP drift still changed the result at 1 ULP there, while 10 digits held up to 64 ULP and
#' costs at most 1e-5 SD against effects that are 8e5 times larger. See the measurement in
#' diversity_shard.R.
DIGITS <- 10L

## The same helper is used by diversity_shard.R and diversity_report.R, so the value that
## reaches the shard, the plan and the final table is already normalised and the report
## does not re-round an already rounded number.
round_doubles <- function(x) {
  if (is.data.frame(x)) {          # before is.list(): a data.frame is a list too
    for (j in which(vapply(x, is.double, logical(1)))) x[[j]] <- signif(x[[j]], DIGITS)
    return(x)
  }
  if (is.double(x)) return(signif(x, DIGITS))
  if (is.list(x)) return(lapply(x, round_doubles))
  x
}

main <- function() {
  opt <- args()
  for (required in c("variants", "info", "filtered", "out"))
    if (is.null(opt[[required]])) stop("Missing --", required, call. = FALSE)
  num <- function(x, default) if (is.null(opt[[x]])) default else as.integer(opt[[x]])
  flag <- function(x) isTRUE(opt[[x]])

  st <- list(
    seed = num("seed", 1234L), numSampleSets = num("num-sample-sets", 1L),
    numVariantSets = num("num-variant-sets", 10000L), qHillNumber = num("q", 2L),
    nullBlocks = flag("null-blocks"),
    downSampleByPop = flag("down-sample-by-pop"),
    downSampleBySuperPop = flag("down-sample-by-superpop"),
    evaluatePopulation = flag("evaluate-population"),
    evaluateSuperPopulation = flag("evaluate-superpopulation"),
    fastQ2 = flag("fast-q2"),
    alternative = if (is.null(opt[["alternative"]])) "two.sided" else opt[["alternative"]]
  )

  if (!st$alternative %in% c("two.sided", "greater", "less"))
    stop("--alternative is one of two.sided, greater, less", call. = FALSE)

  info <- readRDS(opt$info)
  variants <- data.table::copy(readRDS(opt$variants))
  filtered_data <- read_filtered(opt$filtered)
  exclude <- if (is.null(opt[["exclude-callers"]])) character(0) else
    trimws(strsplit(opt[["exclude-callers"]], ",", fixed = TRUE)[[1]])
  if (length(exclude) > 0) filtered_data <- filtered_data[, setdiff(names(filtered_data), exclude), drop = FALSE]

  p <- make_plan(filtered_data, variants, info, st)
  ## Inputs are recorded as provenance only. Keep the basename, never the path: Nextflow
  ## stages the file into a per-run work dir, so a full path makes plan.rds md5 unstable.
  p$inputs <- c(filtered = basename(opt$filtered),
                excludeCallers = paste(exclude, collapse = ","), includeSex = flag("include-sex"),
                nullCSV = info$nullCSV)
  saveRDS(round_doubles(p), opt$out)
  ## Side car: the plan's scalars plus the filtered set's overall Hill numbers.
  base <- sub("\\.rds$", "", opt$out)
  tot <- p$FilteredHillValues$TotalData
  tab <- data.table(metric = c("null_variants", "null_rows", "filtered_variants", "filtered_in_null",
                               "samples", "pipelines", "num_sample_sets", "num_variant_sets", "q",
                               "null_blocks", "fast_q2"),
                    value = c(info$n_variants, info$null_rows,
                              uniqueN(p$filtered_data$variant_called), sum(!is.na(p$filtered_var)),
                              uniqueN(p$filtered_data$sample_name), paste(p$pipelines, collapse = "|"),
                              st$numSampleSets, st$numVariantSets, st$qHillNumber, st$nullBlocks,
                              st$fastQ2))
  if (!is.null(tot))
    tab <- rbind(tab, data.table(metric = names(tot)[3:ncol(tot)], value = unlist(tot[1, 3:ncol(tot)])))
  fwrite(tab, paste0(base, ".summary.csv"))
  message(sprintf("Plan: %d filtered variant(s), %d pipeline(s), %d sample set(s) x %d variant set(s) -> %s",
                  uniqueN(p$filtered_data$variant_called), length(p$pipelines),
                  st$numSampleSets, st$numVariantSets, opt$out))
  invisible(NULL)
}

if (sys.nframe() == 0L) main()
