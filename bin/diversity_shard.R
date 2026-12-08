#!/usr/bin/env Rscript
## diversity_shard.R -- null Hill numbers for a range of variant sets, every sample set.
## One task per range; the ranges together cover 1..numVariantSets.
##
## Writes one .rds: a data.table with component, group, site1, site2, the Hill columns,
## variant_set_id and sample_set_id. The report step binds the shards and rebuilds the
## named lists the tests read.
##
## Ported from compareDiversity R/steps.R::run_shard and R/hill_calculations.R. Same
## values as the analysis' own shard step, for the same plan and the same prepared null.
##
## Usage:
##   diversity_shard.R --plan set1.plan.rds --null all_samples.null.rds \
##       --shard 1 --of 10 --out set1.shard_1.rds [--q2 all_samples.q2.rds] [--num-cores 6]
##
## --plan, --shard, --of and --out are required. --shard/--of split the plan's variant sets
## into --of equally sized ranges and this task draws range --shard; the split reads
## numVariantSets off the plan, so a task needs no second copy of that number. --null is
## read unless the plan uses --fast-q2 without downsampling, and --q2 is required then.
## --num-cores splits the range over forked workers; each variant set carries its own seed,
## so the result does not depend on it.

## saveRDS format v3 records the session charset in the file, so the same values written
## under a C locale (US-ASCII) and a UTF-8 one differ in nearly every byte and hash
## differently. Pin the charset before any string is read or written; a UTF-8 name keeps
## non-ASCII sample names intact. Last, keep the original locale if no UTF-8 one exists.
for (loc in c("C.UTF-8", "C.utf8")) {
  if (!is.na(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
}

suppressPackageStartupMessages(library(data.table))

## Hill numbers are ratios of sums of doubles, so their last bits follow the BLAS and the
## long-double width: a macOS arm64 build and an x86_64 Linux one differ in the ULP, which
## made the shard rds and the report hash differently on identical input. Rounding is the
## only lever, and the precision has to be loose enough to absorb the drift: measured on a
## real shard with ULP noise injected, 14 digits still changed the report hash at 1 ULP,
## 11 digits up to 4 ULP, and 10 digits held at every level tried up to 64 ULP.
## 10 digits costs at most 1e-5 SD (relative 5e-10) while the reported effect (the TD_beta
## gap between filtered and null mean) is 3.9e-4, so it stays 8e5 times above the error.
## Keep in sync with round_doubles() and DIGITS in diversity_plan.R and diversity_report.R.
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

HILL_COLS <- c("TD_gamma", "TD_alpha", "TD_beta", "local_similarity", "region_similarity")

## ===========================================================================
## Hill numbers -- R/hill_calculations.R
## ===========================================================================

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

## ===========================================================================
## Random-number streams -- R/steps.R
## ===========================================================================

## L'Ecuyer stream of sample set s (its first sub-stream draws the patients)
set_stream <- function(seed, s) {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  st <- .Random.seed
  for (i in seq_len(s - 1)) st <- parallel::nextRNGStream(st)
  st
}

## Sub-streams 1..max(vs) of the shared null stream
variant_set_seeds <- function(stream, vs) {
  out <- vector("list", max(vs)); ss <- stream
  for (v in seq_len(max(vs))) { ss <- parallel::nextRNGSubStream(ss); out[[v]] <- ss }
  out
}

## ===========================================================================
## Block null -- R/hill_calculations.R
## ===========================================================================

## Contiguous blocks of the filtered variants along the null's (sorted) variant order
filtered_block_lengths <- function(idx, variant_chr) {
  idx <- sort(unique(idx))
  if (length(idx) == 0) return(integer(0))
  brk <- c(TRUE, diff(idx) != 1 | variant_chr[idx[-1]] != variant_chr[idx[-length(idx)]])
  tabulate(cumsum(brk))
}

## Random, non-overlapping placement of blocks (lengths `lens`) within `n` ordered
## variants, each block on a single chromosome (`chr`: chromosome code of each of the n
## variants, integer for speed). Returns positions 1..n.
## Blocks are placed in tiers of similar length (powers of two), largest first, so small
## blocks cannot fragment the space a large one needs. Within a tier all unplaced blocks
## get a random start at once; blocks that cross a chromosome boundary, overlap an already
## placed block or overlap another block of the same round (the later one by start) are
## drawn again. Vectorised and independent of n per round, so fast for the ~10^5 small
## blocks of a genome-wide filter as well as for one large region.
sample_blocks <- function(lens, n, chr, max_rounds = 1000L) {
  if (sum(lens) > n) stop("The filtered blocks need more variants than the null has")
  start <- integer(length(lens))
  ps <- integer(0); pe <- integer(0)          # placed intervals, sorted by start
  tier <- floor(log2(lens))
  for (t in sort(unique(tier), decreasing = TRUE)) {
    todo <- which(tier == t)
    for (round in seq_len(max_rounds + 1L)) {
      if (round > max_rounds) stop("Could not place all filtered blocks without overlap; they are too large relative to the null")
      L <- lens[todo]
      s <- as.integer(floor(runif(length(todo)) * (n - L + 1))) + 1L
      e <- s + L - 1L
      j <- findInterval(e, ps)                    # last placed block starting at or before e
      hit <- j > 0 & pe[pmax(j, 1L)] >= s
      o <- order(s); prev_end <- c(0L, cummax(e[o])[-length(o)])
      clash <- logical(length(todo)); clash[o] <- s[o] <= prev_end
      ok <- chr[s] == chr[e] & !hit & !clash
      start[todo[ok]] <- s[ok]
      ps <- c(ps, s[ok]); pe <- c(pe, e[ok]); k <- order(ps); ps <- ps[k]; pe <- pe[k]
      todo <- todo[!ok]
      if (length(todo) == 0) break
    }
  }
  sequence(lens, from = start)
}

## ===========================================================================
## One null replicate -- R/hill_calculations.R
## ===========================================================================

## Hill numbers for one null replicate (rows of nd$M, pipeline columns `cols`): one
## data.table with columns component, group, site1, site2 (NA unless pairwise) and HILL_COLS
null_replicate <- function(rows, nd, cols, q, evaluateSuperPopulation, byVariantPop, byVariantSuperPop) {
  X <- nd$M[rows, cols, drop = FALSE]
  pr <- combn(ncol(X), 2)
  out <- list()
  add <- function(base, group, x) {         # whole-set and all-pairs values from one P
    if (nrow(x) == 0) return()
    P <- rel_abund(x); cs <- col_stat(P, q)
    out[[length(out) + 1L]] <<- list(base = base, group = group,
      tot = hill_set(P, cs, seq_len(ncol(P)), q),
      pw = vapply(seq_len(ncol(pr)), function(i) hill_set(P, cs, pr[, i], q), numeric(5)))
  }
  add("TotalData", "Overall", X)
  rv <- nd$row_var[rows]
  rs <- as.integer(nd$row_sample[rows])
  strata <- list(list(f = nd$sample_pop, name = "Population", plain = TRUE, byvar = byVariantPop))
  if (evaluateSuperPopulation || byVariantSuperPop) {
    strata[[2]] <- list(f = nd$sample_super, name = "SuperPopulation", plain = evaluateSuperPopulation,
                        byvar = byVariantSuperPop)
  }
  for (st in strata) {
    idx <- split(seq_along(rows), st$f[rs], drop = TRUE)
    for (g in names(idx)) {
      Xg <- X[idx[[g]], , drop = FALSE]
      if (st$plain) add(paste0("SplitBy", st$name), g, Xg)
      if (st$byvar) add(paste0("SplitBy", st$name, "ByVariant"), g, rowsum(Xg, rv[idx[[g]]], reorder = FALSE))
    }
  }
  comp <- vapply(out, `[[`, "", "base"); grp <- vapply(out, `[[`, "", "group")
  tot <- do.call(rbind, lapply(out, `[[`, "tot")); colnames(tot) <- HILL_COLS
  pw <- t(do.call(cbind, lapply(out, `[[`, "pw"))); colnames(pw) <- HILL_COLS
  sn <- colnames(X); np <- ncol(pr)
  rbind(data.table(component = comp, group = grp, site1 = NA_character_, site2 = NA_character_, tot),
        data.table(component = paste0("Pairwise", rep(comp, each = np)), group = rep(grp, each = np),
                   site1 = rep(sn[pr[1, ]], length(out)), site2 = rep(sn[pr[2, ]], length(out)), pw))
}

## ===========================================================================
## fastQ2: the null from pattern counts (q = 2 only) -- R/hill_calculations.R
## At q = 2 every value depends on the calls x only through T_j = sum_r x_rj (per pipeline)
## and S_jk = sum_r x_rj x_rk (per pair of pipelines, j = k included), r over the rows used:
## with p_rj = x_rj / T_j, sum_r p_rj^2 = S_jj / T_j^2 and, for pipelines C (N of them),
## sum_r pbar_r^2 = sum_{j,k in C} S_jk / (T_j T_k) / N^2. A row is one of few call patterns
## (3^k for calls 0/1/2 and k pipelines), so each row is stored as one integer code
## (population, pattern), and a draw counts the codes of its rows: T and S of every
## population are those counts times a small per-pattern table. Same values as from the
## rows (up to rounding), with one integer per row instead of the call matrix.
## ===========================================================================

## Pattern codes of the prepared null's rows (same order). The whole cohort only: a
## downsampled sample set would need its own codes, and the plan's shard falls back to the
## rows for that case.
q2_records <- function(nd) {
  pipes <- colnames(nd$M); k <- length(pipes)
  rows <- seq_len(nrow(nd$M))
  base <- max(nd$M) + 1L; npat <- as.integer(base^k); npop <- nlevels(nd$sample_pop)
  if (as.numeric(npat) * npop > 1e8) stop("Too many call patterns for --fastQ2 (calls up to ", base - 1L, ", ", k, " pipelines)")
  pop <- as.integer(nd$sample_pop)[as.integer(nd$row_sample[rows])]
  code <- (pop - 1L) * npat + 1L
  for (j in seq_len(k)) code <- code + nd$M[rows, j] * as.integer(base^(j - 1))
  ## within each variant, rows ordered by superpopulation, then population: each (variant,
  ## group) is then one run of rows, for the by-variant sums
  pops <- levels(nd$sample_pop)
  pop_super <- nd$samples$super_population_code[match(pops, nd$samples$population_code)]
  code <- code[order(nd$row_var[rows], match(pop_super, sort(unique(pop_super)))[pop], code, method = "radix")]
  rm(pop)
  nv <- length(nd$var_len)
  var_len <- nd$var_len
  pats <- as.matrix(expand.grid(rep(list(0:(base - 1L)), k)))   # row p = pattern code p (first pipeline fastest)
  colnames(pats) <- pipes
  list(code = code, var_len = var_len, var_start = cumsum(c(1L, var_len[-nv])), variant_chr = nd$variant_chr,
       pats = pats, npat = npat, pops = pops, pop_super = pop_super)
}

## Per-pattern table for the pipelines `cols`: row count, calls (T) and call products (S)
q2_index <- function(q2, cols) {
  k <- length(cols); u <- which(upper.tri(diag(k), diag = TRUE), arr.ind = TRUE)
  if (!all(cols %in% colnames(q2$pats))) stop("Pipelines missing from the fastQ2 null")
  P <- q2$pats[, cols, drop = FALSE] + 0
  list(P = P, F = cbind(1, P, P[, u[, 1], drop = FALSE] * P[, u[, 2], drop = FALSE]),
       t = 1L + seq_len(k), s = 1L + k + seq_len(nrow(u)), u = u, k = k)
}

## Hill values at q = 2 for pipelines C from totals Tv and the (symmetric) product sums S
hill_q2 <- function(Tv, S, C) {
  N <- length(C); t <- Tv[C]
  hill_from(N^2 / sum(S[C, C] / outer(t, t)), N / sum(diag(S)[C] / t^2), N, 2)
}

## One null replicate from the drawn variants `pick` (same output as null_replicate)
null_replicate_q2 <- function(pick, q2, ix, cols, evaluateSuperPopulation, byVariantPop, byVariantSuperPop) {
  len <- q2$var_len[pick]
  code <- q2$code[sequence(len, from = q2$var_start[pick])]
  npop <- length(q2$pops)
  cnt <- matrix(tabulate(code, q2$npat * npop), q2$npat)       # pattern x population
  gp <- which(colSums(cnt) > 0)                                 # populations present in the draw
  G <- crossprod(cnt[, gp, drop = FALSE], ix$F)
  k <- ix$k; pr <- combn(k, 2); u <- ix$u
  sym <- function(v) { S <- matrix(0, k, k); S[u] <- v; S[u[, 2:1, drop = FALSE]] <- v; S }
  out <- list()
  add <- function(base, group, Tv, S) {
    out[[length(out) + 1L]] <<- list(base = base, group = group, tot = hill_q2(Tv, S, seq_len(k)),
      pw = vapply(seq_len(ncol(pr)), function(i) hill_q2(Tv, S, pr[, i]), numeric(5)))
  }
  add("TotalData", "Overall", colSums(G)[ix$t], sym(colSums(G)[ix$s]))
  pop <- (code - 1L) %/% q2$npat + 1L
  if (byVariantPop || byVariantSuperPop) {
    ## each drawn variant's rows are contiguous and sorted by superpopulation, then population
    ## (q2_records), so its call totals in a group are differences of cumulative sums at the
    ## ends of the runs of equal (variant, group)
    C <- apply(ix$P[(code - 1L) %% q2$npat + 1L, , drop = FALSE], 2, cumsum)
    if (!is.matrix(C)) C <- matrix(C, nrow = 1)
    rv <- rep.int(seq_along(pick), len)                         # drawn variant of each row
    n <- length(rv)
    bv <- function(g) {
      ends <- which(c(rv[-1] != rv[-n] | g[-1] != g[-n], TRUE))
      A <- C[ends, , drop = FALSE] - rbind(0, C[ends[-length(ends)], , drop = FALSE])
      rowsum(A[, u[, 1], drop = FALSE] * A[, u[, 2], drop = FALSE], g[ends])
    }
  }
  if (byVariantPop) BV <- bv(pop)
  for (i in seq_along(gp)) {
    add("SplitByPopulation", q2$pops[gp[i]], G[i, ix$t], sym(G[i, ix$s]))
    if (byVariantPop) add("SplitByPopulationByVariant", q2$pops[gp[i]], G[i, ix$t], sym(BV[i, ]))
  }
  if (evaluateSuperPopulation || byVariantSuperPop) {
    sup <- factor(q2$pop_super)                                 # superpopulation code per population
    GS <- rowsum(G, as.integer(sup)[gp])
    if (byVariantSuperPop) BVS <- bv(as.integer(sup)[pop])
    for (i in seq_len(nrow(GS))) {
      g <- levels(sup)[as.integer(rownames(GS))[i]]
      if (evaluateSuperPopulation) add("SplitBySuperPopulation", g, GS[i, ix$t], sym(GS[i, ix$s]))
      if (byVariantSuperPop) add("SplitBySuperPopulationByVariant", g, GS[i, ix$t], sym(BVS[i, ]))
    }
  }
  comp <- vapply(out, `[[`, "", "base"); grp <- vapply(out, `[[`, "", "group")
  tot <- do.call(rbind, lapply(out, `[[`, "tot")); colnames(tot) <- HILL_COLS
  pw <- t(do.call(cbind, lapply(out, `[[`, "pw"))); colnames(pw) <- HILL_COLS
  np <- ncol(pr)
  rbind(data.table(component = comp, group = grp, site1 = NA_character_, site2 = NA_character_, tot),
        data.table(component = paste0("Pairwise", rep(comp, each = np)), group = rep(grp, each = np),
                   site1 = rep(cols[pr[1, ]], length(out)), site2 = rep(cols[pr[2, ]], length(out)), pw))
}

## ===========================================================================
## Shard -- R/steps.R::run_shard
## ===========================================================================

## Null Hill values for variant sets vs, every sample set of the plan.
## Every sample set draws from the same cohort-wide variant list with the same sub-streams
## and keeps only its own patients' rows, so draw v picks the same variants in every set.
## The variant sets are split over `numCores` forked workers; each set carries its own
## seed, so the result does not depend on numCores.
run_shard <- function(nd, plan, vs, q2 = NULL, numCores = 1L) {
  st <- plan$settings
  if (max(vs) > st$numVariantSets) stop("Variant sets outside the plan")
  avail <- which((if (is.null(nd)) q2 else nd)$var_len > 0)
  if (isTRUE(st$fastQ2) && is.null(q2))
    stop("The plan uses --fast-q2 but no --q2 was given", call. = FALSE)
  if (isTRUE(st$fastQ2) && !is.null(plan$sample_sets) && is.null(nd))
    stop("--fast-q2 with downsampling needs the --null rows", call. = FALSE)
  if (st$nullBlocks) {
    fidx <- match(unique(plan$filtered_var), avail)
    if (anyNA(fidx))
      stop(sum(is.na(fidx)), " filtered variant(s) are not in the null; --null-blocks needs all of them",
           call. = FALSE)
    lens <- filtered_block_lengths(fidx, nd$variant_chr[avail])
    n_to_sample <- sum(lens)
    message(sprintf("%d filtered variants in %d contiguous blocks (largest %d)",
                    n_to_sample, length(lens), max(lens)))
  } else {
    n_to_sample <- uniqueN(plan$filtered_data$variant_called)
  }
  if (n_to_sample == 0) stop("No filtered variants (present in the null)")
  if (n_to_sample > length(avail))
    stop(sprintf("%d filtered variants but only %d null variants", n_to_sample, length(avail)))

  ## chromosome codes for sample_blocks, once per shard
  avail_chr <- as.integer(factor((if (is.null(nd)) q2 else nd)$variant_chr[avail]))
  cols <- plan$pipelines
  seeds <- variant_set_seeds(set_stream(st$seed, 1L), vs)
  chunks <- if (numCores <= 1L || length(vs) == 1L) list(vs) else
    split(vs, cut(seq_along(vs), min(numCores, length(vs)), labels = FALSE))
  t0 <- Sys.time()
  out <- list()
  for (s in seq_len(max(1L, length(plan$sample_sets)))) {
    samples <- if (is.null(plan$sample_sets)) NULL else plan$sample_sets[[s]]
    keep <- if (is.null(samples)) NULL else nd$row_sample %in% samples
    ## The pattern codes are the whole cohort's, so they only serve a plan without
    ## downsampled sample sets; a downsampled set keeps the rows.
    ix <- if (isTRUE(st$fastQ2) && is.null(keep)) q2_index(q2, cols) else NULL
    nds <- if (is.null(ix)) nd else NULL
    draw <- function(v) {
      assign(".Random.seed", seeds[[v]], envir = .GlobalEnv)
      pick <- if (st$nullBlocks) avail[sample_blocks(lens, length(avail), avail_chr)] else
        avail[sample.int(length(avail), n_to_sample)]
      r <- if (!is.null(ix)) {
        null_replicate_q2(pick, q2, ix, cols, st$evaluateSuperPopulation, st$byVariantPop, st$byVariantSuperPop)
      } else {
        rows <- sequence(nds$var_len[pick], from = nds$var_start[pick])
        if (!is.null(keep)) rows <- rows[keep[rows]]
        null_replicate(rows, nds, cols, st$qHillNumber, st$evaluateSuperPopulation, st$byVariantPop, st$byVariantSuperPop)
      }
      r$variant_set_id <- v
      r
    }
    parts <- if (length(chunks) == 1L || .Platform$OS.type == "windows") {
      lapply(chunks, function(vv) rbindlist(lapply(vv, draw)))
    } else {
      parallel::mclapply(chunks, function(vv) rbindlist(lapply(vv, draw)), mc.cores = length(chunks))
    }
    part <- rbindlist(parts)
    part$sample_set_id <- s
    out[[length(out) + 1L]] <- part
    message(sprintf("Sample set %d: variant sets %d-%d (%d variants each)", s, min(vs), max(vs), n_to_sample))
  }
  res <- rbindlist(out)
  message(sprintf("Done in %.1f s", as.numeric(Sys.time() - t0, units = "secs")))
  res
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

## Range of variant sets that shard k of n covers, over 1..V. Wider ranges come first when
## V does not divide by n, so no task gets an empty range before another gets a large one.
shard_range <- function(k, n, V) {
  size <- (V + n - 1) %/% n
  from <- (k - 1L) * size + 1L
  c(from, min(k * size, V))
}

main <- function() {
  opt <- args()
  for (required in c("plan", "shard", "of", "out"))
    if (is.null(opt[[required]])) stop("Missing --", required, call. = FALSE)
  plan <- readRDS(opt$plan)
  V <- as.integer(plan$settings$numVariantSets)
  k <- as.integer(opt$shard); n <- as.integer(opt$of)
  if (is.na(k) || is.na(n) || n < 1L || k < 1L || k > n)
    stop("Need 1 <= --shard <= --of", call. = FALSE)
  rng <- shard_range(k, n, V)
  from <- rng[1]; to <- rng[2]
  if (from > V) {
    ## More shards than variant sets: hand the report an empty table with the columns it
    ## binds, so an over-split run still completes.
    message(sprintf("Shard %d of %d is empty (the plan has %d variant set(s))", k, n, V))
    saveRDS(data.table(component = character(), group = character(), site1 = character(),
                       site2 = character(),
                       TD_gamma = numeric(), TD_alpha = numeric(), TD_beta = numeric(),
                       local_similarity = numeric(), region_similarity = numeric(),
                       variant_set_id = integer(), sample_set_id = integer()), opt$out)
    return(invisible(NULL))
  }

  ## The rows are only read when they are needed: --fast-q2 without downsampling runs on
  ## the pattern codes alone, which is the point of the flag.
  needs_rows <- !isTRUE(plan$settings$fastQ2) || !is.null(plan$sample_sets)
  if (needs_rows && is.null(opt$null)) stop("Missing --null (needed by this plan)", call. = FALSE)
  nd <- if (needs_rows) readRDS(opt$null) else NULL
  q2 <- if (is.null(opt[["q2"]])) NULL else readRDS(opt[["q2"]])
  if (isTRUE(plan$settings$fastQ2) && is.null(plan$sample_sets) && is.null(q2))
    stop("The plan uses --fast-q2; give --q2", call. = FALSE)

  ncores <- if (is.null(opt[["num-cores"]])) 1L else as.integer(opt[["num-cores"]])
  res <- run_shard(nd, plan, seq(from, to), q2, ncores)
  ## Normalise here, not in the report: the shards are what gets compared between machines,
  ## and rounding at the end keeps the stored shard and the final table identical.
  saveRDS(round_doubles(res), opt$out)
  message(sprintf("%d row(s) for variant sets %d-%d -> %s", nrow(res), from, to, opt$out))
  invisible(NULL)
}

if (sys.nframe() == 0L) main()
