#!/usr/bin/env Rscript
# =============================================================================
# HiCRep reproducibility (SCC) between a ground-truth and a predicted Hi-C map,
# per chromosome.  Uses hicrep 1.11.0 (https://github.com/TaoYang-dev/hicrep).
#
#   1. read GT and prediction (.cool / .mcool  or  .hic) -> dense N x N matrix
#      per chromosome (N = chromosome length / resolution, same N for both)
#   2. SCC = stratum-adjusted correlation coefficient, same algorithm as
#      hicrep::get.scc (smoothing with hicrep::fast.mean.filter, ranks with
#      hicrep::vstran) -- see "Why not hicrep::get.scc directly" below
#   3. write one row per chromosome (scc, std, ...) to a CSV (--out)
#   4. write one row per chromosome x distance (stratum) to <out>_strata.csv:
#      the per-distance Pearson correlations (hicrep's "corr") and weights
#      ("wei") that the SCC is the weighted average of
#
# Usage
#   Rscript hicrep_scc.R --gt GT.hic --pred PRED.hic --res 10000 --h 5 \
#           --ubr 2000000 --out result.csv [options]
#
#   --gt, --pred    .hic, .cool or .mcool (format from the extension, or --format)
#   --res           resolution in bp (must exist in the file)
#   --h             smoothing neighbourhood size (hicrep h). Default 5.
#                   Use --h auto to estimate it with hicrep::htrain on --train_chrom
#   --lbr, --ubr    min / max interaction distance in bp (default 0 / 2000000).
#                   Do not go beyond what the model predicts (ChromaFold, C.Origami,
#                   GraChIP: 2 Mb; Epiphany: 1 Mb).
#   --chroms        comma separated, default chr1..chr22
#   --norm          .hic only: NONE (raw, default), KR, VC, VC_SQRT, SCALE
#   --balance       .cool only: use the balanced matrix (bins/weight); default raw count
#   --mask_to_pred  set GT to 0 where the prediction is 0/missing (compare only the
#                   region the model predicted). Default: off.
#   --save_mat DIR  also save the per-chromosome matrices as .rds (large!)
#   --use_hicrep_get_scc  call hicrep::get.scc itself (very slow at 10 kb)
#   --seed          random seed (vstran breaks ties at random). Default 1
#   --lib           extra R library folder that contains hicrep (optional)
#
# Why not hicrep::get.scc / cool2matrix / hic2mat directly
#   * get.scc builds every diagonal with c() in an R loop (quadratic); at 10 kb
#     one chromosome takes hours. hicrep_scc() below is the same computation,
#     vectorised: same diagonals, same zero filter, same vstran calls (same RNG
#     order -> identical result for the same seed), same weights and formulas.
#   * cool2matrix reads the whole pixel table, fills the matrix in an R loop,
#     picks the chromosome by number (chr1 -> 1st chrom) and cannot read .mcool.
#   * hic2mat/bed2mat size the matrix by the largest observed bin (GT and
#     prediction can get different sizes) and drop the bin at position 0.
#   The readers below size every matrix from the chromosome length, so GT and
#   prediction always have identical dimensions.
#
# Memory: dense matrices. chr1 at 10 kb = 24,896^2 doubles = ~5 GB per matrix;
# GT + pred + smoothed copies need ~25 GB. Ask for >= 64 GB at 10 kb.
# =============================================================================

# ---------------------------------------------------------------- arguments --
parse_args <- function(argv) {
  flags <- c("balance", "mask_to_pred", "use_hicrep_get_scc")
  out <- list(); i <- 1
  while (i <= length(argv)) {
    key <- sub("^--", "", argv[i])
    if (key %in% flags) { out[[key]] <- TRUE; i <- i + 1 }
    else {
      if (i == length(argv)) stop("missing value for --", key)
      out[[key]] <- argv[i + 1]; i <- i + 2
    }
  }
  out
}
a <- parse_args(commandArgs(trailingOnly = TRUE))
get_arg <- function(k, default = NULL) if (is.null(a[[k]])) default else a[[k]]

gt_file    <- get_arg("gt");   pred_file <- get_arg("pred"); out_csv <- get_arg("out")
if (is.null(gt_file) || is.null(pred_file) || is.null(out_csv) || is.null(a$res))
  stop("required: --gt --pred --res --out")
res        <- as.integer(get_arg("res"))
h_arg      <- get_arg("h", "5")
lbr        <- as.numeric(get_arg("lbr", "0"))
ubr        <- as.numeric(get_arg("ubr", "2000000"))
chroms     <- strsplit(get_arg("chroms", paste0("chr", 1:22, collapse = ",")), ",")[[1]]
norm       <- get_arg("norm", "NONE")
balance    <- isTRUE(a$balance)
mask_pred  <- isTRUE(a$mask_to_pred)
use_orig   <- isTRUE(a$use_hicrep_get_scc)
save_mat   <- get_arg("save_mat")
seed       <- as.integer(get_arg("seed", "1"))
train_chrom <- get_arg("train_chrom", "chr22")
lib_dir    <- get_arg("lib", "")

if (dir.exists(lib_dir)) .libPaths(c(lib_dir, .libPaths()))
suppressPackageStartupMessages(library(hicrep))

file_format <- function(f) {
  fmt <- get_arg("format")
  if (!is.null(fmt)) return(fmt)
  if (grepl("\\.hic$", f, ignore.case = TRUE)) return("hic")
  if (grepl("\\.m?cool$", f, ignore.case = TRUE)) return("cool")
  stop("cannot detect format of ", f, " (use --format hic|cool)")
}

# ---------------------------------------------------------------- readers ----
# Every reader returns a dense n x n symmetric matrix, n = ceiling(len / res),
# bin i (1-based) = [ (i-1)*res, i*res ).  NaN (unbalanceable bins) -> 0.

match_chrom <- function(chrom, available) {
  cand <- unique(c(chrom, sub("^chr", "", chrom), paste0("chr", sub("^chr", "", chrom))))
  hit <- cand[cand %in% available]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

fill_matrix <- function(n, i, j, v) {
  v[is.na(v)] <- 0
  m <- matrix(0, n, n)
  m[cbind(i, j)] <- v
  m[cbind(j, i)] <- v              # symmetric (cool/hic store the upper triangle)
  m
}

## .hic via strawr ------------------------------------------------------------
hic_info <- function(f) {
  if (!requireNamespace("strawr", quietly = TRUE)) stop("package strawr is needed for .hic")
  ch <- strawr::readHicChroms(f)
  rs <- strawr::readHicBpResolutions(f)
  if (!(res %in% rs)) stop(f, ": resolution ", res, " not available (", paste(rs, collapse = ","), ")")
  list(names = ch$name, lengths = setNames(ch$length, ch$name))
}

read_hic_chrom <- function(f, info, chrom) {
  nm <- match_chrom(chrom, info$names)
  if (is.na(nm)) stop(f, ": chromosome ", chrom, " not found")
  n <- ceiling(info$lengths[[nm]] / res)
  df <- tryCatch(strawr::straw(norm, f, nm, nm, "BP", res),
                 error = function(e) data.frame(x = numeric(0), y = numeric(0), counts = numeric(0)))
  i <- as.integer(df$x %/% res) + 1L
  j <- as.integer(df$y %/% res) + 1L
  ok <- i <= n & j <= n
  fill_matrix(n, i[ok], j[ok], df$counts[ok])
}

## .cool / .mcool via rhdf5 ---------------------------------------------------
cool_info <- function(f) {
  if (!requireNamespace("rhdf5", quietly = TRUE)) stop("package rhdf5 is needed for .cool")
  ls <- rhdf5::h5ls(f, recursive = 2)
  grp <- if (any(ls$group == "/resolutions")) paste0("/resolutions/", res) else "/"
  if (grp != "/" && !any(ls$group == "/resolutions" & ls$name == as.character(res)))
    stop(f, ": resolution ", res, " not in /resolutions")
  p <- function(x) if (grp == "/") paste0("/", x) else paste0(grp, "/", x)
  binsize <- rhdf5::h5readAttributes(f, if (grp == "/") "/" else grp)$`bin-size`
  if (!is.null(binsize) && as.integer(binsize) != res)
    stop(f, ": bin-size is ", binsize, ", not --res ", res)
  info <- list(
    f = f, p = p,
    names        = as.character(rhdf5::h5read(f, p("chroms/name"))),
    lengths      = as.numeric(rhdf5::h5read(f, p("chroms/length"))),
    chrom_offset = as.numeric(rhdf5::h5read(f, p("indexes/chrom_offset"))),
    bin1_offset  = as.numeric(rhdf5::h5read(f, p("indexes/bin1_offset")))
  )
  names(info$lengths) <- info$names
  rhdf5::h5closeAll()
  info
}

read_cool_chrom <- function(info, chrom) {
  nm <- match_chrom(chrom, info$names)
  if (is.na(nm)) stop(info$f, ": chromosome ", chrom, " not found")
  k  <- match(nm, info$names)
  lo <- info$chrom_offset[k]; hi <- info$chrom_offset[k + 1]    # bins [lo, hi), 0-based
  n  <- hi - lo
  plo <- info$bin1_offset[lo + 1]; phi <- info$bin1_offset[hi + 1]  # pixels [plo, phi)
  if (phi <= plo) return(matrix(0, n, n))
  idx <- list((plo + 1):phi)
  b1 <- as.numeric(rhdf5::h5read(info$f, info$p("pixels/bin1_id"), index = idx))
  b2 <- as.numeric(rhdf5::h5read(info$f, info$p("pixels/bin2_id"), index = idx))
  v  <- as.numeric(rhdf5::h5read(info$f, info$p("pixels/count"),   index = idx))
  keep <- b2 >= lo & b2 < hi                                      # intra-chromosomal only
  b1 <- b1[keep]; b2 <- b2[keep]; v <- v[keep]
  if (balance) {
    w <- as.numeric(rhdf5::h5read(info$f, info$p("bins/weight"), index = list((lo + 1):hi)))
    v <- v * w[b1 - lo + 1] * w[b2 - lo + 1]
  }
  rhdf5::h5closeAll()
  fill_matrix(n, b1 - lo + 1, b2 - lo + 1, v)
}

make_reader <- function(f) {
  fmt <- file_format(f)
  info <- if (fmt == "hic") hic_info(f) else cool_info(f)
  list(fmt = fmt,
       has = function(chrom) !is.na(match_chrom(chrom, info$names)),
       read = function(chrom) if (fmt == "hic") read_hic_chrom(f, info, chrom) else read_cool_chrom(info, chrom))
}

# ---------------------------------------------------------------- SCC --------
# Same computation as hicrep::get.scc(mat1, mat2, resol, h, lbr, ubr), vectorised.
hicrep_scc <- function(mat1, mat2, resol, h, lbr = 0, ubr = 5000000) {
  if (h == 0) { s1 <- mat1; s2 <- mat2 }
  else { s1 <- hicrep::fast.mean.filter(as.matrix(mat1), h)
         s2 <- hicrep::fast.mean.filter(as.matrix(mat2), h) }
  n  <- ncol(s1)
  lb <- floor(lbr / resol); ub <- min(floor(ubr / resol), n - 1)
  dists <- seq(lb, ub)
  corr0 <- wei0 <- rep(NA_real_, length(dists))
  npair0 <- integer(length(dists))
  for (k in seq_along(dists)) {
    d <- dists[k]
    ix <- cbind((1 + d):n, 1:(n - d))            # get.scc: smt[i + dist, i]
    f1 <- s1[ix]; f2 <- s2[ix]
    keep <- !(f1 == 0 & f2 == 0)
    ffd <- cbind(f1[keep], f2[keep])
    npair0[k] <- nrow(ffd)
    if (nrow(ffd) != 0) {
      nd <- hicrep::vstran(ffd)                  # called before the check, as in get.scc
      if (length(unique(ffd[, 1])) != 1 & length(unique(ffd[, 2])) != 1) {
        corr0[k] <- cor(ffd[, 1], ffd[, 2])
        wei0[k]  <- sqrt(var(nd[, 1]) * var(nd[, 2])) * nrow(ffd)
      }
    }
  }
  corr <- corr0[!is.na(corr0)]
  wei  <- wei0[!is.na(wei0)]
  scc  <- as.numeric(corr %*% wei / sum(wei))
  std  <- sqrt(sum(wei^2 * var(corr)) / (sum(wei))^2)
  strata <- data.frame(
    dist_bins = dists, dist_bp = dists * resol,
    n_pairs = npair0,                 # cells on this diagonal not 0 in both maps
    corr = corr0,                     # Pearson r of this diagonal (NA = not used)
    wei = wei0,                       # weight of this diagonal in the SCC
    wei_frac = wei0 / sum(wei))       # share of the SCC weight (sums to 1)
  list(corr = corr, wei = wei, scc = scc, std = std,
       n_strata = length(dists), n_strata_used = length(corr), strata = strata)
}

# ---------------------------------------------------------------- main -------
cat("GT  :", gt_file, "\nPRED:", pred_file, "\n")
cat("res =", res, " h =", h_arg, " lbr =", lbr, " ubr =", ubr,
    " norm(.hic) =", norm, " balance(.cool) =", balance, " mask_to_pred =", mask_pred, "\n")

gt_reader   <- make_reader(gt_file)
pred_reader <- make_reader(pred_file)
if (!is.null(save_mat)) dir.create(save_mat, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
strata_csv <- sub("(\\.csv)?$", "_strata.csv", out_csv)

load_pair <- function(chrom) {
  m_gt <- gt_reader$read(chrom); m_pr <- pred_reader$read(chrom)
  if (!all(dim(m_gt) == dim(m_pr)))
    stop(chrom, ": matrix sizes differ (GT ", nrow(m_gt), ", pred ", nrow(m_pr),
         ") - check both files use the same genome / chrom sizes")
  if (mask_pred) m_gt[m_pr == 0] <- 0
  list(gt = m_gt, pred = m_pr)
}

# smoothing parameter
if (h_arg == "auto") {
  cat("Estimating h with hicrep::htrain on", train_chrom, "...\n")
  set.seed(seed)
  pr <- load_pair(train_chrom)
  h <- hicrep::htrain(pr$gt, pr$pred, res, lbr, ubr, 0:10)
  rm(pr); invisible(gc())
  cat("htrain -> h =", h, "\n")
} else {
  h <- as.integer(h_arg)
}

rows <- list(); strata_rows <- list()
for (chrom in chroms) {
  if (!gt_reader$has(chrom) || !pred_reader$has(chrom)) {
    cat(chrom, ": not in both files, skipped\n"); next
  }
  t0 <- Sys.time()
  pr <- load_pair(chrom)
  if (!is.null(save_mat)) {
    saveRDS(pr$gt,   file.path(save_mat, paste0("gt_",   chrom, "_", res, ".rds")))
    saveRDS(pr$pred, file.path(save_mat, paste0("pred_", chrom, "_", res, ".rds")))
  }
  nnz_gt <- sum(pr$gt != 0); nnz_pr <- sum(pr$pred != 0)

  set.seed(seed)
  r <- tryCatch({
    if (use_orig) {
      o <- hicrep::get.scc(pr$gt, pr$pred, res, h, lbr, ubr)
      c(o, n_strata = NA, n_strata_used = length(o$corr))
    } else hicrep_scc(pr$gt, pr$pred, res, h, lbr, ubr)
  }, error = function(e) { cat(chrom, ": ERROR", conditionMessage(e), "\n"); NULL })

  n_bins <- nrow(pr$gt)
  rm(pr); invisible(gc())
  if (is.null(r)) next

  rows[[chrom]] <- data.frame(
    chrom = chrom, scc = r$scc, std = r$std, n_bins = n_bins,
    nnz_gt = nnz_gt, nnz_pred = nnz_pr,
    n_strata = r$n_strata, n_strata_used = r$n_strata_used,
    res = res, h = h, lbr = lbr, ubr = ubr,
    gt = basename(gt_file), pred = basename(pred_file))
  cat(sprintf("%-6s scc = %.4f  std = %.4f  (%d bins, %.1f s)\n", chrom, r$scc, r$std,
              n_bins, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  write.csv(do.call(rbind, rows), out_csv, row.names = FALSE)   # save after every chromosome
  if (!is.null(r$strata)) {
    strata_rows[[chrom]] <- cbind(chrom = chrom, r$strata, res = res, h = h)
    write.csv(do.call(rbind, strata_rows), strata_csv, row.names = FALSE)
  }
}

if (length(rows) == 0) stop("no chromosome processed")
res_df <- do.call(rbind, rows)
write.csv(res_df, out_csv, row.names = FALSE)
cat("\nMean SCC over", nrow(res_df), "chromosomes:", round(mean(res_df$scc, na.rm = TRUE), 4), "\n")
cat("Saved:", out_csv, "\n")
if (length(strata_rows)) cat("Saved:", strata_csv, "(per-distance correlations)\n")
