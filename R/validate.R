#' Hold-out validation of the LD placement settings
#'
#' Hides a random fraction of the anchors, places them with the remaining anchors using
#' [map_by_ld()], and compares the result with their known positions. Use it to choose
#' `null.q`, `top.k`, `margin` and `min.r2` on your own data.
#'
#' @param geno matrix markers x individuals (0/1/2), rownames = marker ids.
#' @param anchors data.frame(marker, chrom, pos).
#' @param holdout fraction of anchors hidden in each repeat.
#' @param seeds integer vector; one random hold-out per seed.
#' @param min.anchors chromosomes with fewer training anchors are ignored.
#' @param grid data.frame with one row per setting; column names must be arguments of
#'   [map_by_ld()] (e.g. `null.q`, `top.k`, `margin`, `min.r2`, `resolve.ambiguous`).
#' @param details if TRUE return a list with per-marker results as well.
#' @param ... further arguments passed to [map_by_ld()].
#' @return data.frame with one row per seed x setting: `n.test`, `assigned`, `ambiguous`
#'   (fractions of the hidden anchors), `precision` (fraction of assigned markers placed on the
#'   correct chromosome) and `med.err.Mb` (median position error of assigned markers).
#'   With `details = TRUE`, a list(summary, markers); `markers` has one row per hidden marker and
#'   setting with the truth, the call, `dist.nearest` (bp to the nearest training anchor on the
#'   true chromosome) and `maf`.
#' @export
validate_anchors <- function(geno, anchors, holdout = 0.2, seeds = 1, min.anchors = 10,
                             grid = data.frame(null.q = 0.8, top.k = 2, margin = 0.05),
                             details = FALSE, ...) {
  anchors <- .prep_anchors(anchors, geno, 1)
  grid <- as.data.frame(grid); rownames(grid) <- NULL
  maf <- apply(geno, 1, function(g) { p <- mean(g, na.rm = TRUE) / 2; min(p, 1 - p) })
  sums <- list(); mk <- list()
  for (s in seeds) {
    set.seed(s)
    test <- sample(anchors$marker, round(holdout * nrow(anchors)))
    train <- anchors[!anchors$marker %in% test, , drop = FALSE]
    truth <- anchors[match(test, anchors$marker), , drop = FALSE]
    keep <- truth$chrom %in% names(which(table(train$chrom) >= min.anchors))
    test <- test[keep]; truth <- truth[keep, , drop = FALSE]
    dnear <- vapply(seq_along(test), function(i)
      min(abs(train$pos[train$chrom == truth$chrom[i]] - truth$pos[i])), numeric(1))
    for (j in seq_len(nrow(grid))) {
      args <- c(list(geno = geno, anchors = train, unassigned = test, min.anchors = min.anchors),
                as.list(grid[j, , drop = FALSE]), list(...))
      p <- do.call(map_by_ld, args)$placements
      a <- p$status == "assigned"
      sums[[length(sums) + 1]] <- data.frame(
        seed = s, setting = j, grid[j, , drop = FALSE], n.test = length(test),
        assigned = mean(a), ambiguous = mean(p$status == "ambiguous"),
        precision = if (any(a)) mean(p$chrom[a] == truth$chrom[a]) else NA_real_,
        med.err.Mb = if (any(a)) stats::median(abs(p$pos_bp[a] - truth$pos[a])) / 1e6 else NA_real_,
        row.names = NULL)
      if (details) mk[[length(mk) + 1]] <- data.frame(
        seed = s, setting = j, marker = test, true.chrom = truth$chrom, true.pos = truth$pos,
        status = p$status, chrom = p$chrom, top_chrom = p$top_chrom, pos_bp = p$pos_bp,
        dist.nearest = dnear, maf = unname(maf[test]), stringsAsFactors = FALSE)
    }
  }
  summary <- do.call(rbind, sums)
  if (details) list(summary = summary, markers = do.call(rbind, mk)) else summary
}
