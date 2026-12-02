# LD-based placement for diverse panels ---------------------------------------

#' Pairwise-complete r^2 between rows of X and rows of Y
#' @param X,Y numeric matrices (markers x individuals) with NA for missing.
#' @param min.n minimum number of jointly observed individuals.
#' @export
r2_matrix <- function(X, Y, min.n = 10) {
  mx <- (!is.na(X)) * 1; my <- (!is.na(Y)) * 1
  X0 <- X; X0[is.na(X0)] <- 0; Y0 <- Y; Y0[is.na(Y0)] <- 0
  n <- tcrossprod(mx, my)
  Sx <- tcrossprod(X0, my); Sy <- tcrossprod(mx, Y0); Sxy <- tcrossprod(X0, Y0)
  Sxx <- tcrossprod(X0^2, my); Syy <- tcrossprod(mx, Y0^2)
  cv <- Sxy - Sx * Sy / n
  r2 <- cv^2 / ((Sxx - Sx^2 / n) * (Syy - Sy^2 / n))
  r2[!is.finite(r2) | n < min.n] <- NA
  r2
}

.r2_chunked <- function(X, Y, chunk = 500) {
  idx <- split(seq_len(nrow(X)), ceiling(seq_len(nrow(X)) / chunk))
  out <- do.call(rbind, lapply(idx, function(i) r2_matrix(X[i, , drop = FALSE], Y)))
  dimnames(out) <- list(rownames(X), rownames(Y)); out
}

# E[r2](d) = baseline + a / (1 + d / d0)
.ld_expected <- function(model, d) model$baseline + model$a / (1 + d / model$d0)

.fit_decay <- function(M, rows, a.chr, a.pos, max.pairs = 2e6) {
  same <- outer(a.chr[rows], a.chr, "==")
  dist <- abs(outer(a.pos[rows], a.pos, "-"))
  ok <- !is.na(M)
  baseline <- if (any(ok & !same)) mean(M[ok & !same]) else
    unname(stats::quantile(M[ok & dist > 0], 0.1))
  sel <- ok & same & dist > 0
  d <- dist[sel]; r <- M[sel]
  if (length(d) < 20) stop("too few same-chromosome anchor pairs to fit LD decay")
  if (length(d) > max.pairs) { s <- sample(length(d), max.pairs); d <- d[s]; r <- r[s] }
  edges <- unique(stats::quantile(d, seq(0, 1, length.out = 41)))
  b <- findInterval(d, edges[-c(1, length(edges))]) + 1
  dm <- as.numeric(tapply(d, b, mean)); rb <- as.numeric(tapply(r, b, mean))
  best <- list(sse = Inf)
  for (d0 in exp(seq(log(max(min(d), 1)), log(max(d)), length.out = 200))) {
    f <- 1 / (1 + dm / d0)
    a <- min(max(sum((rb - baseline) * f) / sum(f * f), 1e-6), 1 - baseline)
    sse <- sum((rb - baseline - a * f)^2)
    if (sse < best$sse) best <- list(sse = sse, a = a, d0 = d0)
  }
  list(baseline = baseline, a = best$a, d0 = best$d0, bins = data.frame(dist = dm, r2 = rb))
}

#' Place unassigned markers by LD with anchors (diverse panels)
#'
#' Chromosome score = mean of the top.k r^2 values to anchors on a chromosome. A chromosome
#' qualifies if the score exceeds the null.q quantile of the same score for anchors from other
#' chromosomes (or min.r2 if given) and beats the runner-up by margin. Position = physical
#' coordinate minimising the weighted squared error between observed r^2 and the fitted
#' LD-decay curve.
#'
#' @inheritParams map_by_linkage
#' @param min.r2 fixed chromosome-score threshold; NULL uses the empirical null.
#' @param null.q quantile of the null used as threshold.
#' @param margin required gap (in r^2 excess over threshold) to the second-best chromosome.
#' @param resolve.ambiguous if TRUE, ambiguous markers still get chrom/pos from the top
#'   candidate chromosome but keep status "ambiguous" (tentative placement).
#' @param max.pos.anchors number of most-linked anchors used to estimate the position.
#' @param min.anchors chromosomes with fewer anchors are ignored (e.g. unplaced scaffolds).
#' @export
map_by_ld <- function(geno, anchors, unassigned = NULL, min.r2 = NULL, null.q = 0.99,
                      margin = 0.1, top.k = 3, max.null.anchors = 1500, n.grid = 1000,
                      max.pos.anchors = 300,
                      min.anchors = 10, resolve.ambiguous = FALSE, seed = 1) {
  set.seed(seed)
  anchors <- .prep_anchors(anchors, geno, min.anchors)
  anchors <- anchors[order(match(anchors$chrom, unique(anchors$chrom)), anchors$pos), ]
  if (is.null(unassigned)) unassigned <- setdiff(rownames(geno), anchors$marker)
  a.ids <- anchors$marker; a.chr <- anchors$chrom; a.pos <- as.numeric(anchors$pos)
  chroms <- unique(a.chr); masks <- lapply(chroms, function(ch) a.chr == ch)
  A <- geno[a.ids, , drop = FALSE]; U <- geno[unassigned, , drop = FALSE]

  rows <- sort(sample(length(a.ids), min(length(a.ids), max.null.anchors)))
  M <- .r2_chunked(A[rows, , drop = FALSE], A)
  M[cbind(seq_along(rows), rows)] <- NA
  model <- .fit_decay(M, rows, a.chr, a.pos)

  thr <- vapply(seq_along(chroms), function(j) {
    if (!is.null(min.r2)) return(min.r2)
    other <- a.chr[rows] != chroms[j]
    if (!any(other)) return(model$baseline * 3)
    unname(stats::quantile(.topk_mean(M[other, masks[[j]], drop = FALSE], top.k),
                           null.q, na.rm = TRUE))
  }, numeric(1))
  names(thr) <- chroms; model$threshold <- thr

  R <- .r2_chunked(U, A)
  score <- matrix(sapply(masks, function(m) .topk_mean(R[, m, drop = FALSE], top.k)),
                  nrow = length(unassigned))
  excess <- sweep(score, 2, thr)

  res <- .empty_placements(unassigned)
  for (i in seq_along(unassigned)) {
    o <- order(-ifelse(is.na(excess[i, ]), -9, excess[i, ])); b <- o[1]
    e1 <- excess[i, b]; e2 <- if (length(chroms) > 1) excess[i, o[2]] else -Inf
    res$chrom_score[i] <- score[i, b]
    if (!is.na(e1)) res$top_chrom[i] <- chroms[b]
    if (length(chroms) > 1) { res$second_chrom[i] <- chroms[o[2]]; res$second_score[i] <- score[i, o[2]] }
    if (is.na(e1) || e1 <= 0) next
    amb <- !is.na(e2) && e2 > 0 && e1 - e2 < margin
    if (amb) { res$status[i] <- "ambiguous"; if (!resolve.ambiguous) next }
    m <- masks[[b]]; ri <- R[i, m]; pa <- a.pos[m]; ids <- a.ids[m]
    v <- !is.na(ri); ri <- ri[v]; pa <- pa[v]; ids <- ids[v]
    top <- utils::head(order(-ri), max.pos.anchors)
    ri <- ri[top]; pa <- pa[top]; ids <- ids[top]
    w <- pmax(ri - model$baseline, 0) + 0.02
    grid <- seq(min(pa), max(pa), length.out = n.grid)
    expd <- .ld_expected(model, abs(outer(grid, pa, "-")))
    loss <- rowSums(sweep(sweep(expd, 2, ri)^2, 2, w, "*"))
    k <- which.max(ri)
    if (!amb) res$status[i] <- "assigned"
    res$chrom[i] <- chroms[b]; res$pos_bp[i] <- grid[which.min(loss)]
    res$best_r2[i] <- ri[k]; res$nearest_anchor[i] <- ids[k]
    res$n_anchors_used[i] <- sum(ri > model$baseline)
  }
  amap <- data.frame(marker = a.ids, chrom = a.chr, pos_bp = a.pos, cm = NA_real_,
                     stringsAsFactors = FALSE)
  structure(list(placements = res, anchor_map = amap, ld_model = model, method = "ld/PANEL"),
            class = "anchormap")
}
