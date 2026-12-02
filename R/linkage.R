# Two-point linkage for biparental populations (F2, BC, DH, RIL) ---------------

.haldane_cm <- function(r) { r <- pmin(pmax(r, 0), 0.4999); -50 * log(1 - 2 * r) }
.haldane_r  <- function(cm) 0.5 * (1 - exp(-2 * cm / 100))
.kosambi_cm <- function(r) { r <- pmin(pmax(r, 0), 0.4999); 25 * log((1 + 2 * r) / (1 - 2 * r)) }
.kosambi_r  <- function(cm) 0.5 * tanh(2 * cm / 100)
.mapfuns <- list(haldane = list(cm = .haldane_cm, r = .haldane_r),
                 kosambi = list(cm = .kosambi_cm, r = .kosambi_r))

# Input coding 0/1/2 (NA missing). Returns encoded matrix (0..K-1, NA) and K.
.encode <- function(G, pop) {
  E <- G
  if (pop == "F2") {
    E[!(G %in% c(0, 1, 2))] <- NA; K <- 3L
  } else if (pop == "BC") {
    E[!(G %in% c(0, 1))] <- NA; K <- 2L
  } else if (pop %in% c("DH", "RIL")) {
    if (any(G == 2, na.rm = TRUE)) {
      E[] <- NA; E[G %in% 0] <- 0; E[G %in% 2] <- 1
    } else E[!(G %in% c(0, 1))] <- NA
    K <- 2L
  } else stop("population must be one of F2, BC, DH, RIL (or PANEL for LD)")
  list(E = E, K = K)
}

# Joint genotype probabilities P[a, b, r]
.tables <- function(pop, r) {
  if (pop == "RIL") r <- 2 * r / (1 + 2 * r)      # selfing RIL: R = 2r/(1+2r)
  n <- length(r)
  G <- array(0, c(2, 2, n))
  G[1, 1, ] <- G[2, 2, ] <- (1 - r) / 2
  G[1, 2, ] <- G[2, 1, ] <- r / 2
  if (pop %in% c("BC", "DH", "RIL")) return(G)
  P <- array(0, c(3, 3, n))                        # F2 codominant
  for (a1 in 0:1) for (b1 in 0:1) for (a2 in 0:1) for (b2 in 0:1)
    P[a1 + a2 + 1, b1 + b2 + 1, ] <- P[a1 + a2 + 1, b1 + b2 + 1, ] +
      G[a1 + 1, b1 + 1, ] * G[a2 + 1, b2 + 1, ]
  P
}

.ind <- function(M, k) { z <- (M == k); z[is.na(z)] <- FALSE; z * 1 }

# ML recombination fraction + LOD from a list of K*K count matrices/vectors
.fit <- function(C, pop, K, n.grid = 501) {
  grid <- seq(0, 0.5, length.out = n.grid)
  logP <- log(pmax(.tables(pop, grid), 1e-12))
  best <- C[[1]]; best[] <- -Inf
  rhat <- C[[1]]; rhat[] <- 0
  ll <- NULL
  for (i in seq_along(grid)) {
    ll <- 0
    for (a in seq_len(K)) for (b in seq_len(K))
      ll <- ll + C[[(a - 1) * K + b]] * logP[a, b, i]
    upd <- ll > best
    best[upd] <- ll[upd]; rhat[upd] <- grid[i]
  }
  list(r = rhat, lod = pmax((best - ll) / log(10), 0), n = Reduce(`+`, C))
}

# r-hat / LOD between every row of U and every row of A (chunked over U)
.pair_stats <- function(U, A, pop, chunk = 200) {
  eu <- .encode(U, pop); ea <- .encode(A, pop); K <- eu$K
  oy <- lapply(seq_len(K) - 1, function(k) .ind(ea$E, k))
  idx <- split(seq_len(nrow(U)), ceiling(seq_len(nrow(U)) / chunk))
  parts <- lapply(idx, function(i) {
    ox <- lapply(seq_len(K) - 1, function(k) .ind(eu$E[i, , drop = FALSE], k))
    C <- vector("list", K * K)
    for (a in seq_len(K)) for (b in seq_len(K))
      C[[(a - 1) * K + b]] <- tcrossprod(ox[[a]], oy[[b]])
    .fit(C, pop, K)
  })
  list(r = do.call(rbind, lapply(parts, `[[`, "r")),
       lod = do.call(rbind, lapply(parts, `[[`, "lod")))
}

# r-hat between consecutive rows of A
.adjacent_stats <- function(A, pop) {
  e <- .encode(A, pop); E <- e$E; K <- e$K; n <- nrow(E)
  x <- E[-n, , drop = FALSE]; y <- E[-1, , drop = FALSE]
  C <- vector("list", K * K)
  for (a in seq_len(K) - 1) for (b in seq_len(K) - 1)
    C[[a * K + b + 1]] <- rowSums((x == a) & (y == b), na.rm = TRUE)
  .fit(C, pop, K)
}

.build_anchor_map <- function(geno, anchors, pop, mapfun = "haldane", max.adj.r = 0.45) {
  cmfun <- .mapfuns[[mapfun]]$cm
  out <- lapply(unique(anchors$chrom), function(ch) {
    sub <- anchors[anchors$chrom == ch, , drop = FALSE]
    sub <- sub[order(sub$pos), , drop = FALSE]
    cm <- rep(0, nrow(sub))
    if (nrow(sub) > 1) {
      st <- .adjacent_stats(geno[sub$marker, , drop = FALSE], pop)
      cm[-1] <- cumsum(cmfun(pmin(st$r, max.adj.r)))
    }
    data.frame(marker = sub$marker, chrom = ch, pos_bp = sub$pos, cm = cm,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

.topk_mean <- function(M, k) {
  apply(M, 1, function(v) {
    v <- v[!is.na(v)]
    if (!length(v)) NA_real_ else mean(utils::head(sort(v, decreasing = TRUE), k))
  })
}

#' Place unassigned markers using linkage to anchors (biparental populations)
#'
#' @param geno matrix, markers x individuals, coded 0/1/2 (NA missing); rownames = marker ids.
#' @param anchors data.frame with columns marker, chrom, pos (bp).
#' @param population "F2", "BC", "DH" or "RIL".
#' @param min.lod minimum chromosome score (mean of top.k anchor LODs) to assign.
#' @param resolve.ambiguous if TRUE, ambiguous markers get a tentative chrom/pos from the
#'   top candidate chromosome (status stays "ambiguous").
#' @param margin required score gap to the second-best chromosome.
#' @return an object of class "anchormap".
#' @export
map_by_linkage <- function(geno, anchors, population = "RIL", unassigned = NULL,
                           mapfun = c("haldane", "kosambi"), min.lod = 4, margin = 3,
                           top.k = 3, max.r.pos = 0.35, cm.step = 0.25, min.anchors = 1,
                           resolve.ambiguous = FALSE) {
  mapfun <- match.arg(mapfun); pop <- toupper(population)
  anchors <- .prep_anchors(anchors, geno, min.anchors)
  if (is.null(unassigned)) unassigned <- setdiff(rownames(geno), anchors$marker)
  rfun <- .mapfuns[[mapfun]]$r

  amap <- .build_anchor_map(geno, anchors, pop, mapfun)
  st <- .pair_stats(geno[unassigned, , drop = FALSE], geno[amap$marker, , drop = FALSE], pop)
  r <- st$r; lod <- st$lod
  chroms <- unique(amap$chrom); masks <- lapply(chroms, function(ch) amap$chrom == ch)
  score <- sapply(masks, function(m) .topk_mean(lod[, m, drop = FALSE], top.k))
  score <- matrix(score, nrow = length(unassigned))

  res <- .empty_placements(unassigned)
  for (i in seq_along(unassigned)) {
    o <- order(-score[i, ]); b <- o[1]
    s1 <- score[i, b]; s2 <- if (length(chroms) > 1) score[i, o[2]] else 0
    res$chrom_score[i] <- s1
    if (!is.na(s1)) res$top_chrom[i] <- chroms[b]
    if (length(chroms) > 1) { res$second_chrom[i] <- chroms[o[2]]; res$second_score[i] <- s2 }
    if (is.na(s1) || s1 < min.lod) next
    amb <- s1 - s2 < margin
    if (amb) { res$status[i] <- "ambiguous"; if (!resolve.ambiguous) next }
    m <- masks[[b]]; sub <- amap[m, , drop = FALSE]
    ri <- r[i, m]; li <- lod[i, m]
    use <- !is.na(ri) & ri <= max.r.pos & li >= min.lod / 2
    if (sum(use) < 2) { use <- rep(FALSE, length(li)); use[utils::head(order(-li), top.k)] <- TRUE }
    grid <- seq(min(sub$cm), max(sub$cm) + cm.step, by = cm.step)
    expd <- rfun(abs(outer(grid, sub$cm[use], "-")))
    dev <- sweep(expd, 2, ri[use])^2
    loss <- rowSums(sweep(dev, 2, li[use], "*"))
    cm.hat <- grid[which.min(loss)]
    xp <- cummax(sub$cm) + seq_along(sub$cm) * 1e-9
    k <- which.max(li)
    if (!amb) res$status[i] <- "assigned"
    res$chrom[i] <- chroms[b]; res$cm[i] <- cm.hat
    res$pos_bp[i] <- stats::approx(xp, sub$pos_bp, xout = cm.hat, rule = 2)$y
    res$best_lod[i] <- li[k]; res$nearest_anchor[i] <- sub$marker[k]
    res$n_anchors_used[i] <- sum(use)
  }
  structure(list(placements = res, anchor_map = amap, ld_model = NULL,
                 method = paste0("linkage/", pop)), class = "anchormap")
}
