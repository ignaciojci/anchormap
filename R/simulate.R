#' Simulate a diverse panel (founder-mosaic lines; LD decays with distance)
#' @return list(geno, anchors, truth)
#' @export
sim_panel <- function(n.chr = 3, n.markers = 300, n.lines = 300, chr.len = 1e8, n.founders = 10,
                      block = 5e6, anchor.frac = 0.3, miss = 0.02, err = 0.005, seed = 1) {
  set.seed(seed); G <- list(); TR <- list()
  for (ch in seq_len(n.chr)) {
    pos <- sort(round(stats::runif(n.markers, 0, chr.len)))
    fnd <- matrix(sample(0:1, n.founders * n.markers, TRUE), n.founders)
    sw <- 1 - exp(-diff(pos) / block)
    st <- matrix(0L, n.markers, n.lines)
    st[1, ] <- sample.int(n.founders, n.lines, TRUE)
    for (i in 2:n.markers) {
      new <- stats::runif(n.lines) < sw[i - 1]
      st[i, ] <- ifelse(new, sample.int(n.founders, n.lines, TRUE), st[i - 1, ])
    }
    g <- 2 * matrix(fnd[cbind(as.vector(st), rep(seq_len(n.markers), n.lines))], n.markers)
    flip <- matrix(stats::runif(length(g)) < err, nrow(g)); g[flip] <- 2 - g[flip]
    g[matrix(stats::runif(length(g)) < miss, nrow(g))] <- NA
    ids <- paste0("c", ch, "_m", seq_len(n.markers)); rownames(g) <- ids
    G[[ch]] <- g
    TR[[ch]] <- data.frame(marker = ids, chrom = paste0("chr", ch), pos = pos, stringsAsFactors = FALSE)
  }
  geno <- do.call(rbind, G); truth <- do.call(rbind, TR); rownames(truth) <- truth$marker
  list(geno = geno, anchors = truth[stats::runif(nrow(truth)) < anchor.frac, ], truth = truth)
}

#' Simulate a biparental population (F2, BC, DH, RIL)
#' @return list(geno, anchors, truth)
#' @export
sim_cross <- function(pop = c("RIL", "DH", "BC", "F2"), n.chr = 3, n.markers = 100, n.ind = 200,
                      chr.len.cm = 100, anchor.frac = 0.3, miss = 0.02, err = 0.005, seed = 1) {
  pop <- match.arg(pop); set.seed(seed); G <- list(); TR <- list()
  for (ch in seq_len(n.chr)) {
    cm <- sort(stats::runif(n.markers, 0, chr.len.cm))
    bp <- round((cm + 0.004 * cm^2) * 1e5 + stats::runif(n.markers, 0, 100))
    r <- .haldane_r(diff(cm)); if (pop == "RIL") r <- 2 * r / (1 + 2 * r)
    hap <- function() {
      h <- matrix(0L, n.markers, n.ind); h[1, ] <- sample(0:1, n.ind, TRUE)
      for (i in 2:n.markers) {
        sw <- stats::runif(n.ind) < r[i - 1]
        h[i, ] <- ifelse(sw, 1L - h[i - 1, ], h[i - 1, ])
      }
      h
    }
    h <- hap()
    g <- switch(pop, F2 = h + hap(), BC = h, h * 2L); g <- g * 1
    flip <- matrix(stats::runif(length(g)) < err, nrow(g))
    g[flip] <- if (pop == "F2") (g[flip] + 1) %% 3 else (if (pop == "BC") 1 else 2) - g[flip]
    g[matrix(stats::runif(length(g)) < miss, nrow(g))] <- NA
    ids <- paste0("c", ch, "_m", seq_len(n.markers)); rownames(g) <- ids
    G[[ch]] <- g
    TR[[ch]] <- data.frame(marker = ids, chrom = paste0("chr", ch), pos = bp, cm = cm,
                         stringsAsFactors = FALSE)
  }
  geno <- do.call(rbind, G); truth <- do.call(rbind, TR); rownames(truth) <- truth$marker
  list(geno = geno, anchors = truth[stats::runif(nrow(truth)) < anchor.frac, c("marker", "chrom", "pos")],
       truth = truth)
}
