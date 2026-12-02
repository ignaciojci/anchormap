.empty_placements <- function(ids) {
  n <- length(ids)
  data.frame(marker = as.character(ids), status = rep("unlinked", n),
             chrom = rep(NA_character_, n), top_chrom = rep(NA_character_, n), cm = rep(NA_real_, n), pos_bp = rep(NA_real_, n),
             chrom_score = rep(NA_real_, n), second_chrom = rep(NA_character_, n),
             second_score = rep(NA_real_, n), best_lod = rep(NA_real_, n),
             best_r2 = rep(NA_real_, n), nearest_anchor = rep(NA_character_, n),
             n_anchors_used = rep(0, n), stringsAsFactors = FALSE)
}

.prep_anchors <- function(anchors, geno, min.anchors = 1) {
  if (!all(c("marker", "chrom", "pos") %in% names(anchors)))
    stop("anchors needs columns marker, chrom, pos")
  a <- anchors[anchors$marker %in% rownames(geno), c("marker", "chrom", "pos")]
  a$chrom <- as.character(a$chrom); a$pos <- as.numeric(a$pos)
  a <- a[!is.na(a$chrom) & !is.na(a$pos), ]
  keep <- names(which(table(a$chrom) >= min.anchors))
  a <- a[a$chrom %in% keep, ]
  if (!nrow(a)) stop("no usable anchors (check min.anchors and marker ids)")
  rownames(a) <- NULL; a
}

#' Place unassigned markers using anchors with known physical positions
#'
#' @param geno matrix markers x individuals (0/1/2, NA missing), rownames = marker ids.
#' @param anchors data.frame: marker, chrom, pos.
#' @param population "PANEL" (LD, diverse panels) or "F2", "BC", "DH", "RIL" (linkage).
#' @param ... passed to [map_by_ld()] or [map_by_linkage()].
#' @return object of class "anchormap" with `$placements`, `$anchor_map`, `$ld_model`.
#' @export
map_unassigned <- function(geno, anchors, population = "PANEL", ...) {
  if (toupper(population) %in% c("PANEL", "LD")) map_by_ld(geno, anchors, ...)
  else map_by_linkage(geno, anchors, population = population, ...)
}

#' @export
print.anchormap <- function(x, ...) {
  cat("anchormap result (", x$method, ")\n", sep = "")
  cat("  anchors:", nrow(x$anchor_map), " on", length(unique(x$anchor_map$chrom)), "chromosomes\n")
  cat("  unassigned markers processed:", nrow(x$placements), "\n")
  print(table(factor(x$placements$status, c("assigned", "ambiguous", "unlinked"))))
  if (!is.null(x$ld_model))
    cat(sprintf("  LD decay: baseline r2=%.4f, a=%.3f, d0=%.0f bp\n",
                x$ld_model$baseline, x$ld_model$a, x$ld_model$d0))
  invisible(x)
}

#' Plot an anchormap result
#' @param type "map" (anchors and inferred positions per chromosome), "decay" (LD decay,
#'   panel method only) or "scores" (chromosome score by status).
#' @param chrom.order optional character vector of chromosome names, first one at the top.
#'   Default: natural order by the number in the name (chr2 before chr10).
#' @export
plot.anchormap <- function(x, type = c("map", "decay", "scores"), chrom.order = NULL, ...) {
  type <- match.arg(type)
  if (type == "decay") {
    if (is.null(x$ld_model)) stop("decay plot is only available for the LD method")
    m <- x$ld_model
    plot(m$bins$dist / 1e6, m$bins$r2, log = "x", pch = 16, xlab = "Distance (Mb)",
         ylab = expression(r^2), main = "LD decay among anchors", ...)
    d <- exp(seq(log(min(m$bins$dist)), log(max(m$bins$dist)), length.out = 200))
    graphics::lines(d / 1e6, .ld_expected(m, d), col = "red", lwd = 2)
    graphics::abline(h = m$baseline, lty = 2, col = "grey40")
  } else if (type == "scores") {
    p <- x$placements
    graphics::boxplot(chrom_score ~ status, data = p, ylab = "Chromosome score",
                      main = "Chromosome score by status", ...)
  } else {
    a <- x$anchor_map; a$chrom <- as.character(a$chrom)
    p <- x$placements[!is.na(x$placements$chrom), ]; p$chrom <- as.character(p$chrom)
    chr <- if (!is.null(chrom.order)) chrom.order else {
      u <- unique(a$chrom)
      u[order(suppressWarnings(as.numeric(gsub("\\D", "", u))), u)]
    }
    n <- length(chr); ypos <- function(ch) n - match(ch, chr) + 1
    plot(NA, xlim = c(0, max(a$pos_bp, p$pos_bp, na.rm = TRUE) / 1e6), ylim = c(0.5, n + 0.5),
         yaxt = "n", xlab = "Position (Mb)", ylab = "", main = "Anchors (grey) and placed markers (red)")
    graphics::axis(2, at = n:1, labels = chr, las = 1, cex.axis = 0.6)
    graphics::segments(a$pos_bp / 1e6, ypos(a$chrom) - 0.3,
                       a$pos_bp / 1e6, ypos(a$chrom) - 0.05, col = "grey60")
    graphics::segments(p$pos_bp / 1e6, ypos(p$chrom) + 0.05,
                       p$pos_bp / 1e6, ypos(p$chrom) + 0.3, col = "red")
  }
  invisible(x)
}
