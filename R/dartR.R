# genlight / dartR integration ------------------------------------------------

#' List reference genomes with alignment columns in a DArT genlight
#' @keywords internal
.dart_refs <- function(gl) {
  nm <- names(gl@other$loc.metrics)
  sub("^Chrom_", "", grep("^Chrom_", nm, value = TRUE))
}

.pick_ref <- function(gl, ref) {
  refs <- .dart_refs(gl)
  if (!length(refs)) stop("no Chrom_<reference> columns found in gl@other$loc.metrics")
  if (is.null(ref)) {
    if (length(refs) == 1) return(refs)
    stop("several reference genomes available; set ref= to one of:\n  ",
         paste(refs, collapse = "\n  "))
  }
  hit <- refs[startsWith(tolower(refs), tolower(ref))]
  if (!length(hit)) hit <- refs[grepl(ref, refs, ignore.case = TRUE)]
  if (length(hit) != 1) stop("ref='", ref, "' matches ", length(hit), " genomes: ",
                              paste(refs, collapse = ", "))
  hit
}

#' Extract anchor markers (with physical positions) from a DArT genlight
#'
#' @param gl genlight from dartR::gl.read.dart (needs loc.metrics Chrom_/ChromPos_ columns).
#' @param ref reference genome: any unique prefix/substring, e.g. "Groundnut". NULL if only one.
#' @param unique.only keep only SNPs with AlnCnt == 1 (single alignment).
#' @param max.evalue keep only alignments with AlnEvalue <= this (NULL = no filter).
#' @param chrom.fun optional function applied to the chromosome names, e.g. [shorten_chrom()]
#'   to turn "NC_040279.1 Vigna ... chromosome 1, ..." into "chr01".
#' @return data.frame(marker, chrom, pos, ref)
#' @export
gl.anchors <- function(gl, ref = NULL, unique.only = TRUE, max.evalue = 1e-5, chrom.fun = NULL) {
  ref <- .pick_ref(gl, ref)
  lm <- gl@other$loc.metrics
  ids <- adegenet::locNames(gl)
  chrom <- as.character(lm[[paste0("Chrom_", ref)]])
  pos <- suppressWarnings(as.numeric(as.character(lm[[paste0("ChromPos_", ref)]])))
  ok <- !is.na(chrom) & !chrom %in% c("", "*", "NA", "0") & !is.na(pos)
  cnt <- lm[[paste0("AlnCnt_", ref)]]
  if (unique.only && !is.null(cnt)) ok <- ok & !is.na(cnt) & as.numeric(cnt) == 1
  ev <- lm[[paste0("AlnEvalue_", ref)]]
  if (!is.null(max.evalue) && !is.null(ev)) ok <- ok & !is.na(ev) & as.numeric(ev) <= max.evalue
  chrom <- chrom[ok]
  if (!is.null(chrom.fun)) chrom <- as.character(chrom.fun(chrom))
  data.frame(marker = ids[ok], chrom = chrom, pos = pos[ok], ref = ref,
             stringsAsFactors = FALSE)
}

#' Map unassigned SNPs in a dartR genlight using anchored SNPs
#'
#' SNPs that align uniquely to the reference are anchors; all other SNPs are placed by
#' LD (diverse panel) or linkage (biparental) with the anchors.
#'
#' @param gl genlight object.
#' @param ref reference genome (see [gl.anchors()]).
#' @param method "ld" (diverse panel, default) or "linkage" (set `population`).
#' @param population for method = "linkage": "F2", "BC", "DH" or "RIL".
#' @param chrom.fun function applied to chromosome names (see [gl.anchors()], [shorten_chrom()]).
#' @param add.metrics add MapChrom, MapPos, MapSource, MapStatus to gl@other$loc.metrics.
#' @param ... passed to [map_by_ld()] / [map_by_linkage()].
#' @return an "anchormap" object with extra elements `$gl` (updated genlight) and `$map`
#'   (all loci: anchors + inferred).
#' @export
gl.map.unassigned <- function(gl, ref = NULL, method = c("ld", "linkage"), population = "RIL",
                              unique.only = TRUE, max.evalue = 1e-5, min.anchors = 10,
                              add.metrics = TRUE, verbose = 2, chrom.fun = NULL, ...) {
  method <- match.arg(method)
  anchors <- gl.anchors(gl, ref, unique.only, max.evalue, chrom.fun)
  geno <- t(as.matrix(gl)); rownames(geno) <- adegenet::locNames(gl)
  anchors <- .prep_anchors(anchors, geno, min.anchors)
  unassigned <- setdiff(rownames(geno), anchors$marker)
  if (verbose >= 1) message("Anchors: ", nrow(anchors), " | to place: ", length(unassigned))
  res <- if (method == "ld") map_by_ld(geno, anchors, unassigned, min.anchors = min.anchors, ...)
         else map_by_linkage(geno, anchors, population, unassigned, min.anchors = min.anchors, ...)
  res$map <- gl.map.table(res, adegenet::locNames(gl))
  if (add.metrics) {
    mm <- res$map[match(adegenet::locNames(gl), res$map$marker), ]
    gl@other$loc.metrics$MapChrom <- mm$chrom
    gl@other$loc.metrics$MapPos <- mm$pos_bp
    gl@other$loc.metrics$MapSource <- mm$source
    gl@other$loc.metrics$MapStatus <- mm$status
  }
  res$gl <- gl
  if (verbose >= 1) print(res)
  res
}

#' Combined map table: anchors plus inferred placements
#' @param res an "anchormap" object.
#' @param all.markers optional vector of all marker ids (adds unlinked/unprocessed rows as NA).
#' @export
gl.map.table <- function(res, all.markers = NULL) {
  a <- data.frame(marker = res$anchor_map$marker, chrom = res$anchor_map$chrom,
                  pos_bp = res$anchor_map$pos_bp, cm = res$anchor_map$cm,
                  source = "anchor", status = "anchor", stringsAsFactors = FALSE)
  p <- res$placements
  i <- data.frame(marker = p$marker, chrom = p$chrom, pos_bp = p$pos_bp, cm = p$cm,
                  source = ifelse(p$status == "assigned", "inferred",
                           ifelse(p$status == "ambiguous" & !is.na(p$chrom), "tentative", NA_character_)),
                  status = p$status, stringsAsFactors = FALSE)
  out <- rbind(a, i)
  if (!is.null(all.markers)) {
    miss <- setdiff(all.markers, out$marker)
    if (length(miss)) out <- rbind(out, data.frame(marker = miss, chrom = NA_character_,
      pos_bp = NA_real_, cm = NA_real_, source = NA_character_, status = "not_used",
      stringsAsFactors = FALSE))
  }
  out[order(match(out$chrom, unique(out$chrom)), out$pos_bp), ]
}

#' Shorten long chromosome names to a compact label
#'
#' Finds "chromosome N" or "chrN" (case-insensitive) in each name and returns
#' `<prefix><N zero-padded>`, e.g. "NC_040279.1 Vigna unguiculata ... chromosome 1, ..." becomes
#' "chr01". Names without a match (e.g. unplaced scaffolds) are returned unchanged.
#'
#' @param x character vector of chromosome names.
#' @param prefix label prefix.
#' @param digits zero-padding width of the chromosome number.
#' @return character vector.
#' @export
shorten_chrom <- function(x, prefix = "chr", digits = 2) {
  x <- as.character(x)
  m <- regmatches(x, regexec("(?i)(?:chromosome|chr)[ ._-]*0*([0-9]+)", x, perl = TRUE))
  fmt <- paste0("%s%0", digits, "d")
  vapply(seq_along(x), function(i) {
    if (length(m[[i]]) == 2) sprintf(fmt, prefix, as.integer(m[[i]][2])) else x[i]
  }, character(1))
}
