check <- function(res, truth, tol) {
  p <- res$placements[res$placements$status == "assigned", ]
  expect_gt(nrow(p) / nrow(res$placements), 0.9)
  ok <- p$chrom == truth[p$marker, "chrom"]
  expect_gt(mean(ok), 0.99)
  expect_lt(stats::median(abs(p$pos_bp - truth[p$marker, "pos"])[ok]), tol)
}

test_that("LD placement works on a simulated panel", {
  s <- sim_panel(seed = 1)
  check(map_unassigned(s$geno, s$anchors, "PANEL", min.anchors = 1), s$truth, 3e6)
})

for (pop in c("RIL", "DH", "BC", "F2")) {
  test_that(paste("linkage placement works:", pop), {
    s <- sim_cross(pop, seed = 3, n.ind = 250)
    check(map_unassigned(s$geno, s$anchors, pop), s$truth, 1e6)
  })
}

test_that("shorten_chrom labels chromosomes and keeps other names", {
  x <- c("NC_040279.1 Vigna unguiculata cultivar IT97K-499-35 chromosome 1, ASM411807v1, whole genome shotgun sequence",
         "NC_040288.1 Vigna unguiculata cultivar IT97K-499-35 chromosome 10, ASM411807v1, whole genome shotgun sequence",
         "Chr3", "scaffold_9", NA)
  expect_equal(shorten_chrom(x), c("chr01", "chr10", "chr03", "scaffold_9", NA))
})

test_that("validate_anchors returns a summary per seed and setting", {
  s <- sim_panel(seed = 2)
  g <- data.frame(null.q = c(0.8, 0.95), top.k = 2, margin = 0.05)
  v <- validate_anchors(s$geno, s$anchors, seeds = 1:2, grid = g, min.anchors = 5, details = TRUE)
  expect_equal(nrow(v$summary), 4)
  expect_true(all(v$summary$precision > 0.9, na.rm = TRUE))
  expect_true(all(c("dist.nearest", "maf", "true.chrom") %in% names(v$markers)))
})
