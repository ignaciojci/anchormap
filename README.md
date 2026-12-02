# anchormap

Place SNPs that have **no physical position** onto a reference genome using the SNPs that do
(**anchors**). Built for DArT data read with `dartR::gl.read.dart()`, but it also works on a plain
genotype matrix.

| Population | Method | Evidence used |
|---|---|---|
| Diverse panel / unrelated lines | `method = "ld"` | r² to anchors, LD-decay model, empirical null |
| Biparental (F2, BC, DH, RIL) | `method = "linkage"` | two-point recombination fraction and LOD, anchor cM map |

## Install

```r
# from the package folder
install.packages("anchormapR", repos = NULL, type = "source")
# or
devtools::install("anchormapR")
```

Requires R >= 4.0 and `adegenet` (`dartR`/`dartRverse` for reading DArT reports).

## Quick start (DArT genlight)

```r
library(dartRverse); library(anchormap)

# 1. anchors = SNPs that align uniquely to the reference
anchors <- gl.anchors(gl, ref = "Cowpea", chrom.fun = shorten_chrom)

# 2. place everything else
res <- gl.map.unassigned(gl, ref = "Cowpea", method = "ld", chrom.fun = shorten_chrom,
                         null.q = 0.8, top.k = 2, margin = 0.05)
res                    # summary
res$placements         # one row per placed SNP (status, chrom, pos_bp, scores, ...)
res$map                # anchors + inferred positions, all SNPs
res$gl                 # genlight with MapChrom / MapPos / MapSource / MapStatus added

plot(res, "decay"); plot(res, "map"); plot(res, "scores")
```

A full worked example is in
[`inst/examples/dartR_anchormap.Rmd`](inst/examples/dartR_anchormap.Rmd): reading, QC,
filtering, anchors, mapping, plots, export, validation and tuning. Knit it with
`rmarkdown::render("dartR_anchormap.Rmd", params = list(ref = "Cowpea"))`.

### Matrix interface

```r
# geno: markers x individuals, coded 0/1/2 (NA = missing), rownames = marker ids
# anchors: data.frame(marker, chrom, pos)
res <- map_unassigned(geno, anchors, population = "PANEL")   # LD
res <- map_unassigned(geno, anchors, population = "RIL")     # linkage (F2, BC, DH, RIL)
```

## Always validate

Hide a fraction of the anchors, place them, and compare with the truth:

```r
geno <- t(as.matrix(gl.f)); rownames(geno) <- locNames(gl.f)
v <- validate_anchors(geno, anchors, holdout = 0.2, seeds = 1:3,
                      grid = expand.grid(null.q = c(0.5, 0.8, 0.95, 0.99), top.k = c(1, 2, 3), margin = 0.05))
aggregate(cbind(assigned, ambiguous, precision, med.err.Mb) ~ null.q + top.k, v, mean)
```

Choose the stringency from this table, not from guesswork. See [docs/TUNING.md](docs/TUNING.md).

## Functions

| Function | Purpose |
|---|---|
| `gl.anchors()` | Extract anchors (`Chrom_`/`ChromPos_` columns) from a DArT genlight |
| `gl.map.unassigned()` | End-to-end: anchors, mapping, metrics added to the genlight |
| `gl.map.table()` | Combined table of anchors and inferred positions |
| `map_unassigned()` | Matrix interface; dispatches to LD or linkage |
| `map_by_ld()`, `map_by_linkage()` | The two methods |
| `validate_anchors()` | Hold-out validation of the settings |
| `shorten_chrom()` | `"NC_040279.1 ... chromosome 1, ..."` to `"chr01"` |
| `r2_matrix()` | Pairwise-complete r² between marker sets |
| `sim_panel()`, `sim_cross()` | Simulated data for tests and demos |
| `plot()`, `print()` | S3 methods for results |

Parameter reference and output columns: [docs/PARAMETERS.md](docs/PARAMETERS.md).
How the methods work: [docs/METHODS.md](docs/METHODS.md).

## Result columns (short)

`status` is `assigned`, `ambiguous` (two chromosomes too close to call) or `unlinked`.
`chrom`/`pos_bp` give the placement; `top_chrom` is the best candidate even when unassigned;
`MapSource` in the genlight is `anchor`, `inferred`, `tentative` or `NA`.

## Limitations

* Positions can only be as good as the anchors: SNPs farther than a few times the LD-decay
  distance (`d0`) from every anchor are usually unlinked. Check yield against distance in the
  validation output.
* Strong population structure or long-range LD between chromosomes causes `ambiguous` calls.
  An ambiguous SNP's top chromosome is roughly a coin flip between the close candidates.
* Several SNPs in the same LD block may receive the same position (resolution is limited by
  the anchors).
* Positions are in the coordinates of the reference you chose; with a cross-species reference
  they are comparative positions.
* The LD method needs unrelated-ish lines and enough anchors per chromosome
  (`min.anchors`); the linkage method needs a mapping population.

## Package layout

```
anchormapR/
  R/                  linkage.R  ld.R  assign.R  dartR.R  validate.R  simulate.R
  tests/testthat/     simulated-data tests (panel + all cross types, helpers)
  inst/examples/      dartR_anchormap.Rmd  (shareable worked example)
  docs/               METHODS.md  PARAMETERS.md  TUNING.md
  dev/                working copies, not part of the package
  NEWS.md
```

Development: `devtools::document()` (builds help pages from the roxygen comments),
`devtools::test()`, `devtools::check()`.
