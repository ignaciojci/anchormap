# anchormap 0.2.0

* New `validate_anchors()` for hold-out validation of `null.q`, `top.k`, `margin`, `min.r2`.
* New `shorten_chrom()` and `chrom.fun` argument in `gl.anchors()` / `gl.map.unassigned()` to shorten
  NCBI chromosome names (`chr01`, ...).
* `resolve.ambiguous` gives ambiguous SNPs a tentative position (flagged as `tentative`).
* Result now has `top_chrom` (best candidate chromosome, even for unassigned SNPs).
* `plot(res, "map")` sorts chromosomes naturally; `chrom.order` argument.
* LD-decay fit: amplitude `a` is capped at `1 - baseline` (fixes degenerate fits with tiny `d0`).
* Documentation: README, `docs/` (methods, parameters, tuning), shareable example Rmd with `params`.

# anchormap 0.1.0

* LD method (diverse panels) and linkage method (F2, BC, DH, RIL); dartR/genlight integration.
