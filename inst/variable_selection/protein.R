# Protein activity data (Clyde & Parmigiani 1998): response prot.act1; main effects, all two-way interactions and
# quadratics of the continuous predictors (p = 88; Moran, Rockova & George, arXiv 1801.03019). Columns are scaled.
# `mpm` marks the median probability model of the BAS analysis reported there, a published good guess.
# Source from any working directory.
.vs_directory <- local({
  paths <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  dirname(normalizePath(tail(paths, 1L)[[1L]]))
})
lit.load_protein <- function() {
  raw <- read.table(gzfile(file.path(.vs_directory, "data", "protein.txt.gz")), header = TRUE)
  design <- model.matrix(~ (buf + pH + NaCl + con + ra + det + MgCl2 + temp)^2 +
                           I(pH^2) + I(NaCl^2) + I(con^2) + I(temp^2), raw)[, -1]
  design <- design[, apply(design, 2, sd) > 0]
  mpm <- c("con", "detT", "detN", "con:detT", "bufTRS:detN", "bufPO4:temp", "detN:temp")
  list(X = scale(design), y = as.numeric(scale(raw$prot.act1)), mpm = as.integer(colnames(design) %in% mpm))
}
