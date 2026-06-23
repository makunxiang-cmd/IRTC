## SP5.3: calibrated controlled-accuracy quadrature helpers.

# Keep-set calibrated to a mass budget eps. Importance combines normalized prior
# (per pattern) with normalized aggregate posterior occupancy (protects extreme
# responders' low-prior/high-likelihood nodes). Each pattern retains >= 1-eps of
# its combined mass; the union is returned (so small/special groups are not masked).
irtc_calibrate_keep <- function(gw, counts, postocc = NULL, eps = 1e-3) {
  gw <- as.matrix(gw); TP <- nrow(gw); npat <- ncol(gw)
  po <- if (is.null(postocc) || sum(postocc) <= 0) numeric(TP) else postocc / sum(postocc)
  keep <- logical(TP)
  for (k in seq_len(npat)) {
    imp <- gw[, k] / sum(gw[, k]) + po                 # prior(pattern k) + posterior
    ord <- order(imp)                                   # ascending: smallest first
    cum <- cumsum(imp[ord]) / sum(imp)
    drop_k <- ord[cum <= eps]                           # drop smallest mass up to eps
    kp <- rep(TRUE, TP); kp[drop_k] <- FALSE
    keep <- keep | kp                                   # union across patterns
  }
  which(keep)
}
