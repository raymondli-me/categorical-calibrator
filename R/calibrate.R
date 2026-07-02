# =============================================================================
# categoricalCalibrator : cross-check the MIT 'categorical' package's MCA against
# an independent from-scratch base-R reference AND FactoMineR.
#
# GPL-3 (this file imports FactoMineR, which is GPL). The 'categorical' package
# itself stays MIT and free of any copyleft dependency.
# =============================================================================

# --- tiny internal helpers ---------------------------------------------------
.ari <- function(a, b) {                       # adjusted Rand index (chance-corrected)
  t <- table(a, b); nn <- sum(t)
  s <- sum(choose(t, 2)); ai <- sum(choose(rowSums(t), 2)); bj <- sum(choose(colSums(t), 2))
  ex <- ai * bj / choose(nn, 2); (s - ex) / (0.5 * (ai + bj) - ex)
}

#' Multiple Correspondence Analysis, from first principles (the reference).
#'
#' A transparent, dependency-free base-R implementation used purely as a
#' calibration reference. Specific MCA = SVD of the standardised residual matrix
#' restricted to the active (>= min_n) categories, using the full margins.
#'
#' @param data data.frame of categorical columns.
#' @param active character vector of active variable names.
#' @param min_n drop categories with fewer than min_n observations (specific MCA).
#' @return list(lam, coord, contrib, cos2, mass) for the active categories.
#' @export
mca_reference <- function(data, active, min_n = 0) {
  fin <- as.data.frame(data, stringsAsFactors = FALSE)
  # 1. disjunctive (indicator) matrix Z: one 0/1 column per category
  Z0 <- do.call(cbind, lapply(active, function(v) {
    f <- factor(fin[[v]]); m <- stats::model.matrix(~0 + f); colnames(m) <- paste0(v, "=", levels(f)); m }))
  # 2. correspondence matrix P and its margins
  Ntot <- sum(Z0); P <- Z0 / Ntot; r <- rowSums(P); cm0 <- colSums(P)
  # 3. standardised residual matrix S = D_r^-1/2 (P - r c^T) D_c^-1/2
  S <- (P - outer(r, cm0)) / sqrt(outer(r, cm0))
  # 4. keep active categories (specific MCA), SVD, eigenvalues = singular values^2
  act <- colSums(Z0) >= min_n
  sv <- svd(S[, act]); cm <- cm0[act]; lam <- sv$d^2
  # 5. category principal coordinates G, contributions (%), squared cosines
  G <- (sv$v * rep(sv$d, each = sum(act))) / sqrt(cm); rownames(G) <- colnames(Z0)[act]
  ctr  <- sweep(sweep(G^2, 1, cm, "*"), 2, lam, "/") * 100
  cos2 <- G^2 / rowSums(G^2)
  list(lam = lam, coord = G, contrib = ctr, cos2 = cos2, mass = cm)
}

# align every column's sign to a reference (MCA axes are arbitrary up to reflection)
.sign_align <- function(M, ref, K) {
  sh <- intersect(rownames(M), rownames(ref))
  s <- sapply(1:K, function(d) sign(sum(ref[sh, d] * M[sh, d])))
  M[, 1:K] <- sweep(M[, 1:K, drop = FALSE], 2, s, "*"); M
}

#' Calibrate a `categorical` fit against the reference and FactoMineR.
#'
#' Recomputes the same specific MCA two independent ways and lines up every
#' number with the differences ranked most-severe first. If everything is
#' correct the maximum absolute difference is ~1e-13 (machine precision).
#'
#' @param fit an object returned by `categorical::mca_run()`.
#' @param dims number of dimensions to compare (default 3).
#' @return list(compare = ranked difference table, summary = per-metric max/mean,
#'   hcpc_ari = ARI of the fit's clusters vs FactoMineR HCPC).
#' @export
calibrate <- function(fit, dims = 3) {
  if (!requireNamespace("FactoMineR", quietly = TRUE)) stop("install.packages('FactoMineR')")
  active <- fit$active; fin <- fit$data; K <- min(dims, fit$ndim)

  # --- reference (from scratch) ---
  ref <- mca_reference(fin, active, min_n = fit$call$min_n)

  # --- FactoMineR (specific MCA via excl of the same dropped categories) ---
  facdf <- as.data.frame(lapply(active, function(v)
    factor(paste0(v, "=", fin[[v]]), levels = paste0(v, "=", sort(unique(fin[[v]]))))))
  names(facdf) <- active
  allcats  <- unlist(lapply(facdf, levels), use.names = FALSE)
  excl_idx <- if (length(fit$dropped)) match(fit$dropped, allcats) else NULL
  mca <- FactoMineR::MCA(facdf, excl = excl_idx, ncp = 5, graph = FALSE)

  # --- our fit's numbers ---
  Go <- fit$coords; lam_o <- fit$lam; cm_o <- fit$mass
  ctr_o  <- sweep(sweep(Go^2, 1, cm_o, "*"), 2, lam_o, "/") * 100
  cos2_o <- Go^2 / rowSums(Go^2)

  # align everything to the reference sign convention
  shared <- Reduce(intersect, list(rownames(ref$coord), rownames(Go), rownames(mca$var$coord)))
  refC <- ref$coord[shared, , drop = FALSE]
  catC <- .sign_align(Go[shared, , drop = FALSE], refC, K)
  fmC  <- .sign_align(mca$var$coord[shared, , drop = FALSE], refC, K)

  row <- function(metric, item, refv, catv, fmv) {
    m <- pmax(abs(refv - catv), abs(refv - fmv), abs(catv - fmv))
    data.frame(metric, item, reference = refv, categorical = catv, factominer = fmv, max_abs_diff = m) }
  Ke <- min(length(ref$lam), length(lam_o), length(mca$eig[, 1]))
  cmp <- rbind(
    row("eigenvalue", paste0("Dim", 1:Ke), ref$lam[1:Ke], lam_o[1:Ke], mca$eig[1:Ke, 1]),
    do.call(rbind, lapply(1:K, function(d) row("coord",    paste0(shared, " | D", d), refC[, d],            catC[, d],           fmC[, d]))),
    do.call(rbind, lapply(1:K, function(d) row("contrib%", paste0(shared, " | D", d), ref$contrib[shared, d], ctr_o[shared, d],  mca$var$contrib[shared, d]))),
    do.call(rbind, lapply(1:K, function(d) row("cos2",     paste0(shared, " | D", d), ref$cos2[shared, d],    cos2_o[shared, d], mca$var$cos2[shared, d])))
  )
  cmp <- cmp[order(-cmp$max_abs_diff), ]
  summ <- stats::aggregate(max_abs_diff ~ metric, cmp, function(x) c(max = max(x), mean = mean(x), n = length(x)))

  hc <- FactoMineR::HCPC(mca, nb.clust = fit$call$k, consol = TRUE, graph = FALSE)
  fm_cl <- as.integer(hc$data.clust[as.character(seq_len(fit$n)), "clust"])
  list(compare = cmp, summary = summ, hcpc_ari = round(.ari(as.integer(fit$clusters), fm_cl), 3))
}

#' Descriptive summary of a calibration: overall stats, per-metric, top discrepancies.
#'
#' @param cal  the list returned by `calibrate()`.
#' @param top  number of largest discrepancies to list.
#' @param tol  agreement tolerance for the "within tolerance" count.
#' @return list(overall = data.frame, by_metric = data.frame, top = data.frame).
#' @export
calibration_report <- function(cal, top = 5, tol = 1e-8) {
  cmp <- cal$compare; d <- cmp$max_abs_diff
  e <- function(x) formatC(x, format = "e", digits = 2)
  overall <- data.frame(
    Statistic = c("Numbers checked", "Max |diff|", "Mean |diff|", "Median |diff|",
                  sprintf("N exceeding %.0e", tol), "% within tolerance", "HCPC ARI"),
    Value = c(as.character(nrow(cmp)), e(max(d)), e(mean(d)), e(stats::median(d)),
              as.character(sum(d > tol)), paste0(round(100 * mean(d <= tol), 2), "%"),
              as.character(cal$hcpc_ari)),
    check.names = FALSE)
  by_metric <- do.call(rbind, lapply(split(cmp, cmp$metric), function(s)
    data.frame(Metric = s$metric[1], N = nrow(s), "Max |diff|" = signif(max(s$max_abs_diff), 3),
               "Mean |diff|" = signif(mean(s$max_abs_diff), 3), check.names = FALSE)))
  top_tab <- utils::head(cmp[order(-cmp$max_abs_diff), ], top)
  list(overall = overall, by_metric = by_metric, top = top_tab)
}
