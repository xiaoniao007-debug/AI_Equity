# ==============================================================================
# scripts/lib_pisa_stats.R
# Reusable, vectorized PISA 2025 statistical engine (data.table + Matrix + base)
# Implements:
#   1. pisa_brr_mean()       : Weighted mean/proportion + exact Fay-BRR SE
#   2. pisa_pv_brr_fe()      : Fast weighted Within-School FE (or OLS if fe_col=NULL)
#                              with exact 10-PV Rubin's Rules + 80 Fay-BRR SEs
#   3. pisa_oaxaca_blinder() : Twofold pooled Oaxaca-Blinder decomposition + Fay-BRR SEs
#   4. pisa_fairlie()        : Fairlie (2005/2017) nonlinear logit decomposition + Fay-BRR SEs
#   5. oster_delta()         : Oster (2019) selection-on-unobservables delta & beta*
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

# Internal helper: resolve replicate weight matrix (optionally senate-scaled by country)
.get_weight_matrices <- function(dt, w_col, rep_prefix, n_rep, senate_cnt_col = NULL, senate_target = 5000) {
  rep_cols <- paste0(rep_prefix, seq_len(n_rep))
  missing_cols <- setdiff(c(w_col, rep_cols), names(dt))
  if (length(missing_cols) > 0L) {
    stop("Missing weight columns: ", paste(head(missing_cols, 5L), collapse = ", "))
  }
  w0 <- as.numeric(dt[[w_col]])
  Wrep <- as.matrix(dt[, ..rep_cols])
  storage.mode(Wrep) <- "double"

  if (!is.null(senate_cnt_col)) {
    if (!senate_cnt_col %in% names(dt)) {
      stop("senate_cnt_col not found: ", senate_cnt_col)
    }
    cnt_vec <- dt[[senate_cnt_col]]
    cnt_fac <- match(cnt_vec, unique(cnt_vec))
    G <- max(cnt_fac)
    S_cnt <- sparseMatrix(i = cnt_fac, j = seq_along(cnt_fac), x = 1, dims = c(G, length(cnt_fac)))
    # Scale main weight and each replicate weight so each country sums to senate_target
    s0 <- as.numeric(S_cnt %*% w0)
    scale0 <- ifelse(s0 > 0, senate_target / s0, 0)
    w0 <- w0 * scale0[cnt_fac]

    Srep <- as.matrix(S_cnt %*% Wrep) # G x n_rep
    scale_rep <- ifelse(Srep > 0, senate_target / Srep, 0)
    Wrep <- Wrep * scale_rep[cnt_fac, , drop = FALSE]
  } else if (identical(w_col, "SENWT") && identical(rep_prefix, "W_FSTURWT")) {
    # Guard against SENWT (senate-scaled) vs W_FSTURWT (population-scaled) mismatch
    if ("W_FSTUWT" %in% names(dt)) {
      w_pop <- as.numeric(dt[["W_FSTUWT"]])
      sen_ratio <- ifelse(!is.na(w_pop) & w_pop > 0, w0 / w_pop, 0)
      Wrep <- Wrep * sen_ratio
    } else {
      stop(
        "w_col='SENWT' cannot be paired with population-scaled rep_prefix='W_FSTURWT' ",
        "without 'W_FSTUWT' or senate_cnt_col='CNT'."
      )
    }
  }
  list(w0 = w0, Wrep = Wrep)
}

# Internal helper: safe symmetric linear solve
.safe_solve <- function(A, B) {
  tryCatch(
    solve(A, B),
    error = function(e) qr.solve(A, B)
  )
}

# ------------------------------------------------------------------------------
# 1. pisa_brr_mean: Weighted mean / proportion + exact Fay-BRR SE
# ------------------------------------------------------------------------------
pisa_brr_mean <- function(
    dt,
    y_col,
    w_col = "W_FSTUWT",
    rep_prefix = "W_FSTURWT",
    n_rep = 80L,
    fay = 0.5,
    by = NULL,
    senate_cnt_col = NULL) {
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  if (!y_col %in% names(dt)) stop("y_col not found: ", y_col)
  rep_cols <- paste0(rep_prefix, seq_len(n_rep))

  calc_one <- function(sub_dt) {
    y <- as.numeric(sub_dt[[y_col]])
    w0_raw <- as.numeric(sub_dt[[w_col]])
    keep <- !is.na(y) & !is.na(w0_raw) & w0_raw > 0
    if (sum(keep) == 0L) {
      return(list(
        mean = NA_real_, se = NA_real_,
        ci_low = NA_real_, ci_high = NA_real_,
        n_obs = 0L, sum_w = 0
      ))
    }
    sub_k <- sub_dt[keep]
    y <- as.numeric(sub_k[[y_col]])
    wm <- .get_weight_matrices(sub_k, w_col, rep_prefix, n_rep, senate_cnt_col = senate_cnt_col)
    w0 <- wm$w0
    Wrep <- wm$Wrep

    sw0 <- sum(w0)
    theta0 <- sum(w0 * y) / sw0
    num_r <- as.numeric(crossprod(Wrep, y))
    den_r <- colSums(Wrep)
    theta_r <- num_r / den_r

    se <- sqrt(mean((theta_r - theta0)^2) / (1 - fay)^2)
    list(
      mean = theta0,
      se = se,
      ci_low = theta0 - 1.96 * se,
      ci_high = theta0 + 1.96 * se,
      n_obs = length(y),
      sum_w = sw0
    )
  }

  if (is.null(by)) {
    res <- as.data.table(calc_one(dt))
    return(res)
  } else {
    # If senate_cnt_col is requested with `by`, compute global senate weights first
    if (!is.null(senate_cnt_col)) {
      dt_work <- copy(dt[, unique(c(y_col, w_col, rep_cols, by, senate_cnt_col)), with = FALSE])
      wm <- .get_weight_matrices(dt_work, w_col, rep_prefix, n_rep, senate_cnt_col = senate_cnt_col)
      dt_work[, (w_col) := wm$w0]
      for (r in seq_len(n_rep)) dt_work[, (rep_cols[r]) := wm$Wrep[, r]]
      return(dt_work[, calc_one(.SD), by = by])
    } else {
      return(dt[, calc_one(.SD), by = by])
    }
  }
}

# ------------------------------------------------------------------------------
# 2. pisa_pv_brr_fe: Fast weighted Within-School FE (or OLS) with exact
#    Rubin's Rules (10 PVs) + Fay-BRR (80 replicate weights)
# ------------------------------------------------------------------------------
pisa_pv_brr_fe <- function(
    dt,
    pv_prefix,
    x_cols,
    fe_col = "CNTSCHID",
    w_col = "W_FSTUWT",
    rep_prefix = "W_FSTURWT",
    n_pv = 10L,
    n_rep = 80L,
    fay = 0.5,
    senate_cnt_col = NULL) {
  if (!is.data.table(dt)) dt <- as.data.table(dt)

  # Resolve outcome PV columns (supports "SCIE" -> PV1SCIE..PV10SCIE, or single outcome column when n_pv == 1)
  if (n_pv == 1L && pv_prefix %in% names(dt)) {
    pv_cols <- pv_prefix
  } else {
    pv_cols <- paste0("PV", seq_len(n_pv), pv_prefix)
    if (!all(pv_cols %in% names(dt))) {
      stop("Missing PV columns for prefix '", pv_prefix, "': ", paste(setdiff(pv_cols, names(dt)), collapse = ", "))
    }
  }

  # Detect whether any x_col varies across PVs via "{pv}" placeholder (e.g. "PV{pv}CPPK")
  pv_x_mask <- grepl("\\{pv\\}", x_cols)
  has_pv_x <- any(pv_x_mask)
  if (has_pv_x) {
    all_x_needed <- unique(unlist(lapply(x_cols, function(xc) {
      if (grepl("\\{pv\\}", xc)) vapply(seq_len(n_pv), function(m) sub("\\{pv\\}", m, xc), character(1)) else xc
    })))
  } else {
    all_x_needed <- x_cols
  }

  req_cols <- unique(c(pv_cols, all_x_needed, w_col, paste0(rep_prefix, seq_len(n_rep)), fe_col, senate_cnt_col))
  miss <- setdiff(req_cols, names(dt))
  if (length(miss) > 0L) stop("Missing columns in dt: ", paste(head(miss, 8L), collapse = ", "))

  # Complete-case mask on outcome, covariates, FE, and positive main weight
  check_cols <- unique(c(pv_cols, all_x_needed, w_col, fe_col))
  keep <- complete.cases(dt[, ..check_cols]) & (as.numeric(dt[[w_col]]) > 0)
  sub <- dt[keep]

  # Drop singleton FE groups (< 2 observations)
  use_fe <- !is.null(fe_col)
  if (use_fe) {
    fe_counts <- sub[, .N, by = fe_col]
    valid_fe <- fe_counts[N >= 2L][[fe_col]]
    sub <- sub[get(fe_col) %in% valid_fe]
  }

  n_obs <- nrow(sub)
  if (n_obs == 0L) stop("No valid observations remain after dropping NAs/singletons.")

  wm <- .get_weight_matrices(sub, w_col, rep_prefix, n_rep, senate_cnt_col = senate_cnt_col)
  w0 <- wm$w0
  Wrep <- wm$Wrep
  sw0_tot <- sum(w0)

  Y_raw <- as.matrix(sub[, ..pv_cols])
  storage.mode(Y_raw) <- "double"
  # Center Y globally by w0 grand mean for numerical stability
  y_gmean <- as.numeric(crossprod(w0, Y_raw)) / sw0_tot
  Y <- sweep(Y_raw, 2L, y_gmean, "-")

  if (use_fe) {
    fe_vec <- sub[[fe_col]]
    fe_idx <- match(fe_vec, unique(fe_vec))
    n_fe <- max(fe_idx)
    S <- sparseMatrix(i = fe_idx, j = seq_len(n_obs), x = 1, dims = c(n_fe, n_obs))
  } else {
    n_fe <- 0L
    S <- NULL
  }

  p <- length(x_cols)
  term_names <- x_cols

  # Helper: solve weighted FE (or OLS with intercept) for a given X (n x p), Ymat (n x M), and weight vector w
  solve_weighted <- function(Xmat, Ymat, w_vec) {
    if (use_fe) {
      sw_g <- as.numeric(S %*% w_vec)
      inv_sw <- ifelse(sw_g > 0, 1 / sw_g, 0)
      XW <- Xmat * w_vec
      YW <- Ymat * w_vec
      muX <- as.matrix(S %*% XW) * inv_sw
      muY <- as.matrix(S %*% YW) * inv_sw
      XtWX <- crossprod(Xmat, XW) - crossprod(muX, muX * sw_g)
      XtWY <- crossprod(Xmat, YW) - crossprod(muX, muY * sw_g)
      beta_mat <- .safe_solve(XtWX, XtWY)
      list(beta = beta_mat, XtWY = XtWY, sw_g = sw_g, muY = muY, YW = YW)
    } else {
      Xd <- cbind(1, Xmat)
      XW <- Xd * w_vec
      YW <- Ymat * w_vec
      XtWX <- crossprod(Xd, XW)
      XtWY <- crossprod(Xd, YW)
      beta_full <- .safe_solve(XtWX, XtWY)
      list(beta = beta_full[-1L, , drop = FALSE], beta_full = beta_full, XtWY = XtWY, YW = YW)
    }
  }

  beta0_mat <- matrix(NA_real_, nrow = p, ncol = n_pv)
  # beta_rep_arr: p x n_pv x n_rep
  beta_rep_arr <- array(NA_real_, dim = c(p, n_pv, n_rep))
  r2_pvs <- numeric(n_pv)

  if (!has_pv_x) {
    # Fast path: X is identical across all M PVs -> factor XtWX ONCE per replicate!
    X_raw <- as.matrix(sub[, ..x_cols])
    storage.mode(X_raw) <- "double"
    x_gmean <- as.numeric(crossprod(w0, X_raw)) / sw0_tot
    X <- sweep(X_raw, 2L, x_gmean, "-")

    fit0 <- solve_weighted(X, Y, w0)
    beta0_mat <- fit0$beta

    # Compute exact weighted within-FE (or OLS) R^2 per PV
    if (use_fe) {
      tss_vec <- colSums(Y * fit0$YW) - colSums(fit0$muY * (fit0$muY * fit0$sw_g))
      ess_vec <- colSums(beta0_mat * fit0$XtWY)
      r2_pvs <- ess_vec / tss_vec
    } else {
      tss_vec <- colSums(Y * fit0$YW)
      ess_vec <- colSums(fit0$beta_full * fit0$XtWY)
      r2_pvs <- ess_vec / tss_vec
    }

    for (r in seq_len(n_rep)) {
      fit_r <- solve_weighted(X, Y, Wrep[, r])
      beta_rep_arr[, , r] <- fit_r$beta
    }
  } else {
    # PV-varying covariate path (e.g., PV{pv}CPPK paired with PV{pv}CMPS)
    for (m in seq_len(n_pv)) {
      xm_cols <- vapply(x_cols, function(xc) if (grepl("\\{pv\\}", xc)) sub("\\{pv\\}", m, xc) else xc, character(1))
      X_raw <- as.matrix(sub[, ..xm_cols])
      storage.mode(X_raw) <- "double"
      x_gmean <- as.numeric(crossprod(w0, X_raw)) / sw0_tot
      X <- sweep(X_raw, 2L, x_gmean, "-")
      Ym <- Y[, m, drop = FALSE]

      fit0 <- solve_weighted(X, Ym, w0)
      beta0_mat[, m] <- as.numeric(fit0$beta)

      if (use_fe) {
        tss_m <- sum(Ym * fit0$YW) - sum(fit0$muY * (fit0$muY * fit0$sw_g))
        ess_m <- sum(fit0$beta * fit0$XtWY)
        r2_pvs[m] <- ess_m / tss_m
      } else {
        tss_m <- sum(Ym * fit0$YW)
        ess_m <- sum(fit0$beta_full * fit0$XtWY)
        r2_pvs[m] <- ess_m / tss_m
      }

      for (r in seq_len(n_rep)) {
        fit_r <- solve_weighted(X, Ym, Wrep[, r])
        beta_rep_arr[, m, r] <- as.numeric(fit_r$beta)
      }
    }
  }

  # Exact Rubin's Rules + Fay-BRR variance combination
  beta_bar <- rowMeans(beta0_mat)
  if (n_pv > 1L) {
    v_imp <- apply(beta0_mat, 1L, stats::var)
  } else {
    v_imp <- rep(0, p)
  }

  # Sampling variance averaged across all M PVs: (1/M) sum_m [ (1 / (R*(1-fay)^2)) sum_r (b_mr - b_m0)^2 ]
  v_samp <- numeric(p)
  denom_fay <- (1 - fay)^2
  for (j in seq_len(p)) {
    v_samp_m <- numeric(n_pv)
    for (m in seq_len(n_pv)) {
      v_samp_m[m] <- mean((beta_rep_arr[j, m, ] - beta0_mat[j, m])^2) / denom_fay
    }
    v_samp[j] <- mean(v_samp_m)
  }

  v_tot <- v_samp + (1 + 1 / n_pv) * v_imp
  se_tot <- sqrt(v_tot)
  se_samp <- sqrt(v_samp)
  se_imp <- sqrt(v_imp)
  t_stat <- beta_bar / se_tot
  p_val <- 2 * stats::pnorm(-abs(t_stat))

  data.table(
    term = term_names,
    beta = beta_bar,
    se = se_tot,
    se_samp = se_samp,
    se_imp = se_imp,
    t = t_stat,
    p = p_val,
    n_obs = n_obs,
    n_fe = n_fe,
    r2_within = mean(r2_pvs)
  )
}

# ------------------------------------------------------------------------------
# 3. pisa_oaxaca_blinder: Twofold pooled Oaxaca-Blinder decomposition + Fay-BRR
#    Pooled reference model includes group indicator (Jann 2008 / Fortin et al. 2011)
#    Gap = mean(Y | group==1) - mean(Y | group==0)
# ------------------------------------------------------------------------------
pisa_oaxaca_blinder <- function(
    dt,
    y_col,
    group_col,
    x_blocks,
    w_col = "W_FSTUWT",
    rep_prefix = "W_FSTURWT",
    n_rep = 80L,
    fay = 0.5,
    senate_cnt_col = NULL) {
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  if (!is.list(x_blocks) || is.null(names(x_blocks))) {
    stop("x_blocks must be a named list of character vectors.")
  }
  x_all <- unlist(x_blocks, use.names = FALSE)
  if (any(duplicated(x_all))) stop("Duplicate covariates across x_blocks.")

  req_cols <- unique(c(y_col, group_col, x_all, w_col, paste0(rep_prefix, seq_len(n_rep)), senate_cnt_col))
  miss <- setdiff(req_cols, names(dt))
  if (length(miss) > 0L) stop("Missing columns: ", paste(head(miss, 8L), collapse = ", "))

  check_cols <- unique(c(y_col, group_col, x_all, w_col))
  keep <- complete.cases(dt[, ..check_cols]) & (as.numeric(dt[[w_col]]) > 0) & (dt[[group_col]] %in% c(0, 1))
  sub <- dt[keep]
  n_obs <- nrow(sub)
  if (n_obs == 0L) stop("No valid observations for Oaxaca-Blinder.")

  y <- as.numeric(sub[[y_col]])
  g <- as.numeric(sub[[group_col]])
  idx1 <- which(g == 1)
  idx0 <- which(g == 0)
  if (length(idx1) == 0L || length(idx0) == 0L) stop("Both group==1 and group==0 must be non-empty.")

  X <- as.matrix(sub[, ..x_all])
  storage.mode(X) <- "double"
  Xd <- cbind(1, X, g)
  p <- ncol(X)

  block_names <- names(x_blocks)
  block_idx <- lapply(x_blocks, function(cols) match(cols, x_all))

  wm <- .get_weight_matrices(sub, w_col, rep_prefix, n_rep, senate_cnt_col = senate_cnt_col)
  w0 <- wm$w0
  Wrep <- wm$Wrep

  decomp_one <- function(w) {
    w1 <- w[idx1]
    w0g <- w[idx0]
    sw1 <- sum(w1)
    sw0 <- sum(w0g)

    y1 <- sum(w1 * y[idx1]) / sw1
    y0 <- sum(w0g * y[idx0]) / sw0
    raw_gap <- y1 - y0

    # Pooled OLS with group dummy: Y = a + X*beta* + gamma*G + e
    XW <- Xd * w
    beta_pool <- as.numeric(.safe_solve(crossprod(Xd, XW), crossprod(Xd, y * w)))
    b_x <- beta_pool[2L:(p + 1L)]

    xbar1 <- as.numeric(crossprod(w1, X[idx1, , drop = FALSE])) / sw1
    xbar0 <- as.numeric(crossprod(w0g, X[idx0, , drop = FALSE])) / sw0
    dx <- xbar1 - xbar0

    block_contrib <- vapply(block_idx, function(ii) sum(dx[ii] * b_x[ii]), numeric(1))
    explained <- sum(block_contrib)
    unexplained <- raw_gap - explained

    c(
      mean_g1 = y1,
      mean_g0 = y0,
      raw_gap = raw_gap,
      explained_total = explained,
      unexplained_total = unexplained,
      block_contrib
    )
  }

  est0 <- decomp_one(w0)
  K <- length(est0)
  est_rep <- matrix(NA_real_, nrow = K, ncol = n_rep)
  for (r in seq_len(n_rep)) {
    est_rep[, r] <- decomp_one(Wrep[, r])
  }

  se_vec <- sqrt(rowMeans((est_rep - est0)^2) / (1 - fay)^2)
  raw_gap0 <- est0[["raw_gap"]]
  share_vec <- if (abs(raw_gap0) > 1e-12) est0 / raw_gap0 else rep(NA_real_, K)
  names(share_vec) <- names(est0)
  share_vec[c("mean_g1", "mean_g0")] <- NA_real_

  # BRR SE for shares
  gap_rep <- est_rep[which(names(est0) == "raw_gap"), ]
  share_rep <- sweep(est_rep, 2L, gap_rep, "/")
  share_se <- sqrt(rowMeans((share_rep - share_vec)^2) / (1 - fay)^2)
  names(share_se) <- names(est0)
  share_se[c("mean_g1", "mean_g0")] <- NA_real_

  t_stat <- est0 / se_vec
  p_val <- 2 * stats::pnorm(-abs(t_stat))

  data.table(
    component = names(est0),
    estimate = as.numeric(est0),
    se = as.numeric(se_vec),
    t = as.numeric(t_stat),
    p = as.numeric(p_val),
    share_of_gap = as.numeric(share_vec),
    share_se = as.numeric(share_se),
    n_obs = n_obs,
    n_g1 = length(idx1),
    n_g0 = length(idx0)
  )
}

# ------------------------------------------------------------------------------
# 4. pisa_fairlie: Fairlie (2005/2017) nonlinear logit decomposition + Fay-BRR
#    Uses pooled logit coefficients (with group dummy) + weighted-quantile
#    rank matching averaged over randomized block orderings so block shares
#    sum identically to total explained gap.
# ------------------------------------------------------------------------------
pisa_fairlie <- function(
    dt,
    y_col,
    group_col,
    x_blocks,
    w_col = "W_FSTUWT",
    rep_prefix = "W_FSTURWT",
    n_rep = 80L,
    fay = 0.5,
    n_orderings = 24L,
    n_quantiles = 1000L,
    seed = 42L,
    senate_cnt_col = NULL) {
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  if (!is.list(x_blocks) || is.null(names(x_blocks))) {
    stop("x_blocks must be a named list of character vectors.")
  }
  x_all <- unlist(x_blocks, use.names = FALSE)
  if (any(duplicated(x_all))) stop("Duplicate covariates across x_blocks.")

  req_cols <- unique(c(y_col, group_col, x_all, w_col, paste0(rep_prefix, seq_len(n_rep)), senate_cnt_col))
  miss <- setdiff(req_cols, names(dt))
  if (length(miss) > 0L) stop("Missing columns: ", paste(head(miss, 8L), collapse = ", "))

  check_cols <- unique(c(y_col, group_col, x_all, w_col))
  keep <- complete.cases(dt[, ..check_cols]) &
    (as.numeric(dt[[w_col]]) > 0) &
    (dt[[group_col]] %in% c(0, 1)) &
    (dt[[y_col]] %in% c(0, 1))
  sub <- dt[keep]
  n_obs <- nrow(sub)
  if (n_obs == 0L) stop("No valid observations for Fairlie decomposition.")

  y <- as.numeric(sub[[y_col]])
  g <- as.numeric(sub[[group_col]])
  idx1 <- which(g == 1)
  idx0 <- which(g == 0)
  if (length(idx1) == 0L || length(idx0) == 0L) stop("Both group==1 and group==0 must be non-empty.")

  X <- as.matrix(sub[, ..x_all])
  storage.mode(X) <- "double"
  Xd <- cbind(1, X, g)
  p <- ncol(X)
  B <- length(x_blocks)
  block_names <- names(x_blocks)
  block_idx <- lapply(x_blocks, function(cols) match(cols, x_all))

  # Pre-generate deterministic block orderings (path-independent Fairlie averaging)
  set.seed(seed)
  if (B <= 4L && factorial(B) <= n_orderings) {
    # Use all exact permutations when B <= 4 (e.g., 4! = 24)
    perms_rec <- function(v) {
      if (length(v) == 1L) return(list(v))
      out <- list()
      for (i in seq_along(v)) {
        for (sub_p in perms_rec(v[-i])) out[[length(out) + 1L]] <- c(v[i], sub_p)
      }
      out
    }
    orderings <- perms_rec(seq_len(B))
  } else {
    orderings <- lapply(seq_len(n_orderings), function(k) sample.int(B))
  }
  n_ord <- length(orderings)

  wm <- .get_weight_matrices(sub, w_col, rep_prefix, n_rep, senate_cnt_col = senate_cnt_col)
  w0 <- wm$w0
  Wrep <- wm$Wrep

  # Helper: draw K weighted-quantile-matched indices sorted by linear predictor
  match_weighted_quantiles <- function(lp, w_grp, K) {
    ord <- order(lp)
    w_ord <- w_grp[ord]
    cdf <- cumsum(w_ord) / sum(w_ord)
    probs <- (seq_len(K) - 0.5) / K
    pos <- findInterval(probs, cdf) + 1L
    pos[pos > length(ord)] <- length(ord)
    ord[pos]
  }

  # Warm-start eta from main logit fit for fast BRR replicates
  eta_start <- NULL

  fairlie_one <- function(w) {
    # Normalize weights to mean 1 for glm.fit numerical stability (does not change point estimates)
    w_norm <- w / mean(w)
    fit <- suppressWarnings(stats::glm.fit(
      x = Xd, y = y, weights = w_norm,
      family = stats::binomial(), etastart = eta_start
    ))
    if (is.null(eta_start)) eta_start <<- fit$linear.predictors

    coef_all <- fit$coefficients
    coef_all[is.na(coef_all)] <- 0
    a0 <- coef_all[1L]
    b_x <- coef_all[2L:(p + 1L)]

    w1 <- w[idx1]
    w0g <- w[idx0]
    sw1 <- sum(w1)
    sw0 <- sum(w0g)

    y1 <- sum(w1 * y[idx1]) / sw1
    y0 <- sum(w0g * y[idx0]) / sw0
    raw_gap <- y1 - y0

    # Linear predictors using pooled beta* (without group dummy)
    lp1 <- a0 + as.numeric(X[idx1, , drop = FALSE] %*% b_x)
    lp0 <- a0 + as.numeric(X[idx0, , drop = FALSE] %*% b_x)
    p1_hat <- stats::plogis(lp1)
    p0_hat <- stats::plogis(lp0)

    mean_p1 <- sum(w1 * p1_hat) / sw1
    mean_p0 <- sum(w0g * p0_hat) / sw0
    explained_exact <- mean_p1 - mean_p0
    unexplained <- raw_gap - explained_exact

    # Weighted-quantile matching of group 1 and group 0 by predicted probability rank
    K <- min(n_quantiles, length(idx1), length(idx0))
    m1 <- match_weighted_quantiles(lp1, w1, K)
    m0 <- match_weighted_quantiles(lp0, w0g, K)

    X1_m <- X[idx1[m1], , drop = FALSE]
    X0_m <- X[idx0[m0], , drop = FALSE]

    # Precompute per-block linear contributions for matched pairs (K x B)
    L1 <- matrix(0, nrow = K, ncol = B)
    L0 <- matrix(0, nrow = K, ncol = B)
    for (b in seq_len(B)) {
      ii <- block_idx[[b]]
      L1[, b] <- as.numeric(X1_m[, ii, drop = FALSE] %*% b_x[ii])
      L0[, b] <- as.numeric(X0_m[, ii, drop = FALSE] %*% b_x[ii])
    }

    # Sequential counterfactual replacement averaged over orderings
    block_raw <- numeric(B)
    for (ord_b in orderings) {
      cur_lp <- a0 + rowSums(L1)
      cur_p <- mean(stats::plogis(cur_lp))
      for (b in ord_b) {
        next_lp <- cur_lp - L1[, b] + L0[, b]
        next_p <- mean(stats::plogis(next_lp))
        block_raw[b] <- block_raw[b] + (cur_p - next_p)
        cur_lp <- next_lp
        cur_p <- next_p
      }
    }
    block_raw <- block_raw / n_ord

    # Tiny finite-K rescaling so sum(block_contrib) == explained_exact identically
    s_blk <- sum(block_raw)
    if (abs(s_blk) > 1e-12) {
      block_contrib <- block_raw * (explained_exact / s_blk)
    } else {
      block_contrib <- block_raw
    }
    names(block_contrib) <- block_names

    c(
      mean_g1 = y1,
      mean_g0 = y0,
      raw_gap = raw_gap,
      explained_total = explained_exact,
      unexplained_total = unexplained,
      block_contrib
    )
  }

  est0 <- fairlie_one(w0)
  K_out <- length(est0)
  est_rep <- matrix(NA_real_, nrow = K_out, ncol = n_rep)
  for (r in seq_len(n_rep)) {
    est_rep[, r] <- fairlie_one(Wrep[, r])
  }

  se_vec <- sqrt(rowMeans((est_rep - est0)^2) / (1 - fay)^2)
  raw_gap0 <- est0[["raw_gap"]]
  share_vec <- if (abs(raw_gap0) > 1e-12) est0 / raw_gap0 else rep(NA_real_, K_out)
  names(share_vec) <- names(est0)
  share_vec[c("mean_g1", "mean_g0")] <- NA_real_

  gap_rep <- est_rep[which(names(est0) == "raw_gap"), ]
  share_rep <- sweep(est_rep, 2L, gap_rep, "/")
  share_se <- sqrt(rowMeans((share_rep - share_vec)^2) / (1 - fay)^2)
  names(share_se) <- names(est0)
  share_se[c("mean_g1", "mean_g0")] <- NA_real_

  t_stat <- est0 / se_vec
  p_val <- 2 * stats::pnorm(-abs(t_stat))

  data.table(
    component = names(est0),
    estimate = as.numeric(est0),
    se = as.numeric(se_vec),
    t = as.numeric(t_stat),
    p = as.numeric(p_val),
    share_of_gap = as.numeric(share_vec),
    share_se = as.numeric(share_se),
    n_obs = n_obs,
    n_g1 = length(idx1),
    n_g0 = length(idx0)
  )
}

# ------------------------------------------------------------------------------
# 5. oster_delta: Oster (2019, JBES) selection-on-unobservables bound delta
#    and bias-adjusted beta* (at delta = 1)
# ------------------------------------------------------------------------------
oster_delta <- function(
    beta_short,
    r2_short,
    beta_long,
    r2_long,
    r2_max_mult = 1.3,
    beta_target = 0) {
  r2_max <- min(1, r2_max_mult * r2_long)
  dr2_obs <- r2_long - r2_short
  dr2_unobs <- r2_max - r2_long
  dbeta <- beta_short - beta_long

  if (is.na(dr2_obs) || dr2_obs <= 0) {
    delta <- NA_real_
    beta_star <- NA_real_
  } else if (dr2_unobs <= 0) {
    delta <- Inf
    beta_star <- beta_long
  } else if (abs(dbeta) < 1e-15) {
    delta <- Inf
    beta_star <- beta_long
  } else {
    delta <- ((beta_long - beta_target) * dr2_obs) / (dbeta * dr2_unobs)
    beta_star <- beta_long - dbeta * (dr2_unobs / dr2_obs)
  }

  list(
    delta = delta,
    beta_star_d1 = beta_star,
    r2_max = r2_max,
    beta_short = beta_short,
    r2_short = r2_short,
    beta_long = beta_long,
    r2_long = r2_long,
    r2_max_mult = r2_max_mult,
    beta_target = beta_target
  )
}
