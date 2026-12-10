# =========================================================================== #
# Kalman Filtering, GMKF, and Filtering API for SV(p) Models
# =========================================================================== #


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #

#' Solve Discrete Lyapunov Equation
#'
#' Solves X = F X t(F) + Q for X using the vectorization approach.
#'
#' @param F_mat Square matrix.
#' @param Q Square matrix (same dimensions as \code{F_mat}).
#' @return Solution matrix \code{X}.
#' @keywords internal
solve_lyapunov_discrete <- function(F_mat, Q) {
  solve_lyapunov_discrete_cpp(F_mat, Q)
}

#' CDF of Standardized GED
#'
#' Computes the CDF of the standardized GED(\eqn{\nu}) distribution with
#' unit variance.
#'
#' @param u Numeric vector. Evaluation points.
#' @param nu Numeric. GED shape parameter (\eqn{\nu > 0}).
#' @return Numeric vector of probabilities.
#' @keywords internal
pged_std <- function(u, nu) {
  a <- exp(0.5 * (lgamma(1 / nu) - lgamma(3 / nu)))
  ifelse(u >= 0,
         0.5 + 0.5 * pgamma((u / a)^nu, shape = 1 / nu),
         0.5 - 0.5 * pgamma((-u / a)^nu, shape = 1 / nu))
}


# --------------------------------------------------------------------------- #
# Measurement noise density functions (for verification and future BPF)
# --------------------------------------------------------------------------- #

#' Density of Centered log-F(1,nu) Measurement Noise (Student-t)
#'
#' @param y Numeric vector. Evaluation points (centered: E[eps] = 0).
#' @param nu Numeric. Student-t degrees of freedom.
#' @return Density values.
#' @keywords internal
density_eps_t <- function(y, nu) {
  mu_bar <- digamma(0.5) - digamma(nu / 2) + log(nu)
  x <- y + mu_bar
  log_dens <- -0.5 * log(nu) - lbeta(0.5, nu / 2) +
    x / 2 - ((1 + nu) / 2) * log(1 + exp(x) / nu)
  exp(log_dens)
}

#' Density of Centered log-GED^2 Measurement Noise
#'
#' @param y Numeric vector. Evaluation points (centered: E[eps] = 0).
#' @param nu Numeric. GED shape parameter.
#' @return Density values.
#' @keywords internal
density_eps_ged <- function(y, nu) {
  a <- exp(0.5 * (lgamma(1 / nu) - lgamma(3 / nu)))
  mu_bar_g <- (2 / nu) * digamma(1 / nu) + lgamma(1 / nu) - lgamma(3 / nu)
  x <- y + mu_bar_g
  u_abs <- exp(x / 2)
  log_dens <- log(nu) - log(2) - log(a) - lgamma(1 / nu) -
    (u_abs / a)^nu + x / 2
  exp(log_dens)
}


# --------------------------------------------------------------------------- #
# KSC Gaussian Mixture Fitting
# --------------------------------------------------------------------------- #

# Evaluate `expr` while preserving the caller's global RNG stream. Package
# routines that seed an internal computation for reproducibility -- the
# fit_ksc_mixture() EM sample and the bootstrap particle filter -- must remain
# reproducible via their own `seed` argument WITHOUT resetting the user's
# ambient `.Random.seed` as a side effect. Such a reset silently corrupts
# callers that draw random numbers between calls (e.g. Monte Carlo loops that
# simulate a dataset, evaluate a filter/IC statistic, then simulate the next
# dataset from the ambient stream). Saves `.Random.seed` before evaluating and
# restores it on exit via `on.exit` (all paths, including errors); if no seed
# existed beforehand, removes the one the internal `set.seed()` created.
# Internal; not exported.
.with_preserved_seed <- function(expr) {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  } else {
    on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }, add = TRUE)
  }
  expr
}

#' Fit K-Component Gaussian Mixture to Measurement Noise Density
#'
#' Uses EM algorithm to approximate the measurement noise density with a
#' Gaussian mixture. For Gaussian SV, returns the pre-computed KSC (1998)
#' 7-component table.
#'
#' @param distribution Character: \code{"gaussian"}, \code{"student_t"}, or
#'   \code{"ged"}.
#' @param nu Numeric. Shape parameter (ignored for Gaussian).
#' @param K Integer. Number of mixture components. Default 7.
#' @param n_sample Integer. Sample size for EM fitting. Default 10000.
#' @param max_iter Integer. Maximum EM iterations. Default 500.
#' @param tol Numeric. Convergence tolerance. Default 1e-8.
#' @param seed Integer. Random seed. Default 42.
#' @return List with \code{weights}, \code{means}, \code{vars}, \code{nu},
#'   \code{distribution}.
#' @keywords internal
fit_ksc_mixture <- function(distribution = c("gaussian", "student_t", "ged"),
                            nu = NULL, K = 7, n_sample = 10000,
                            max_iter = 500, tol = 1e-8, seed = 42) {
  distribution <- match.arg(distribution)

  # Pre-computed KSC (1998) Table 4 for Gaussian (7 components)
  # These approximate the raw log(chi^2_1) density (mean ≈ -1.27, var ≈ pi^2/2)
  if (distribution == "gaussian" && K == 7) {
    w_ksc <- c(0.00730, 0.10556, 0.00002, 0.04395, 0.34001, 0.24566, 0.25750)
    w_ksc <- w_ksc / sum(w_ksc)  # normalize to sum exactly to 1
    return(list(
      weights = w_ksc,
      means   = c(-11.40039, -5.24321, -9.83726, 1.50746, -0.65098, 0.52478, -2.35859),
      vars    = c(5.79596, 2.61369, 5.17950, 0.16735, 0.64009, 0.34023, 1.26261),
      nu      = NULL,
      distribution = "gaussian"
    ))
  }

  # Generate large sample from exact density and fit the mixture. The internal
  # EM sample is seeded (via `seed`) for reproducibility of the returned
  # mixture, but the caller's ambient RNG stream is preserved around all
  # sampling so this function does not reset .Random.seed as a side effect.
  fit <- .with_preserved_seed({
    set.seed(seed)
    eps <- switch(distribution,
      gaussian = {
        log(rchisq(n_sample, 1)) - (digamma(0.5) + log(2))
      },
      student_t = {
        if (is.null(nu) || nu <= 0) stop("nu must be positive for Student-t.")
        mu_bar <- digamma(0.5) - digamma(nu / 2) + log(nu)
        log(rf(n_sample, 1, nu)) - mu_bar
      },
      ged = {
        if (is.null(nu) || nu <= 0) stop("nu must be positive for GED.")
        a <- exp(0.5 * (lgamma(1 / nu) - lgamma(3 / nu)))
        x_gam <- rgamma(n_sample, shape = 1 / nu, rate = 1)
        u <- sign(runif(n_sample) - 0.5) * a * x_gam^(1 / nu)
        mu_bar_g <- (2 / nu) * digamma(1 / nu) + lgamma(1 / nu) - lgamma(3 / nu)
        log(u^2 + 1e-300) - mu_bar_g
      }
    )

    # EM algorithm for K-component Gaussian mixture
    # Initialize with K-means-style quantile-based initialization
    breaks <- quantile(eps, probs = seq(0, 1, length.out = K + 1))
    m <- numeric(K)
    s2 <- numeric(K)
    q <- rep(1 / K, K)
    for (k in 1:K) {
      idx <- which(eps >= breaks[k] & eps < breaks[k + 1])
      if (k == K) idx <- which(eps >= breaks[k])
      if (length(idx) < 2) idx <- sample(length(eps), max(2, length(eps) %/% K))
      m[k] <- mean(eps[idx])
      s2[k] <- var(eps[idx])
      q[k] <- length(idx) / n_sample
    }

    # EM loop in C++ (returns sorted weights/means/vars)
    fit_ksc_em_cpp(eps = eps, init_m = m, init_s2 = s2, init_q = q,
                   max_iter = max_iter, tol = tol)
  })

  list(
    weights = fit$weights,
    means   = fit$means,
    vars    = fit$vars,
    nu      = nu,
    distribution = distribution
  )
}


# --------------------------------------------------------------------------- #
# Internal: extract filter parameters from model object
# --------------------------------------------------------------------------- #

.get_filter_params <- function(model) {
  phi <- model$phi
  p <- length(phi)
  delta_p <- if (is.null(model$rho) || is.na(model$rho)) 0 else model$rho
  sigma_y <- model$sigy
  sigma_v <- model$sigv

  # Measurement noise variance: distribution-specific sigma_eps^2
  sigeps_est <- isTRUE(model$sigeps_method == "estimated")
  if (inherits(model, "svp_t") && !is.null(model$v) && is.finite(model$v)) {
    sig_eps2 <- psigamma(0.5, 1) + psigamma(model$v / 2, 1)
  } else if (inherits(model, "svp_ged") && !is.null(model$v) && is.finite(model$v)) {
    sig_eps2 <- (2 / model$v)^2 * psigamma(1 / model$v, 1)
  } else if (sigeps_est) {
    sig_eps2 <- model$sigeps_nu^2
  } else {
    sig_eps2 <- (pi^2) / 2
  }

  # Measurement intercept mu_bar
  if (inherits(model, "svp_t") && !is.null(model$v) && is.finite(model$v)) {
    mu_bar <- digamma(0.5) - digamma(model$v / 2) + log(model$v)
  } else if (inherits(model, "svp_ged") && !is.null(model$v) && is.finite(model$v)) {
    mu_bar <- (2 / model$v) * digamma(1 / model$v) +
      lgamma(1 / model$v) - lgamma(3 / model$v)
  } else if (sigeps_est) {
    mu_bar <- model$mubar
  } else {
    mu_bar <- digamma(0.5) + log(2)
  }
  mu_intercept <- log(sigma_y^2) + mu_bar

  # Distribution name for GMKF
  dist_name <- if (inherits(model, "svp_t")) "student_t"
               else if (inherits(model, "svp_ged")) "ged"
               else "gaussian"

  list(phi = phi, p = p, delta_p = delta_p, sigma_y = sigma_y,
       sigma_v = sigma_v, sig_eps2 = sig_eps2,
       mu_intercept = mu_intercept, dist_name = dist_name,
       nu = if (!is.null(model$v)) model$v else NULL,
       mu = model$mu)
}


# --------------------------------------------------------------------------- #
# filter_svp() — Main user-facing filter function
# --------------------------------------------------------------------------- #

#' Filter Latent Volatility from an Estimated SV(p) Model
#'
#' Applies Kalman filtering (corrected or Gaussian mixture) and RTS smoothing
#' to extract the latent log-volatility process from an estimated SV(p) model.
#'
#' @param object An \code{"svp"}, \code{"svp_t"}, or \code{"svp_ged"} object
#'   from \code{\link{svp}}.
#' @param method Character. Filter method: \code{"corrected"} (default) for
#'   standard Kalman with distribution-specific \eqn{\sigma_\varepsilon^2(\nu)},
#'   \code{"mixture"} for the Gaussian Mixture Kalman Filter (GMKF), or
#'   \code{"particle"} for the Bootstrap Particle Filter (BPF).
#' @param mixture Character. Source of the GMKF measurement mixture (only
#'   used when \code{method = "mixture"}):
#'   \describe{
#'     \item{\code{"optimal"} (default)}{Precomputed tables fitted by
#'       minimising Kullback-Leibler divergence against the exact density of
#'       the measurement noise (see \code{\link{gmkf_table}}), evaluated at
#'       the fitted \eqn{\nu} by spline interpolation. Deterministic (the
#'       \code{seed} argument has no effect), roughly 30 times faster per
#'       filter call than the sampled EM, and measured closer to the exact
#'       density at every \eqn{\nu} tested. Available for
#'       \code{K} in \{7, 10, 12, 16\}.}
#'     \item{\code{"ksc"}}{The Kim, Shephard and Chib (1998) Table 4 mixture,
#'       available only for Gaussian errors with \code{K = 7}. Retained as
#'       the industry standard (directly comparable to \pkg{stochvol} and
#'       other implementations). Note KSC built this table for their MCMC
#'       sampler, with those assumptions -- including the rounded 1.2704
#'       centring offset -- baked in; for the filtering done here,
#'       \code{"optimal"} is the better default.}
#'     \item{\code{"em"}}{An EM fit to 10,000 random draws from the exact
#'       density. Retained for backward compatibility, and for users who
#'       want a number of components that the tables do not provide: the
#'       tables cover \code{K = 7, 10, 12, 16}, while \code{"em"} accepts any
#'       \code{K >= 1}, including \code{K > 16}. For Gaussian errors with
#'       \code{K = 7} this path returns the KSC table, so \code{"em"} and
#'       \code{"ksc"} coincide there.}
#'   }
#' @param K Integer. Number of mixture components for GMKF. Default 7.
#'   Under \code{mixture = "optimal"} only 7, 10, 12 or 16 are available
#'   (anything else is an error); \code{mixture = "em"} accepts any
#'   \code{K >= 1}.
#' @param M Integer. Number of particles for BPF. Default 1000.
#' @param seed Integer. Random seed for BPF and for the sampled EM mixture
#'   (\code{mixture = "em"}). Default 42. Has no effect under
#'   \code{mixture = "optimal"} or \code{"ksc"}, whose mixtures are
#'   deterministic.
#' @param del Non-negative offset in \eqn{\log(y_t^2 + \delta)}. Default
#'   \code{NULL} uses the value the model was estimated with
#'   (\code{object$del}); see \code{\link{svp}}.
#'
#' @details
#' Under leverage (\eqn{\delta_p \neq 0}) the CKF and GMKF prediction step
#' follows Ahsan, Dufour and Rodriguez-Rondon (2026), Section 3.3.2, eqs.
#' (48a)-(48b). The state mean is shifted by \eqn{\sigma_v \delta_p \hat{z}_{t-1}}
#' with \eqn{\hat{z}_{t-1} = g(\hat{u}_{t-1})}, where \eqn{g(u) = E[z_{t-1} \mid
#' u_{t-1} = u]} is the Bayes-optimal proxy evaluated at the filtered
#' standardized residual \eqn{\hat{u}_{t-1} = (y_{t-1}/\sigma_y)
#' \exp(-\hat{w}_{t-1|t-1}/2)}, and the prediction covariance is
#' \deqn{P_{t|t-1} = A_t P_{t-1|t-1} A_t' + \sigma_v^2 [(1-\delta_p^2) +
#'   \delta_p^2 V_{t-1}]\, r r', \qquad A_t = F - \tfrac{1}{2} \sigma_v \delta_p\,
#'   g'(\hat{u}_{t-1})\, \hat{u}_{t-1}\, r h',}
#' with \eqn{V_{t-1} = \mathrm{Var}(z_{t-1} \mid u_{t-1} = \hat{u}_{t-1})}.
#' \eqn{A_t} propagates the dependence of the leverage shift on the filtered
#' state to first order in the state-estimation error, and \eqn{V_{t-1}} is
#' the mixing-variable variance. By error type: Gaussian \eqn{g(u) = u},
#' \eqn{V = 0}; GED \eqn{g(u) = \Phi^{-1}(F_{GED}(u;\nu))} (eq. 49), \eqn{V = 0};
#' Student-t, with \eqn{c(\nu) = \Gamma((\nu+2)/2)/\Gamma((\nu+1)/2)},
#' \eqn{g(u) = u \sqrt{2/(\nu+u^2)}\, c(\nu)} and
#' \eqn{V(u) = u^2 [(\nu+1) - 2 c(\nu)^2]/(\nu+u^2)}. The GMKF applies the same
#' step to its collapsed state, and the RTS smoother gain uses \eqn{A_{t+1}}
#' in place of \eqn{F}. Without leverage both filters are the standard linear
#' Kalman recursions.
#'
#' For GED fits with \eqn{\hat\nu} well above 2, in particular at the
#' estimation boundary \eqn{\hat\nu = 20} (see \code{nu_boundary} on the fit),
#' the copula map \eqn{g} is extremely steep outside \eqn{|u| \approx 1.75}, so
#' after an outlying residual \eqn{A_t} is far from stable and the prediction
#' variance can become very large. The filter remains finite, but the
#' first-order covariance is not reliable for such fits.
#'
#' @return An object of class \code{"svp_filter"}, a list containing:
#' \describe{
#'   \item{w_filtered}{Filtered log-volatility (T-vector).}
#'   \item{w_smoothed}{Smoothed log-volatility (T-vector).}
#'   \item{zt}{Filtered standardized residuals.}
#'   \item{zt_smoothed}{Smoothed standardized residuals.}
#'   \item{P_filtered}{Filtered MSE of first state component.}
#'   \item{P_predicted}{Predicted MSE of first state component.}
#'   \item{xi_filtered}{Full filtered state vectors (p x T matrix).}
#'   \item{xi_smoothed}{Full smoothed state vectors (p x T matrix).}
#'   \item{loglik}{Approximate log-likelihood.}
#'   \item{method}{Filter method used.}
#'   \item{model}{The input model object.}
#'   \item{mixture}{(\code{method = "mixture"} only) The measurement mixture
#'     actually used: a list with \code{weights}, \code{means}, \code{vars},
#'     \code{nu}, \code{distribution}.}
#'   \item{mixture_source}{(\code{method = "mixture"} only) Which mixture
#'     source produced it: \code{"optimal"}, \code{"ksc"} or \code{"em"}.}
#' }
#'
#' @examples
#' \donttest{
#' y <- sim_svp(1000, phi = 0.95, sigy = 1, sigv = 0.2)$y
#' fit <- svp(y, p = 1)
#' filt <- filter_svp(fit)
#' plot(filt$w_smoothed, type = "l")
#' }
#'
#' @export
filter_svp <- function(object, method = c("corrected", "mixture", "particle"),
                       mixture = c("optimal", "ksc", "em"),
                       K = 7, M = 1000, seed = 42, del = NULL) {
  if (!inherits(object, c("svp", "svp_t", "svp_ged"))) {
    stop("object must be of class 'svp', 'svp_t', or 'svp_ged'.")
  }
  method <- match.arg(method)
  mixture <- match.arg(mixture)
  if (isTRUE(object$sigeps_method == "estimated") && method != "corrected")
    stop("fits with sigeps = 'estimated' support method = 'corrected' only ",
         "(the mixture and particle filters use the log-chi-square measurement density).")
  if (!is.numeric(K) || length(K) != 1L || K < 1L)
    stop("'K' must be a positive integer (>= 1).")
  if (!is.numeric(M) || length(M) != 1L || M < 1L)
    stop("'M' must be a positive integer (>= 1).")
  y_vec <- as.numeric(object$y)
  if (is.null(del)) del <- object$del
  .check_del(y_vec, del)
  params <- .get_filter_params(object)
  dist_code  <- switch(params$dist_name, "gaussian" = 0L,
                                          "student_t" = 1L,
                                          "ged" = 2L)
  nu_val     <- if (is.null(params$nu)) 0.0 else as.numeric(params$nu)

  # Build companion matrix F
  p <- params$p
  F_mat <- matrix(0, p, p)
  F_mat[1, ] <- params$phi
  if (p > 1) for (j in 1:(p - 1)) F_mat[j + 1, j] <- 1

  # Lyapunov initialization
  r_vec <- c(1, rep(0, p - 1))
  Q_init <- params$sigma_v^2 * (r_vec %*% t(r_vec))
  P0 <- tryCatch(
    solve_lyapunov_discrete(F_mat, Q_init),
    error = function(e) diag(p) * params$sigma_v^2
  )

  if (method == "corrected") {
    # CKF: standard corrected Kalman filter
    y_star <- log(y_vec^2 + del) - params$mu

    result <- kalman_filter_cpp(
      y_star = as.numeric(y_star),
      y_raw = y_vec,
      phi = params$phi,
      sigma_y = params$sigma_y,
      sigma_v = params$sigma_v,
      delta_p = params$delta_p,
      sig_eps2 = params$sig_eps2,
      P0 = P0,
      dist_code = dist_code,
      nu = nu_val
    )

  } else if (method == "mixture") {
    # GMKF: Gaussian Mixture Kalman Filter. Three mixture sources:
    #   "optimal" - precomputed tables (deterministic; `seed` unused)
    #   "ksc"     - the published KSC (1998) Table 4 (Gaussian, K = 7 only)
    #   "em"      - the legacy sampled EM fit (any K; seeded via `seed`);
    #               for Gaussian K = 7 it returns the KSC table, as always
    .validate_mixture_choice(mixture, K, params$dist_name)
    mix_params <- switch(mixture,
      optimal = .gmkf_table_mixture(params$dist_name, params$nu, K),
      ksc     = fit_ksc_mixture("gaussian", K = 7),
      em      = fit_ksc_mixture(params$dist_name, params$nu, K, seed = seed)
    )

    # For GMKF, y_star is raw log(y^2) (NOT centered by mu).
    # The intercept depends on whether mixture means are raw or centered:
    #   - KSC Gaussian table ("ksc"; also "em" at Gaussian K = 7): means
    #     ≈ -1.27 (raw log-chi2 density)
    #     → intercept = log(sigma_y^2) only (m_k already encodes E[log(z^2)])
    #   - "optimal" tables (all families) and EM fits (Student-t, GED,
    #     Gaussian K != 7): means ≈ 0 (centered)
    #     → intercept = log(sigma_y^2) + mu_bar (full mu_intercept)
    y_star_raw <- log(y_vec^2 + del)
    mix_mean <- sum(mix_params$weights * mix_params$means)
    # If mixture mean is far from 0, means are raw → use log(sigy^2) only
    # If near 0, means are centered → use full mu_intercept
    if (abs(mix_mean) > 0.5) {
      mu_intercept_gmkf <- log(params$sigma_y^2)
    } else {
      mu_intercept_gmkf <- params$mu_intercept
    }

    result <- gmkf_filter_cpp(
      y_star = as.numeric(y_star_raw),
      y_raw = y_vec,
      phi = params$phi,
      sigma_y = params$sigma_y,
      sigma_v = params$sigma_v,
      delta_p = params$delta_p,
      mix_weights = mix_params$weights,
      mix_means = mix_params$means,
      mix_vars = mix_params$vars,
      mu_intercept = mu_intercept_gmkf,
      P0 = P0,
      dist_code = dist_code,
      nu = nu_val
    )
    result$mixture <- mix_params

  } else if (method == "particle") {
    # BPF: Bootstrap Particle Filter (C++)
    dist_code <- switch(params$dist_name,
      "gaussian"  = 0L,
      "student_t" = 1L,
      "ged"       = 2L
    )
    nu_val <- if (is.null(params$nu)) 0.0 else params$nu

    # The BPF seeds R's RNG internally (via `seed`) for reproducible particle
    # draws; preserve the caller's ambient RNG stream around it so the filter
    # is side-effect-free w.r.t. .Random.seed (matches fit_ksc_mixture).
    result <- .with_preserved_seed(particle_filter_svp_cpp(
      y_raw = y_vec,
      phi = params$phi,
      sigma_y = params$sigma_y,
      sigma_v = params$sigma_v,
      nu = nu_val,
      dist_code = dist_code,
      delta = params$delta_p,
      M = as.integer(M),
      seed = as.integer(seed),
      del = del
    ))

    # BPF doesn't produce smoothed states — use filtered as placeholder
    T_obs <- length(y_vec)
    result$w_smoothed <- result$w_filtered  # no smoother for PF
    result$w_predicted <- rep(NA_real_, T_obs)
    result$zt <- y_vec / (params$sigma_y * exp(result$w_filtered / 2))
    result$zt_smoothed <- result$zt
    result$P_predicted <- rep(NA_real_, T_obs)
    # Construct full p x T state matrix from BPF w_filtered
    # Companion state: xi_t = [w_t, w_{t-1}, ..., w_{t-p+1}]'
    xi_mat <- matrix(NA_real_, nrow = p, ncol = T_obs)
    xi_mat[1, ] <- result$w_filtered
    if (p > 1) {
      for (j in 2:p) {
        xi_mat[j, j:T_obs] <- result$w_filtered[1:(T_obs - j + 1)]
      }
    }
    result$xi_filtered <- xi_mat
    result$xi_smoothed <- xi_mat
  }

  # Build output
  p_out <- params$p
  # Full p x p filtered covariance at T (for forecast MSE recursion)
  if (!is.null(result$P_filt_T)) {
    P_filt_T_mat <- matrix(result$P_filt_T, nrow = p_out, ncol = p_out)
  } else {
    # BPF fallback: diagonal approximation
    P_filt_T_mat <- result$P_filtered[length(result$P_filtered)] * diag(p_out)
  }
  out <- list(
    w_filtered  = as.numeric(result$w_filtered),
    w_smoothed  = as.numeric(result$w_smoothed),
    w_predicted = as.numeric(result$w_predicted),
    zt          = as.numeric(result$zt),
    zt_smoothed = as.numeric(result$zt_smoothed),
    P_filtered  = as.numeric(result$P_filtered),
    P_predicted = as.numeric(result$P_predicted),
    P_filt_T    = P_filt_T_mat,
    xi_filtered = result$xi_filtered,
    xi_smoothed = result$xi_smoothed,
    loglik      = result$loglik,
    method      = method,
    model       = object
  )
  if (!is.null(result$mixture)) {
    out$mixture <- result$mixture
    out$mixture_source <- mixture
  }
  if (!is.null(result$ESS)) out$ESS <- as.numeric(result$ESS)
  class(out) <- "svp_filter"
  out
}
