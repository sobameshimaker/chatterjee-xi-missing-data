# 4-2 (1) データ生成モデル（Table 4）
#   4 つのモデル：線形（Linear）・二次（Quadratic）・ポアソン（Poisson）・指数（Exponential）。母集団での r が .5 になるように決める
#   検討3で加えるモデル：逆U字（InvU、r = .5）・強い線形（Linear08、r = .8）

main_models <- c("Linear", "Quadratic", "Poisson", "Exponential")  # 並び順はシードに使う
continuous_models <- c("Linear", "Quadratic", "Exponential")
added_models <- c("InvU", "Linear08")
model_id <- function(model) match(model, c(main_models, added_models))

# ---- r = .5 になるパラメーター ----
sigma_from_signal <- function(cov_x_signal, var_x, var_signal, target) {
  sigma2 <- (cov_x_signal^2) / (target^2 * var_x) - var_signal
  if (!is.finite(sigma2) || sigma2 <= 0) stop("sigma calibration failed.", call. = FALSE)
  sqrt(sigma2)
}

# X ~ Pois(λ)、Y | X ~ Pois(exp(α + βX)) のときの r
poisson_corr <- function(beta, alpha = 0, lambda_x = 5) {
  m1 <- exp(lambda_x * (exp(beta) - 1))
  m2 <- exp(lambda_x * (exp(2 * beta) - 1))
  mean_g <- exp(alpha) * m1
  cov_x_g <- exp(alpha) * lambda_x * (exp(beta) - 1) * m1
  var_g <- exp(2 * alpha) * (m2 - m1^2)
  cov_x_g / sqrt(lambda_x * (var_g + mean_g))
}

calibrate_poisson_beta <- function(target = 0.5, alpha = 0, lambda_x = 5) {
  f <- function(beta) poisson_corr(beta, alpha = alpha, lambda_x = lambda_x) - target
  upper <- 0.05
  while (f(upper) < 0 && upper < 5) upper <- upper * 1.5
  stats::uniroot(f, lower = 0, upper = upper, tol = 1e-12)$root
}

calibrate_dgp_params <- function(target = 0.5) {
  exp_beta <- 0.30
  exp_cov <- exp_beta / (1 - exp_beta)^2
  exp_var <- 1 / (1 - 2 * exp_beta) - 1 / (1 - exp_beta)^2
  list(
    Linear = list(slope = 2, sigma = sigma_from_signal(2, 1, 4, target)),
    Quadratic = list(coef = 1, sigma = sigma_from_signal(4, 1, 20, target)),
    Poisson = list(alpha = 0, beta = calibrate_poisson_beta(target, 0, 5)),
    Exponential = list(beta = exp_beta, sigma = sigma_from_signal(exp_cov, 1, exp_var, target))
  )
}

# ---- データの生成 ----
generate_data <- function(model, n, seed, params) {
  set.seed(seed)
  p <- params[[model]]
  if (model == "Linear") {
    x <- stats::rexp(n, rate = 1)
    y <- p$slope * x + stats::rnorm(n, mean = 0, sd = p$sigma)
  } else if (model == "Quadratic") {
    x <- stats::rexp(n, rate = 1)
    y <- p$coef * x^2 + stats::rnorm(n, mean = 0, sd = p$sigma)
  } else if (model == "Poisson") {
    x <- stats::rpois(n, lambda = 5)
    y <- stats::rpois(n, lambda = exp(p$alpha + p$beta * x))
  } else if (model == "Exponential") {
    x <- stats::rexp(n, rate = 1)
    y <- exp(p$beta * x) + stats::rnorm(n, mean = 0, sd = p$sigma)
  } else if (model == "InvU") {
    x <- stats::runif(n)
    y <- -4 * (x - 0.65)^2 + stats::rnorm(n, 0, 0.52)
  } else if (model == "Linear08") {
    x <- stats::rexp(n)
    y <- 2 * x + stats::rnorm(n, 0, 1.5)
  } else {
    stop("Unknown model: ", model, call. = FALSE)
  }
  data.frame(x = as.numeric(x), y = as.numeric(y))
}

# 反復 rep_i のデータのシード。検討1〜3で同じ式なので、共通する条件では同じデータになる
data_seed <- function(model, rep_i) as.integer(100000L * model_id(model) + rep_i)
