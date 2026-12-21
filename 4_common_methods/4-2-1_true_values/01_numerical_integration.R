# 4-2 (1) データ生成モデル：ξ・r・ρ と、Y の平均・標準偏差・分位点・傾きの真値を、式と数値積分で求める（Table 4）
#   ξ = ∫ Var(E[1{Y ≥ t} | X]) dμ(t) / ∫ Var(1{Y ≥ t}) dμ(t)（Chatterjee, 2021 の母集団での定義。μ は Y の分布）
#     X と Y が連続のモデルは数値積分、ポアソンは和（X は 0〜45、Y は 0〜4000 で打ち切る。打ち切る確率は 1e-20 未満）
#   ρ：連続のモデルは 12 E[F_X(X) F_Y(Y)] − 3、ポアソンは中間分布関数 (F(x) + F(x−))/2 の相関（標本の ρ の極限）
#   使い方：Rscript 4_common_methods/4-2-1_true_values/01_numerical_integration.R（1 分ほど）→ truth_values.csv
source("4_common_methods/functions/load.R", encoding = "UTF-8")
p <- calibrate_dgp_params()
tol <- 1e-11

# ---- 連続のモデル：Y = m(X) + ε、ε ~ N(0, s²) ----
models <- list(
  Linear      = list(m = function(x) p$Linear$slope * x, s = p$Linear$sigma, x = "exp"),
  Quadratic   = list(m = function(x) p$Quadratic$coef * x^2, s = p$Quadratic$sigma, x = "exp"),
  Exponential = list(m = function(x) exp(p$Exponential$beta * x), s = p$Exponential$sigma, x = "exp"),
  InvU        = list(m = function(x) -4 * (x - 0.65)^2, s = 0.52, x = "unif"),
  Linear08    = list(m = function(x) 2 * x, s = 1.5, x = "exp"))
EX <- function(g, M) {  # E[g(X)]。X ~ Exp(1) は 100 で打ち切る（P(X > 100) = e^−100）
  if (M$x == "exp") stats::integrate(function(x) g(x) * stats::dexp(x), 0, 100, rel.tol = tol, subdivisions = 10000L)$value
  else stats::integrate(function(x) g(x), 0, 1, rel.tol = tol, subdivisions = 10000L)$value
}
FX <- function(x, M) if (M$x == "exp") stats::pexp(x) else x
FY <- function(t, M) EX(function(x) stats::pnorm((t - M$m(x)) / M$s), M)
fY <- function(t, M) EX(function(x) stats::dnorm((t - M$m(x)) / M$s) / M$s, M)
S2 <- function(t, M) EX(function(x) stats::pnorm((t - M$m(x)) / M$s, lower.tail = FALSE)^2, M)   # E[P(Y ≥ t | X)²]
qY <- function(pr, M) stats::uniroot(function(t) FY(t, M) - pr, c(-500, 5000), tol = 1e-12, extendInt = "yes")$root

truth_continuous <- function(model) {
  M <- models[[model]]
  lo <- qY(1e-13, M)
  hi <- qY(1 - 1e-13, M)
  over_y <- function(g) stats::integrate(function(tt) vapply(tt, g, numeric(1)), lo, hi, rel.tol = 1e-9, subdivisions = 10000L)$value
  num <- over_y(function(t) { F <- FY(t, M); fY(t, M) * (S2(t, M) - (1 - F)^2) })
  den <- over_y(function(t) { F <- FY(t, M); fY(t, M) * F * (1 - F) })
  mx <- EX(function(x) x, M)
  vx <- EX(function(x) x^2, M) - mx^2
  my <- EX(M$m, M)
  vy <- EX(function(x) M$m(x)^2, M) - my^2 + M$s^2
  cxy <- EX(function(x) x * M$m(x), M) - mx * my
  # ρ：F_Y を格子の上で求めて補間し（中心部を細かくする）、E[F_Y(Y) | X = x] をシンプソン則で求める
  tg <- sort(unique(c(seq(lo, hi, length.out = 2001L), seq(qY(1e-6, M), qY(1 - 1e-6, M), length.out = 8001L))))
  Fs <- stats::splinefun(tg, vapply(tg, FY, numeric(1), M = M), method = "monoH.FC")
  FYs <- function(t) ifelse(t <= lo, 0, ifelse(t >= hi, 1, Fs(t)))
  zg <- seq(-10, 10, length.out = 2001L)
  wz <- c(1, rep(c(4, 2), length.out = 1999L), 1) * (zg[2] - zg[1]) / 3 * stats::dnorm(zg)
  h <- function(xx) vapply(xx, function(x) sum(FYs(M$m(x) + M$s * zg) * wz), numeric(1))
  c(xi = num / den, pearson = cxy / sqrt(vx * vy), spearman = 12 * EX(function(x) FX(x, M) * h(x), M) - 3,
    mean_y = my, sd_y = sqrt(vy), q10_y = qY(0.1, M), q90_y = qY(0.9, M), slope = cxy / vx)
}

# ---- ポアソン ----
truth_poisson <- function() {
  b <- p$Poisson$beta
  x <- 0:45
  px <- stats::dpois(x, 5)
  px <- px / sum(px)
  y <- 0:4000
  Pyx <- t(vapply(exp(b * x), function(l) stats::dpois(y, l), numeric(length(y))))   # 行 = x、列 = y
  J <- px * Pyx
  pY <- colSums(J)
  G <- rev(cumsum(rev(pY)))                                                           # P(Y ≥ t)
  Sxt <- t(apply(Pyx, 1, function(r) rev(cumsum(rev(r)))))                            # P(Y ≥ t | X = x)
  xi <- sum(pY * (colSums(px * Sxt^2) - G^2)) / sum(pY * G * (1 - G))
  FXt <- cumsum(px) - px / 2                                                          # 中間分布関数
  FYt <- cumsum(pY) - pY / 2
  mFX <- sum(px * FXt)
  mFY <- sum(pY * FYt)
  rho <- (sum(J * outer(FXt, FYt)) - mFX * mFY) / sqrt((sum(px * FXt^2) - mFX^2) * (sum(pY * FYt^2) - mFY^2))
  my <- sum(pY * y)
  c(xi = xi, pearson = poisson_corr(b), spearman = rho, mean_y = my, sd_y = sqrt(sum(pY * y^2) - my^2),
    q90_y = y[which(cumsum(pY) >= 0.9)[1]], slope = (sum(J * outer(x, y)) - sum(px * x) * my) / (sum(px * x^2) - sum(px * x)^2))
}

res <- c(lapply(stats::setNames(nm = names(models)), truth_continuous), list(Poisson = truth_poisson()))
update_truth(do.call(rbind, lapply(names(res), function(m) data.frame(model = m, metric = names(res[[m]]), truth = unname(res[[m]]), method = "数値積分（ポアソンは和）"))))
