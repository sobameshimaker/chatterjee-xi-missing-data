# 7-3 (2) ξ 以外の推定対象：Y の平均・標準偏差・10%点・90%点、Y を X に回帰した傾き、r の 95% 信頼区間
#   完全データとリストワイズ削除：ブートストラップ（400 回）のパーセンタイル区間
#   多重代入：ブートストラップしてから代入する区間（von Hippel & Bartlett, 2021）。200 個のブートストラップ標本で 2 個ずつ代入する
#   条件：連続 3 モデル、n = 1000、欠測率 .3, .5、MCAR と MAR（β = 1）、1000 反復
#   使い方：R_LIBS=~/R/mice-new Rscript 7_study3/7-3-2_other_estimands/01_run_bootstrap_then_impute.R --workers=30（mice 3.20.0）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
require_mice("3.20.0")
cfg <- run_config("7_study3/7-3-2_other_estimands", "bootstrap", reps = 1000L)
params <- calibrate_dgp_params()
rates <- study_rates
conds <- subset(missing_conditions, mech == "MCAR" | (mech == "MAR" & beta == 1))
B_boot <- 200L
B_pct <- 400L
M_boot <- 2L
if (cfg$smoke) {
  rates <- 0.3
  conds <- conds[1, ]
  B_boot <- 10L
  B_pct <- 40L
}
cond_no <- function(model, rate, k) (match(model, continuous_models) - 1L) * 6L + (match(rate, study_rates) - 1L) * 3L + k

estimates <- function(x, y) {
  q <- stats::quantile(y, c(0.1, 0.9), names = FALSE)
  c(mean_y = mean(y), sd_y = stats::sd(y), q10_y = q[1], q90_y = q[2],
    slope = sum((x - mean(x)) * (y - mean(y))) / sum((x - mean(x))^2), pearson = stats::cor(x, y))
}
percentile_interval <- function(x, y, seed) {
  n <- length(x)
  set.seed(seed)
  b <- vapply(seq_len(B_pct), function(b) { i <- sample.int(n, n, replace = TRUE); estimates(x[i], y[i]) }, numeric(6))
  data.frame(est = estimates(x, y), lo = apply(b, 1, stats::quantile, probs = 0.025), hi = apply(b, 1, stats::quantile, probs = 0.975))
}
# 分散成分から t 分布による区間を作る。e = 1 つの推定対象の、B × M の行列
pool_bootstrap_then_impute <- function(e) {
  B <- nrow(e)
  M <- ncol(e)
  SSW <- sum((e - rowMeans(e))^2)
  SSB <- M * sum((rowMeans(e) - mean(e))^2)
  MSW <- SSW / (B * (M - 1))
  MSB <- SSB / (B - 1)
  between <- (MSB - MSW) / M
  within <- MSW
  if (between <= 0) {
    between <- 0
    within <- (SSW + SSB) / (B * M - 1)
  }
  v <- (1 + 1 / B) * between + within / (B * M)
  df <- v^2 / ((((B + 1) / (B * M))^2 * MSB^2 / (B - 1)) + MSW^2 / (B * M^2 * (M - 1)))
  c(est = mean(e), lo = mean(e) - stats::qt(0.975, df) * sqrt(v), hi = mean(e) + stats::qt(0.975, df) * sqrt(v))
}
bootstrap_then_impute <- function(method, x, y, miss, seed) {
  n <- length(x)
  set.seed(seed)
  e <- array(NA_real_, c(B_boot, M_boot, 6))
  for (b in seq_len(B_boot)) {
    i <- sample.int(n, n, replace = TRUE)
    for (j in seq_len(M_boot)) e[b, j, ] <- estimates(x[i], impute(method, y[i], !miss[i], x[i])$y)
  }
  as.data.frame(t(apply(e, 3, pool_bootstrap_then_impute)))
}

estimands <- c("mean_y", "sd_y", "q10_y", "q90_y", "slope", "pearson")
one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  rows <- list()
  add <- function(rate, cl, method, d) rows[[length(rows) + 1L]] <<- data.frame(repetition = u$repetition, model = u$model, n = u$n, rate = rate, mech = cl$mech,
    dir = cl$dir, beta = cl$beta, method = method, estimand = estimands, d, row.names = NULL)
  seed <- function(cond, method) seed_section("boot", cond, method_no[[method]], 0L, u$repetition)
  add(0, complete_condition, "complete", percentile_interval(dat$x, dat$y, seed(cond_no(u$model, 0.3, 1L), "complete")))
  for (rate in rates) for (k in seq_len(nrow(conds))) {
    cl <- conds[k, ]
    cond <- cond_no(u$model, rate, k)
    miss <- make_mask(dat$x, dat$y, rate, cl$mech, cl$dir, cl$beta, u$repetition)
    add(rate, cl, "listwise", percentile_interval(dat$x[!miss], dat$y[!miss], seed(cond, "listwise")))
    for (method in c("pmm_d5", "pmm_adj", "mice_norm")) add(rate, cl, method, bootstrap_then_impute(method, dat$x, dat$y, miss, seed(cond, method)))
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, if (cfg$smoke) "Linear" else continuous_models, if (cfg$smoke) 300L else 1000L), cfg)
