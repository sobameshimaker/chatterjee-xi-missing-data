# 7-3 (2) ξ 以外の推定対象：ポアソンモデルでの、Y の平均・標準偏差・90%点、Y を X に回帰した傾き、r の 95% 信頼区間（Table 14）
#   分散：平均と傾きは通常の標準誤差、標準偏差と 90%点は 200 回のブートストラップ、r は Fisher の z 変換（1/(n − 3)）
#   完全データは推定値 ± 1.96 SE、標準PMMと重複なしPMMは 5 個の代入データから Rubin のルールで統合する
#   条件：n = 1000、欠測率 .3, .5、MCAR と MAR（β = 1）、1000 反復
#   使い方：R_LIBS=~/R/mice-new Rscript 7_study3/7-3-2_other_estimands/03_run_poisson_intervals.R --workers=30（mice 3.20.0）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
require_mice("3.20.0")
cfg <- run_config("7_study3/7-3-2_other_estimands", "poisson_intervals", reps = 1000L)
params <- calibrate_dgp_params()
rates <- study_rates
conds <- subset(missing_conditions, mech == "MCAR" | (mech == "MAR" & beta == 1))
if (cfg$smoke) {
  rates <- 0.3
  conds <- conds[1, ]
}
B_boot <- 200L
estimands <- c("mean_y", "sd_y", "q90_y", "slope", "pearson")

# 1 つのデータセットの推定値と分散（1 行目が推定値、2 行目が分散）。r は z に変換した値で返す
estimate_with_variance <- function(x, y, seed) {
  n <- length(y)
  set.seed(seed)
  b <- matrix(sort(y)[sample.int(n, n * B_boot, replace = TRUE)], n)
  sxx <- sum((x - mean(x))^2)
  slope <- sum((x - mean(x)) * (y - mean(y))) / sxx
  residual <- y - mean(y) - slope * (x - mean(x))
  q90 <- function(v) stats::quantile(v, 0.9, names = FALSE)
  rbind(c(mean(y), stats::sd(y), q90(y), slope, atanh(stats::cor(x, y))),
        c(stats::var(y) / n, stats::var(apply(b, 2, stats::sd)), stats::var(apply(b, 2, q90)), sum(residual^2) / (n - 2) / sxx, 1 / (n - 3)))
}
# e = 推定値と下限・上限の行列（行は estimands）。r を z から戻す
as_rows <- function(e) {
  e[5, ] <- tanh(e[5, ])
  data.frame(est = e[, 1], lo = e[, 2], hi = e[, 3])
}

one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  rows <- list()
  add <- function(rate, cl, method, d) rows[[length(rows) + 1L]] <<- data.frame(repetition = u$repetition, model = u$model, n = u$n, rate = rate, mech = cl$mech,
    dir = cl$dir, beta = cl$beta, method = method, estimand = estimands, d, row.names = NULL)
  v <- estimate_with_variance(dat$x, dat$y, seed_of("boot", condition_no(u$model, u$n, 0.3, 1L), 0L, 0L, u$repetition))
  add(0, complete_condition, "complete", as_rows(cbind(v[1, ], v[1, ] - 1.96 * sqrt(v[2, ]), v[1, ] + 1.96 * sqrt(v[2, ]))))
  for (rate in rates) for (k in seq_len(nrow(conds))) {
    cl <- conds[k, ]
    cond <- condition_no(u$model, u$n, rate, cl$cell_no)
    miss <- make_mask(dat$x, dat$y, rate, cl$mech, cl$dir, cl$beta, u$repetition)
    for (method in c("pmm_d5", "pmm_adj")) {
      v <- vapply(seq_len(M_IMP), function(j) {
        set.seed(seed_of("impute", cond, method_no[[method]], j, u$repetition))
        y <- impute(method, dat$y, !miss, dat$x)$y
        estimate_with_variance(dat$x, y, seed_of("boot", cond, method_no[[method]], j, u$repetition))
      }, matrix(0, 2, 5))
      add(rate, cl, method, as_rows(t(vapply(1:5, function(i) {
        P <- rubin_pool(v[1, i, ], v[2, i, ])
        c(P[["est"]], ci_t(P[["est"]], P[["se"]], P[["df"]]))
      }, numeric(3)))))
    }
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, "Poisson", if (cfg$smoke) 300L else 1000L), cfg)
