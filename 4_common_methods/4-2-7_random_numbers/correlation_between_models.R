# 4-2 (7)：モデル間の推定値の相関がほぼ 0 であることを確かめる（3 モデルの平均のモンテカルロ標準誤差を、モデル間が独立であるとして求めるため）
#   同じ反復の ξn の、連続 3 モデルの間の相関を、条件と手法ごとに求める
#   使い方：Rscript 4_common_methods/4-2-7_random_numbers/correlation_between_models.R（先に 7_study3/7-3-1_xi/01_run_point_estimates.R を実行する）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
raw <- read_raw("7_study3/7-3-1_xi", "main")
raw <- raw[raw$model != "Poisson", ]
g <- split(raw, raw[c("n", "rate", "mech", "dir", "beta", "method")], drop = TRUE)
r <- t(vapply(g, function(d) {
  w <- tapply(d$est, list(d$repetition, d$model), mean)
  c(linear_quadratic = stats::cor(w[, "Linear"], w[, "Quadratic"]), linear_exponential = stats::cor(w[, "Linear"], w[, "Exponential"]),
    quadratic_exponential = stats::cor(w[, "Quadratic"], w[, "Exponential"]))
}, numeric(3)))
cat(nrow(r), "条件の相関の平均：\n")
print(round(colMeans(r), 4))
cat("相関の範囲：", round(range(r), 2), "\n")
