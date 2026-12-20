# 4-2 (1) データ生成モデル：τ・dCor・MIC・HSIC の真値の目安を、大きな標本から求める（Table 4）
#   n = 10⁶ の標本から、τ は 5000 点の標本 40 個、dCor・MIC・HSIC は 2000 点の標本 50 個で計算した値の平均
#   使い方：Rscript 4_common_methods/4-2-1_true_values/02_large_sample.R（数分）→ truth_values.csv
source("4_common_methods/functions/load.R", encoding = "UTF-8")
fix_rng()
params <- calibrate_dgp_params()
N <- 1000000L
rows <- lapply(main_models, function(model) {
  d <- generate_data(model, N, seed = 8800 + model_id(model), params = params)
  set.seed(9900 + model_id(model))
  tau <- mean(vapply(1:40, function(b) { i <- sample.int(N, 5000); stats::cor(d$x[i], d$y[i], method = "kendall") }, numeric(1)))
  blocks <- function(f) mean(vapply(1:50, function(b) { i <- ((b - 1L) * 2000L + 1L):(b * 2000L); f(d$x[i], d$y[i]) }, numeric(1)))
  data.frame(model = model, metric = c("kendall", "dcor", "mic", "hsic"), truth = c(tau, blocks(dcor_v), blocks(mic_stat), blocks(hsic_norm)),
             method = c("5000 点の標本 40 個の平均", rep("2000 点の標本 50 個の平均", 3)))
})
update_truth(do.call(rbind, rows))
