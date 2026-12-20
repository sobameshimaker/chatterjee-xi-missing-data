# 4-2 (2) 欠測の生成：観測個体が 10 個に満たず、10 個体を観測されたものとした回数（欠測率 .8・n = 100。4 モデル × 17 条件 × 1000 反復）
#   使い方：Rscript 4_common_methods/4-2-2_missing/few_observed.R
source("4_common_methods/functions/load.R", encoding = "UTF-8")
fix_rng()
params <- calibrate_dgp_params()
few <- 0L
total <- 0L
for (model in main_models) for (rep_i in 1:1000) {
  dat <- generate_data(model, 100L, data_seed(model, rep_i), params)
  for (k in seq_len(nrow(missing_conditions))) {
    cl <- missing_conditions[k, ]
    few <- few + (sum(!draw_missing(dat$x, dat$y, 0.8, cl$mech, cl$dir, cl$beta, rep_i)) < 10L)
    total <- total + 1L
  }
}
cat(few, "回 /", total, "回\n")
