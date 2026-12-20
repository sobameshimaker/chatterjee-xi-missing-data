# 4-2 (6) 標準誤差と信頼区間：部分標本の大きさを m = ⌊√n⌋ にした場合の、完全データとリストワイズ削除の区間（式 4.2）
#   条件：連続 3 モデル、n = 100, 1000、欠測率 .3、MCAR と MAR・MNAR（β = 2）、1000 反復。データと欠測は 7-3 (1) と同じ
#   使い方：Rscript 4_common_methods/4-2-6_subsample_size/01_run.R --workers=4
source("4_common_methods/functions/load.R", encoding = "UTF-8")
cfg <- run_config("4_common_methods/4-2-6_subsample_size", "sqrt_n", reps = 1000L)
params <- calibrate_dgp_params()
conds <- missing_conditions[missing_conditions$beta %in% c(0, 2), ]
seed_no <- match(paste(conds$mech, conds$dir), c("MCAR NONE", "MAR LEFT", "MAR RIGHT", "MNAR LEFT", "MNAR RIGHT"))
one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  se <- function(x, y, seed) c(est = xi_tieavg(x, y), se_sqrt = subsample_se(x, y, subsample_size(length(x), c = 1), B = 500L, seed = seed + 1000 * u$repetition + 10))
  rows <- list(result_row(u, 0, complete_condition, "complete", se(dat$x, dat$y, 50000000 + match(u$model, continuous_models))))
  for (k in seq_len(nrow(conds))) {
    cl <- conds[k, ]
    miss <- make_mask(dat$x, dat$y, 0.3, cl$mech, cl$dir, cl$beta, u$repetition)
    rows[[k + 1L]] <- result_row(u, 0.3, cl, "listwise", se(dat$x[!miss], dat$y[!miss], 60000000 + seed_no[k]))
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, continuous_models, if (cfg$smoke) 100L else c(100L, 1000L)), cfg)
