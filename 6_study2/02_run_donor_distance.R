# 6 検討2：欠測個体とそのドナーの X の距離（Table 7 の右端の列）。連続 3 モデル、n = 1000、欠測率 .3、MCAR、300 反復
#   使い方：Rscript 6_study2/02_run_donor_distance.R --workers=30（mice 3.19.0）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
require_mice("3.19.0")
cfg <- run_config("6_study2", "donor_distance", reps = 300L)
params <- calibrate_dgp_params()
methods <- c("pmm_d1", "pmm_d3", "pmm_d5", "pmm_d10", "pmm_d20", "pmm_adj")
one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  miss <- make_mask_study2(u$n, 0.3, u$repetition)
  do.call(rbind, lapply(methods, function(method) {
    dd <- vapply(seq_len(M_IMP), function(j) {
      set.seed(seed_study2("impute", u$model, u$n, 0.3, method, j, u$repetition))
      donor_distance(dat$x, miss, impute(method, dat$y, !miss, dat$x)$donor)
    }, numeric(1))
    result_row(u, 0.3, missing_conditions[1, ], method, c(donor_distance = mean(dd)))
  }))
}
run_chunked(one_unit, make_units(cfg$reps, continuous_models, 1000L), cfg)
