# 4-2 (4)：重複なしPMMで、欠測個体を X の大きい順に処理した場合を、小さい順（本文の方法）と同じ乱数で比べる
#   条件：4 モデル × n = 100, 1000 × 欠測率 .3, .5 × MCAR と MAR・MNAR（β = 2）、1000 反復
#   使い方：R_LIBS=~/R/mice-new Rscript 4_common_methods/4-2-4_imputation_checks/02_run_processing_order.R --workers=30（mice 3.20.0）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
require_mice("3.20.0")
cfg <- run_config("4_common_methods/4-2-4_imputation_checks", "processing_order", reps = 1000L)
params <- calibrate_dgp_params()
conds <- missing_conditions[missing_conditions$beta %in% c(0, 2), ]
one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  rows <- list()
  for (rate in study_rates) for (k in seq_len(nrow(conds))) {
    cl <- conds[k, ]
    cond <- condition_no(u$model, u$n, rate, cl$cell_no)
    miss <- make_mask(dat$x, dat$y, rate, cl$mech, cl$dir, cl$beta, u$repetition)
    xi <- vapply(c(ascending = FALSE, descending = TRUE), function(reverse) mean(vapply(seq_len(M_IMP), function(j) {
      set.seed(seed_of("impute", cond, method_no[["pmm_adj"]], j, u$repetition))
      xi_tieavg(dat$x, impute_pmm_adj(dat$y, !miss, dat$x, reverse = reverse)$y)
    }, numeric(1))), numeric(1))
    rows[[k + nrow(conds) * (rate == 0.5)]] <- result_row(u, rate, cl, "pmm_adj", xi)
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, if (cfg$smoke) c("Linear", "Poisson") else main_models, if (cfg$smoke) 100L else c(100L, 1000L)), cfg)
