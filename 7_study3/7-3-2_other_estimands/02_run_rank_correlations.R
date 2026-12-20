# 7-3 (2) ξ 以外の推定対象：ρ と τ の点推定（標準PMMと重複なしPMM、5 個の代入データの平均）
#   条件：連続 3 モデル、n = 1000、欠測率 .3, .5、MCAR と MAR（β = 1）、1000 反復
#   使い方：Rscript 7_study3/7-3-2_other_estimands/02_run_rank_correlations.R --workers=30（mice 3.19.0）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
require_mice("3.19.0")
cfg <- run_config("7_study3/7-3-2_other_estimands", "rank_correlations", reps = 1000L)
params <- calibrate_dgp_params()
conds <- subset(missing_conditions, mech == "MCAR" | (mech == "MAR" & beta == 1))
one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  rows <- list()
  for (rate in study_rates) for (k in seq_len(nrow(conds))) {
    cl <- conds[k, ]
    cond <- condition_no(u$model, u$n, rate, cl$cell_no)
    miss <- make_mask(dat$x, dat$y, rate, cl$mech, cl$dir, cl$beta, u$repetition)
    for (method in c("pmm_d5", "pmm_adj")) {
      v <- rowMeans(vapply(seq_len(M_IMP), function(j) {
        set.seed(seed_of("impute", cond, method_no[[method]], j, u$repetition))
        y <- impute(method, dat$y, !miss, dat$x)$y
        c(spearman = stats::cor(dat$x, y, method = "spearman"), kendall = stats::cor(dat$x, y, method = "kendall"))
      }, numeric(2)))
      rows[[length(rows) + 1L]] <- result_row(u, rate, cl, method, v)
    }
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, continuous_models, 1000L), cfg)
