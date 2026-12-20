# 7-3 (1) ξ の点推定と区間推定：多重代入の 95% 信頼区間（標準PMM、補正した標準PMM、重複なしPMM、ベイズ線形回帰）
#   --part=beta2：連続 3 モデル、n = 1000、欠測率 .3、MCAR と β = 2 の条件、1000 反復（Table 8〜10、Figure 10）
#                 部分標本による区間（200 個）と、Rubin のルールによる区間（500 個のサブサンプリング）
#   --part=all  ：01_run_point_estimates.R と同じ全条件（Table 11、Figure 8・9・12）。部分標本による区間だけ
#                 論文では 500 反復を予定し、時間の上限（--max-hours）までに終わった 482 反復（一部の条件は 481 反復）を使った
#   使い方（どちらも mice 3.20.0）：
#     R_LIBS=~/R/mice-new Rscript 7_study3/7-3-1_xi/02_run_intervals.R --part=beta2 --workers=30
#     R_LIBS=~/R/mice-new Rscript 7_study3/7-3-1_xi/02_run_intervals.R --part=all --reps=482 --workers=30
source("4_common_methods/functions/load.R", encoding = "UTF-8")
require_mice("3.20.0")
part <- match.arg(parse_args(list(part = "beta2"))$part, c("beta2", "all"))
cfg <- run_config("7_study3/7-3-1_xi", paste0("intervals_", part), reps = if (part == "beta2") 1000L else 482L)
params <- calibrate_dgp_params()
models <- if (part == "beta2") continuous_models else main_models
ns <- if (part == "beta2") 1000L else study_ns
rates <- if (part == "beta2") 0.3 else study_rates
conds <- if (part == "beta2") missing_conditions[missing_conditions$beta %in% c(0, 2), ] else missing_conditions
B <- if (part == "beta2") 500L else 0L
B_sub <- 200L
if (cfg$smoke) {
  models <- intersect(c("Linear", "Poisson"), models)
  ns <- 100L
  rates <- 0.3
  conds <- conds[conds$beta %in% c(0, 2) & conds$dir != "LEFT", ]
  B_sub <- 20L
}

one_unit <- function(u) {
  fix_rng()
  rep_i <- u$repetition
  dat <- generate_data(u$model, u$n, data_seed(u$model, rep_i), params)
  K <- if (anyDuplicated(dat$x)) K_TIE else 1L
  rows <- list()
  for (rate in rates) for (k in seq_len(nrow(conds))) {
    cl <- conds[k, ]
    cond <- condition_no(u$model, u$n, rate, cl$cell_no)
    miss <- make_mask(dat$x, dat$y, rate, cl$mech, cl$dir, cl$beta, rep_i)
    for (method in c("pmm_d5", "pmm_adj", "mice_norm")) {
      id <- method_no[[method]]
      std <- method == "pmm_d5"
      whole <- xi_mi(method, dat$x, dat$y, miss, seed_imp = function(j) seed_of("impute", cond, id, j, rep_i),
                     seed_boot = function(j) seed_of("boot", cond, id, j, rep_i), B = B,
                     seed_pairs = if (std) function(j) seed_pairs(cond, id, j, rep_i), K = K)
      sub <- xi_subsample_then_impute(method, dat$x, dat$y, miss, seed = seed_sub(cond, id, rep_i), B_sub = B_sub, corrected = std, K = K)
      rows[[length(rows) + 1L]] <- result_row(u, rate, cl, method, c(whole, sub), n_obs = sum(!miss))
    }
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, models, ns), cfg)
