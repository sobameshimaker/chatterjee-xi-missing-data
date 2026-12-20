# 7-3 (1) ξ の点推定と区間推定：点推定（全条件、1000 反復）と、完全データ・リストワイズ削除の区間
#   条件：4 モデル × n = 100, 300, 1000, 3000 × 欠測率 .3, .5 × 17 の欠測条件
#   手法：リストワイズ削除、標準PMM、補正した標準PMM（標準PMMと同じ代入から計算。列 corr_est）、重複なしPMM、ベイズ線形回帰
#   区間：完全データとリストワイズ削除は、サブサンプリング（式 4.2、500 個）。多重代入の区間は 02_run_intervals.R
#   使い方：
#     Rscript 7_study3/7-3-1_xi/01_run_point_estimates.R --part=main --workers=30                              （mice 3.19.0）
#     R_LIBS=~/R/mice-new Rscript 7_study3/7-3-1_xi/01_run_point_estimates.R --part=poisson_pmm --workers=30   （mice 3.20.0。ポアソンの PMM）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
part <- match.arg(parse_args(list(part = "main"))$part, c("main", "poisson_pmm"))
require_mice(if (part == "main") "3.19.0" else "3.20.0")
cfg <- run_config("7_study3/7-3-1_xi", part, reps = 1000L)
params <- calibrate_dgp_params()
models <- if (part == "main") main_models else "Poisson"
ns <- study_ns
rates <- study_rates
conds <- missing_conditions
if (cfg$smoke) {
  models <- intersect(c("Linear", "Poisson"), models)
  ns <- 100L
  rates <- 0.3
  conds <- conds[conds$beta %in% c(0, 2), ]
}
pmm_methods <- c("pmm_d5", "pmm_adj")
methods_for <- function(model) if (part == "poisson_pmm") pmm_methods else c(if (model != "Poisson") pmm_methods, "mice_norm")

one_unit <- function(u) {
  fix_rng()
  rep_i <- u$repetition
  dat <- generate_data(u$model, u$n, data_seed(u$model, rep_i), params)
  K <- if (anyDuplicated(dat$x)) K_TIE else 1L
  rows <- list()
  if (part == "main") {
    v <- xi_single(dat$x, dat$y, seed_of("boot", condition_no(u$model, u$n, 0.3, 1L), method_no[["complete"]], 0L, rep_i))
    rows[[1]] <- result_row(u, 0, complete_condition, "complete", with_names(v, xi_mi_names), n_obs = u$n)
  }
  for (rate in rates) for (k in seq_len(nrow(conds))) {
    cl <- conds[k, ]
    cond <- condition_no(u$model, u$n, rate, cl$cell_no)
    miss <- make_mask(dat$x, dat$y, rate, cl$mech, cl$dir, cl$beta, rep_i)
    if (part == "main") {
      v <- xi_single(dat$x[!miss], dat$y[!miss], seed_of("boot", cond, method_no[["listwise"]], 0L, rep_i))
      rows[[length(rows) + 1L]] <- result_row(u, rate, cl, "listwise", with_names(v, xi_mi_names), n_obs = sum(!miss))
    }
    for (method in methods_for(u$model)) {
      id <- method_no[[method]]
      v <- xi_mi(method, dat$x, dat$y, miss, seed_imp = function(j) seed_of("impute", cond, id, j, rep_i),
                 seed_pairs = if (method == "pmm_d5") function(j) seed_pairs(cond, id, j, rep_i), K = K)
      rows[[length(rows) + 1L]] <- result_row(u, rate, cl, method, v, n_obs = sum(!miss))
    }
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, models, ns), cfg)
