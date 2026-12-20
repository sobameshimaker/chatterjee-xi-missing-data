# 7-3 (5) 関係の形と強さを変えた場合：逆U字と強い線形のモデルでの、ξ の点推定と区間推定
#   条件：n = 100, 300, 1000、欠測率 .3、MCAR と MAR（β = 2）、1000 反復。区間の作り方は 7-3 (1) と同じ
#   逆U字では、予測変数に X² を加えたベイズ線形回帰と標準PMMも評価する
#   使い方：R_LIBS=~/R/mice-new Rscript 7_study3/7-3-5_other_relationships/01_run.R --workers=30（mice 3.20.0）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
require_mice("3.20.0")
cfg <- run_config("7_study3/7-3-5_other_relationships", "main", reps = 1000L)
params <- calibrate_dgp_params()
ns <- c(100L, 300L, 1000L)
conds <- subset(missing_conditions, mech == "MCAR" | (mech == "MAR" & beta == 2))
B <- 500L
B_sub <- if (cfg$smoke) 20L else 200L
cond_no <- function(u, k) (match(u$model, added_models) - 1L) * 9L + (match(u$n, ns) - 1L) * 3L + k
columns <- c(xi_mi_names, sub_names)

one_unit <- function(u) {
  fix_rng()
  rep_i <- u$repetition
  dat <- generate_data(u$model, u$n, data_seed(u$model, rep_i), params)
  rows <- list(result_row(u, 0, complete_condition, "complete",
    with_names(xi_single(dat$x, dat$y, seed_section("boot", cond_no(u, 1L), method_no[["complete"]], 0L, rep_i), B), columns)))
  for (k in seq_len(nrow(conds))) {
    cl <- conds[k, ]
    cond <- cond_no(u, k)
    miss <- make_mask(dat$x, dat$y, 0.3, cl$mech, cl$dir, cl$beta, rep_i)
    rows[[length(rows) + 1L]] <- result_row(u, 0.3, cl, "listwise",
      with_names(xi_single(dat$x[!miss], dat$y[!miss], seed_section("boot", cond, method_no[["listwise"]], 0L, rep_i), B), columns))
    for (method in c("pmm_d5", "pmm_adj", "mice_norm", if (u$model == "InvU") c("mice_norm_x2", "pmm_x2"))) {
      id <- method_no[[method]]
      whole <- xi_mi(method, dat$x, dat$y, miss, seed_imp = function(j) seed_section("impute", cond, id, j, rep_i),
                     seed_boot = function(j) seed_section("boot", cond, id, j, rep_i), B = B,
                     seed_pairs = if (method == "pmm_d5") function(j) seed_section("pairs", cond, id, j, rep_i))
      sub <- xi_subsample_then_impute(method, dat$x, dat$y, miss, seed = seed_section("sub", cond, id, 0L, rep_i), B_sub = B_sub, corrected = method == "pmm_d5")
      rows[[length(rows) + 1L]] <- result_row(u, 0.3, cl, method, c(whole, sub))
    }
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, added_models, if (cfg$smoke) 100L else ns), cfg)
