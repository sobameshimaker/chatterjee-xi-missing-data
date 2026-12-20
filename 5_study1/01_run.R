# 5 検討1：欠測処理後の ξ のバイアスを、ほかの 6 つの相関・依存指標と比べる
#   条件：4 モデル × n = 100, 300, 1000 × 欠測率 .3, .5 × 17 の欠測条件、500 反復
#   手法：リストワイズ削除、平均値代入、回帰代入、標準PMM、ベイズ線形回帰（多重代入は 5 個の代入データの推定値の平均）
#   使い方：
#     Rscript 5_study1/01_run.R --part=main --workers=30                                  （mice 3.19.0）
#     R_LIBS=~/R/mice-new Rscript 5_study1/01_run.R --part=poisson_pmm --workers=30       （mice 3.20.0。ポアソンの標準PMM）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
part <- match.arg(parse_args(list(part = "main"))$part, c("main", "poisson_pmm"))
require_mice(if (part == "main") "3.19.0" else "3.20.0")
cfg <- run_config("5_study1", part, reps = 500L)
params <- calibrate_dgp_params()
models <- if (part == "main") main_models else "Poisson"
ns <- c(100L, 300L, 1000L)
rates <- study_rates
conds <- missing_conditions
if (cfg$smoke) {
  models <- intersect(c("Linear", "Poisson"), models)
  ns <- 100L
  rates <- 0.3
  conds <- conds[conds$beta == 1 | conds$mech == "MCAR", ]
}
methods_for <- function(model) {
  if (part == "poisson_pmm") "pmm_d5" else c("listwise", "mean", "regression", if (model != "Poisson") "pmm_d5", "mice_norm")
}

one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  rows <- list()
  if (part == "main") rows[[1]] <- result_row(u, 0, complete_condition, "complete", all_indices(dat$x, dat$y))
  for (rate in rates) for (k in seq_len(nrow(conds))) {
    cl <- conds[k, ]
    cond <- condition_no(u$model, u$n, rate, cl$cell_no)
    miss <- make_mask(dat$x, dat$y, rate, cl$mech, cl$dir, cl$beta, u$repetition)
    for (method in methods_for(u$model)) {
      v <- if (method == "listwise") {
        all_indices(dat$x[!miss], dat$y[!miss])
      } else if (method %in% c("mean", "regression")) {
        all_indices(dat$x, impute(method, dat$y, !miss, dat$x)$y)
      } else {
        rowMeans(vapply(seq_len(M_IMP), function(j) {
          set.seed(seed_of("impute", cond, method_no[[method]], j, u$repetition))
          all_indices(dat$x, impute(method, dat$y, !miss, dat$x)$y)
        }, numeric(length(index_names))), na.rm = TRUE)
      }
      rows[[length(rows) + 1L]] <- result_row(u, rate, cl, method, v)
    }
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, models, ns), cfg)
