# 4-2 (4)・(7)：標準PMMの関数が mice.impute.pmm と同じ代入値になることと、mice の版を変えても X が連続なモデルの代入値が変わらないことを確かめる
#   条件：ポアソン（n = 100, 1000、欠測率 .3, .5）、線形（n = 100, 1000）・二次・指数（n = 1000）の欠測率 .3、MCAR、1000 反復
#   使い方（mice の版ごとに 1 回ずつ実行する）：
#     Rscript 4_common_methods/4-2-4_imputation_checks/01_run_same_as_mice.R --workers=30                           （mice 3.19.0）
#     R_LIBS=~/R/mice-new Rscript 4_common_methods/4-2-4_imputation_checks/01_run_same_as_mice.R --workers=30       （mice 3.20.0）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
cfg <- run_config("4_common_methods/4-2-4_imputation_checks", if (mice_fixed) "mice_new" else "mice_3.19.0", reps = 1000L)
params <- calibrate_dgp_params()
mcar <- missing_conditions[1, ]
one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  do.call(rbind, lapply(if (u$model == "Poisson") study_rates else 0.3, function(rate) {
    cond <- condition_no(u$model, u$n, rate, 1L)
    miss <- make_mask(dat$x, dat$y, rate, "MCAR", "NONE", 0, u$repetition)
    v <- rowMeans(vapply(seq_len(M_IMP), function(j) {
      seed <- function(method) seed_of("impute", cond, method_no[[method]], j, u$repetition)
      set.seed(seed("pmm_d5"))
      std <- impute("pmm_d5", dat$y, !miss, dat$x)$y
      set.seed(seed("pmm_d5"))
      by_mice <- mice::mice.impute.pmm(dat$y, !miss, matrix(dat$x, ncol = 1, dimnames = list(NULL, "x")), donors = 5L)
      set.seed(seed("pmm_adj"))
      adj <- impute("pmm_adj", dat$y, !miss, dat$x)$y
      c(diff_from_mice = max(abs(std[miss] - by_mice)), xi_std = xi_tieavg(dat$x, std), xi_adj = xi_tieavg(dat$x, adj), sum_std = sum(std[miss] * dat$x[miss]),
        sum_adj = sum(adj[miss] * dat$x[miss]))
    }, numeric(5)))
    result_row(u, rate, mcar, "pmm", v)
  }))
}
units <- make_units(cfg$reps, main_models, if (cfg$smoke) 100L else c(100L, 1000L))
units <- units[units$n == 1000 | units$model %in% c("Linear", "Poisson"), ]
run_chunked(one_unit, units, cfg)
