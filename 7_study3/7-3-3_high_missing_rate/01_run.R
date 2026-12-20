# 7-3 (3) 欠測率が高い場合：標準PMMと重複なしPMMの、ξ の完全データとの差、ドナーとの X の距離、共有ペアの割合、除外の解除
#   条件：4 モデル × n = 100, 300, 1000, 3000 × 欠測率 .3, .5, .7, .8、MCAR、1000 反復
#   使い方：
#     Rscript 7_study3/7-3-3_high_missing_rate/01_run.R --part=main --workers=30                              （mice 3.19.0。連続 3 モデル）
#     R_LIBS=~/R/mice-new Rscript 7_study3/7-3-3_high_missing_rate/01_run.R --part=poisson_pmm --workers=30   （mice 3.20.0。ポアソン）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
part <- match.arg(parse_args(list(part = "main"))$part, c("main", "poisson_pmm"))
require_mice(if (part == "main") "3.19.0" else "3.20.0")
cfg <- run_config("7_study3/7-3-3_high_missing_rate", part, reps = 1000L)
params <- calibrate_dgp_params()
models <- if (part == "main") continuous_models else "Poisson"
rates <- if (cfg$smoke) c(0.3, 0.8) else c(0.3, 0.5, 0.7, 0.8)
mcar <- missing_conditions[1, ]
# 欠測率 .3・.5 の代入は 7-3 (1) と同じシード。.7・.8 は、.3・.5 の条件の番号と、手法の番号 + 8 を使う
seed_imp <- function(u, rate, method, j) {
  high <- rate > 0.5
  seed_of("impute", condition_no(u$model, u$n, if (high) c(`0.7` = 0.3, `0.8` = 0.5)[[format(rate)]] else rate, 1L), method_no[[method]] + if (high) 8L else 0L, j, u$repetition)
}

one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  xi_complete <- xi_tieavg(dat$x, dat$y)
  rows <- list()
  for (rate in rates) {
    miss <- make_mask(dat$x, dat$y, rate, mcar$mech, mcar$dir, mcar$beta, u$repetition)
    for (method in c("pmm_d5", "pmm_adj")) {
      v <- rowMeans(vapply(seq_len(M_IMP), function(j) {
        set.seed(seed_imp(u, rate, method, j))
        imp <- impute(method, dat$y, !miss, dat$x)
        s <- shared_pair_rate(dat$x, imp$y, miss, imp$donor)
        xi <- xi_tieavg(dat$x, imp$y)
        c(xi = xi, xi_corrected = 1 - (1 - xi) / (1 - s), donor_distance = donor_distance(dat$x, miss, imp$donor), q_shared = s,
          released = if (method == "pmm_adj") imp$released / sum(miss) else 0)
      }, numeric(5)))
      rows[[length(rows) + 1L]] <- result_row(u, rate, mcar, method, v, xi_complete = xi_complete, n_obs = sum(!miss))
    }
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, models, if (cfg$smoke) 100L else study_ns), cfg)
