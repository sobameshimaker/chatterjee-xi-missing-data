# 9 課題と展望：ドナーの選び方を変える midastouch（mice の既定の設定）と、標準PMM・重複なしPMMの比較
#   条件：線形と逆U字 × n = 100, 1000、欠測率 .3、MCAR と MAR（β = 2）、1000 反復
#   使い方：R_LIBS=~/R/mice-new Rscript 9_midastouch/01_run.R --workers=30（mice 3.20.0）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
require_mice("3.20.0")
cfg <- run_config("9_midastouch", "main", reps = 1000L)
params <- calibrate_dgp_params()
models <- c("Linear", "InvU")
ns <- c(100L, 1000L)
conds <- subset(missing_conditions, mech == "MCAR" | (mech == "MAR" & beta == 2))
cond_no <- function(u, k) (match(u$model, models) - 1L) * 6L + (match(u$n, ns) - 1L) * 3L + k
one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  rows <- list()
  for (k in seq_len(nrow(conds))) {
    cl <- conds[k, ]
    miss <- make_mask(dat$x, dat$y, 0.3, cl$mech, cl$dir, cl$beta, u$repetition)
    for (method in c("pmm_d5", "pmm_adj", "midastouch")) {
      seed <- function(kind) function(j) seed_section(kind, cond_no(u, k), method_no[[method]], j, u$repetition)
      v <- xi_mi(method, dat$x, dat$y, miss, seed_imp = seed("impute"), seed_pairs = seed("pairs"))
      rows[[length(rows) + 1L]] <- result_row(u, 0.3, cl, method, v[c("est", "q_shared")])
    }
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, models, if (cfg$smoke) 100L else ns), cfg)
