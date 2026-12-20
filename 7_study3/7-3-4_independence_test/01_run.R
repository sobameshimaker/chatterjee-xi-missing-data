# 7-3 (4) 独立性の検定：X と Y が独立な条件と、関係のある条件で、ξn による片側の検定を行う
#   独立な条件：同じモデルから 2 回生成したデータの、1 回目の X と 2 回目の Y を組にする（1 回目は関係のある条件と同じデータ）
#   検定：完全データとリストワイズ削除は z = ξn / √(0.4/n′)。多重代入は、代入内分散を 0.4/n として Rubin のルールで統合し、t 分布で検定する
#   条件：線形・二次・指数・逆U字 × n = 100, 300, 1000、欠測率 .3、MCAR と MAR・MNAR（β = 2。逆U字は MCAR と MAR だけ）、5000 反復
#   使い方：R_LIBS=~/R/mice-new Rscript 7_study3/7-3-4_independence_test/01_run.R --workers=30（mice 3.20.0）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
require_mice("3.20.0")
cfg <- run_config("7_study3/7-3-4_independence_test", "main", reps = 5000L)
params <- calibrate_dgp_params()
models <- c(continuous_models, "InvU")
ns <- c(100L, 300L, 1000L)
conds_for <- function(model) subset(missing_conditions, beta %in% c(0, 2) & (model != "InvU" | mech != "MNAR"))
cond_no <- function(u, k) (match(u$model, models) - 1L) * 15L + (match(u$n, ns) - 1L) * 5L + k
p_normal <- function(est, n) 1 - stats::pnorm(est / sqrt(0.4 / n))
p_rubin <- function(q, n) {
  P <- rubin_pool(q, rep(0.4 / n, length(q)))
  1 - stats::pt(P[["est"]] / P[["se"]], P[["df"]])
}

one_unit <- function(u) {
  fix_rng()
  related <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  independent <- data.frame(x = related$x, y = generate_data(u$model, u$n, data_seed(u$model, 50000L + u$repetition), params)$y)
  conds <- conds_for(u$model)
  rows <- list()
  for (type in c("related", "independent")) {
    dat <- if (type == "related") related else independent
    est <- xi_tieavg(dat$x, dat$y)
    rows[[length(rows) + 1L]] <- result_row(u, 0, complete_condition, "complete", c(est = est, p = p_normal(est, u$n)), type = type)
    for (k in seq_len(nrow(conds))) {
      cl <- conds[k, ]
      miss <- make_mask(dat$x, dat$y, 0.3, cl$mech, cl$dir, cl$beta, u$repetition)
      est <- xi_tieavg(dat$x[!miss], dat$y[!miss])
      rows[[length(rows) + 1L]] <- result_row(u, 0.3, cl, "listwise", c(est = est, p = p_normal(est, sum(!miss))), type = type)
      for (method in c("pmm_d5", "pmm_adj", "mice_norm", if (u$model == "InvU") "mice_norm_x2")) {
        q <- vapply(seq_len(M_IMP), function(j) {
          set.seed(seed_section("impute", cond_no(u, k), method_no[[method]], j, u$repetition))
          xi_tieavg(dat$x, impute(method, dat$y, !miss, dat$x)$y)
        }, numeric(1))
        rows[[length(rows) + 1L]] <- result_row(u, 0.3, cl, method, c(est = mean(q), p = p_rubin(q, u$n)), type = type)
      }
    }
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, if (cfg$smoke) c("Linear", "InvU") else models, if (cfg$smoke) 100L else ns), cfg)
