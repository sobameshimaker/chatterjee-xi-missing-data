# 6 検討2：ドナーの選び方だけを変えた PMM を比べて、ξ が過大推定される原因を特定する
#   条件：4 モデル × n = 100, 300, 1000, 3000 × 欠測率 .1〜.5、MCAR、2000 反復
#   手法：標準PMM（d = 1, 3, 5, 10, 20）、重複なしPMM、ベイズ線形回帰（いずれも 5 個の代入データの平均）
#   使い方：
#     Rscript 6_study2/01_run.R --part=main --workers=30                                  （mice 3.19.0）
#     R_LIBS=~/R/mice-new Rscript 6_study2/01_run.R --part=poisson_pmm --workers=30       （mice 3.20.0。ポアソンの PMM）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
part <- match.arg(parse_args(list(part = "main"))$part, c("main", "poisson_pmm"))
require_mice(if (part == "main") "3.19.0" else "3.20.0")
cfg <- run_config("6_study2", part, reps = 2000L)
params <- calibrate_dgp_params()
models <- if (part == "main") main_models else "Poisson"
ns <- study2_ns
rates <- study2_rates
if (cfg$smoke) {
  models <- intersect(c("Linear", "Poisson"), models)
  ns <- 100L
  rates <- c(0.1, 0.3)
}
pmm_methods <- c("pmm_d1", "pmm_d3", "pmm_d5", "pmm_d10", "pmm_d20", "pmm_adj")
methods_for <- function(model) if (part == "poisson_pmm") pmm_methods else c(if (model != "Poisson") pmm_methods, "mice_norm")
mcar <- missing_conditions[1, ]

# X のタイの並び順を 1 つに決めて、ξn・ρ・r と共有ペアを求める
measure <- function(x, y, miss, donor) {
  res <- xi_random_ties(x, y)
  c(xi = res$xi, shared_pairs(res, miss, donor), spearman = stats::cor(x, y, method = "spearman"), pearson = stats::cor(x, y))
}

one_unit <- function(u) {
  fix_rng()
  dat <- generate_data(u$model, u$n, data_seed(u$model, u$repetition), params)
  rows <- list()
  for (rate in rates) {
    miss <- make_mask_study2(u$n, rate, u$repetition)
    seed <- function(kind, method, j) seed_study2(kind, u$model, u$n, rate, method, j, u$repetition)
    set.seed(seed("ties", "complete", 0L))
    complete <- measure(dat$x, dat$y, rep(FALSE, u$n), rep(NA_integer_, u$n))
    if (part == "main") rows[[length(rows) + 1L]] <- result_row(u, rate, mcar, "complete", complete)
    for (method in methods_for(u$model)) {
      v <- if (!any(miss)) complete else rowMeans(vapply(seq_len(M_IMP), function(j) {
        set.seed(seed("impute", method, j))
        imp <- impute(method, dat$y, !miss, dat$x)
        set.seed(seed("ties", method, j))
        measure(dat$x, imp$y, miss, imp$donor)
      }, complete))
      rows[[length(rows) + 1L]] <- result_row(u, rate, mcar, method, v)
    }
  }
  do.call(rbind, rows)
}
run_chunked(one_unit, make_units(cfg$reps, models, ns), cfg)
