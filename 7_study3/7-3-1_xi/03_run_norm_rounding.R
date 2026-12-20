# 7-3 (1) ξ の点推定と区間推定：ポアソンモデルの MAR-LEFT で、ベイズ線形回帰の代入値を四捨五入した場合（負の値は 0 にする）の ξ のバイアス
#   Table 11 と同じ条件（n = 1000、欠測率 .3、β = 2）・同じデータ・同じ代入値。1000 反復
#   使い方：Rscript 7_study3/7-3-1_xi/03_run_norm_rounding.R（数分）→ results/norm_rounding.csv
source("4_common_methods/functions/load.R", encoding = "UTF-8")
dir <- "7_study3/7-3-1_xi"
cfg <- run_config(dir, "norm_rounding", reps = 1000L)
params <- calibrate_dgp_params()
cl <- subset(missing_conditions, mech == "MAR" & dir == "LEFT" & beta == 2)
cond <- condition_no("Poisson", 1000L, 0.3, cl$cell_no)
one_unit <- function(u) {
  fix_rng()
  dat <- generate_data("Poisson", u$n, data_seed("Poisson", u$repetition), params)
  miss <- make_mask(dat$x, dat$y, 0.3, cl$mech, cl$dir, cl$beta, u$repetition)
  xi <- rowMeans(vapply(seq_len(M_IMP), function(j) {
    set.seed(seed_of("impute", cond, method_no[["mice_norm"]], j, u$repetition))
    y <- impute("mice_norm", dat$y, !miss, dat$x)$y
    y_round <- ifelse(miss, pmax(0, round(y)), y)
    c(as_is = xi_tieavg(dat$x, y), rounded = xi_tieavg(dat$x, y_round))
  }, numeric(2)))
  result_row(u, 0.3, cl, "mice_norm", xi)
}
raw <- run_chunked(one_unit, make_units(cfg$reps, "Poisson", 1000L), cfg)
v <- raw[c("as_is", "rounded")] - truth_of("Poisson", "xi")
write_csv(data.frame(imputed_values = c("そのまま", "四捨五入"), reps = nrow(v), bias = colMeans(v), bias_mcse = vapply(v, mcse, numeric(1))),
          file.path(dir, "results", if (cfg$smoke) "norm_rounding_smoke.csv" else "norm_rounding.csv"))
