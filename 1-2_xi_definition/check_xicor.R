# 1-2 ξ の定義と性質：式 (1.2) の計算が XICOR::calculateXI と一致することを確かめる（連続データ 20 組、n = 500）
#   使い方：Rscript 1-2_xi_definition/check_xicor.R
source("4_common_methods/functions/load.R", encoding = "UTF-8")
fix_rng()
params <- calibrate_dgp_params()
d <- vapply(1:20, function(i) {
  dat <- generate_data(continuous_models[(i %% 3) + 1], 500L, seed = 500 + i, params = params)
  xi <- XICOR::calculateXI(dat$x, dat$y)
  c(random_ties = abs(xi_random_ties(dat$x, dat$y)$xi - xi), tieavg = abs(xi_tieavg(dat$x, dat$y) - xi))
}, numeric(2))
print(apply(d, 1, max))
stopifnot(max(d) < 1e-10)
cat("OK：XICOR::calculateXI との差の最大は 1e-10 未満\n")
