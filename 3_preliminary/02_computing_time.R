# 3 予備的検討：1 回の計算にかかる時間（Table 2）。線形モデル、n = 100〜3000、ミリ秒の中央値
#   使い方：Rscript 3_preliminary/02_computing_time.R（値は計算機によって変わる。ほかの計算と同時に実行しない）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
dir.create("3_preliminary/results", showWarnings = FALSE)
params <- calibrate_dgp_params()
fns <- list(
  xi = function(x, y) XICOR::calculateXI(x, y),
  pearson = function(x, y) stats::cor(x, y),
  spearman = function(x, y) stats::cor(x, y, method = "spearman"),
  kendall = function(x, y) stats::cor(x, y, method = "kendall"),
  dcor = dcor_v, mic = mic_stat, hsic = hsic_norm)
times_of <- function(index, n) {  # 測る回数
  if (index %in% c("xi", "pearson", "spearman")) return(100L)
  if (index == "kendall") return(if (n >= 3000L) 10L else 50L)
  if (n >= 3000L) 3L else if (n >= 1000L) 10L else 30L
}
tab <- do.call(rbind, lapply(c(100L, 300L, 1000L, 3000L), function(n) {
  d <- generate_data("Linear", n, seed = 28000000L + n, params = params)
  do.call(rbind, lapply(names(fns), function(index) {
    f <- fns[[index]]
    invisible(f(d$x, d$y))   # 1 回目は読み込みなどの時間を含むので測らない
    mb <- microbenchmark::microbenchmark(f(d$x, d$y), times = times_of(index, n))
    data.frame(index = index, n = n, median_ms = stats::median(mb$time) / 1e6, times = nrow(mb))
  }))
}))
write_csv(tab, "3_preliminary/results/table02.csv")
