# 4-2 (4)・(7) の確認の集計
#   使い方：Rscript 4_common_methods/4-2-4_imputation_checks/03_summarise.R → results/same_as_mice.csv、processing_order.csv
source("4_common_methods/functions/load.R", encoding = "UTF-8")
dir <- "4_common_methods/4-2-4_imputation_checks"
key <- c("model", "n", "rate", "mech", "dir", "beta")

# 標準PMMと mice.impute.pmm の代入値の差、mice の版の間の差（どちらも最大値。ξn と、代入値 × X の合計で比べる）
old <- read_raw(dir, "mice_3.19.0")
new <- read_raw(dir, "mice_new")
m <- merge(old, new, by = c("repetition", key), suffixes = c("_old", "_new"))
v <- c("xi_std", "xi_adj", "sum_std", "sum_adj")
same <- by_group(m, key, function(d) data.frame(reps = nrow(d), diff_from_mice_old = max(d$diff_from_mice_old), diff_from_mice_new = max(d$diff_from_mice_new),
  lapply(stats::setNames(nm = paste0("version_diff_", v)), function(k) { k <- sub("version_diff_", "", k); max(abs(d[[paste0(k, "_old")]] - d[[paste0(k, "_new")]])) })))
write_csv(same, file.path(dir, "results", "same_as_mice.csv"), digits = 10)

# 重複なしPMMの処理順による、ξ のバイアスの差（大きい順 − 小さい順）
ord <- by_group(read_raw(dir, "processing_order"), key, function(d) {
  diff <- d$descending - d$ascending
  data.frame(reps = nrow(d), difference = mean(diff), mcse = mcse(diff))
})
write_csv(ord, file.path(dir, "results", "processing_order.csv"))
cat("差の絶対値の最大：", signif(max(abs(ord$difference)), 2), "\n")
