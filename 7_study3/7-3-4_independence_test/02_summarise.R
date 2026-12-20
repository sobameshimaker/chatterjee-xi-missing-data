# 7-3 (4) 独立性の検定の集計：Table 15（第1種の過誤率）、Table 16（検定力と、較正した検定力）
#   較正した検定力：独立な条件での推定値の上側 5% 点（小さい順に並べた ⌈0.95R⌉ 番目）を臨界値としたときの検定力
#   使い方：Rscript 7_study3/7-3-4_independence_test/02_summarise.R → results/summary.csv、table15.csv、table16.csv
source("4_common_methods/functions/load.R", encoding = "UTF-8")
source("4_common_methods/functions/plot_style.R", encoding = "UTF-8")
dir <- "7_study3/7-3-4_independence_test"
raw <- read_raw(dir, "main")
S <- by_group(raw, c("model", "n", "rate", "mech", "dir", "beta", "method"), function(d) {
  nul <- d[d$type == "independent", ]
  alt <- d[d$type == "related", ]
  critical <- sort(nul$est)[ceiling(0.95 * nrow(nul))]
  data.frame(reps = nrow(alt), type1 = mean(nul$p <= 0.05), power = mean(alt$p <= 0.05), calibrated_power = mean(alt$est > critical), mean_independent = mean(nul$est))
})
S[paste0(c("type1", "power", "calibrated_power"), "_mcse")] <- lapply(S[c("type1", "power", "calibrated_power")], mcse_prop, R = S$reps)
write_csv(S, file.path(dir, "results", "summary.csv"))
wide <- function(d, vars, by) {
  w <- row_order(d) %>% select(all_of(c("mech", "dir", "method", "model", "n", vars))) %>% arrange(match(model, c("Linear", "InvU")), n) %>%
    pivot_wider(names_from = all_of(by), values_from = all_of(vars), names_vary = "slowest")
  w <- row_order(as.data.frame(w))
  cbind(condition = cell_name(w$mech, w$dir), label = unname(method_labels[w$method]), w[!(names(w) %in% c("mech", "dir", "method", "n"))])
}
main <- S[S$model %in% c("Linear", "InvU"), ]
write_csv(wide(main, "type1", c("model", "n")), file.path(dir, "results", "table15.csv"))
write_csv(wide(main[main$n == 100, ], c("power", "calibrated_power"), "model"), file.path(dir, "results", "table16.csv"))
