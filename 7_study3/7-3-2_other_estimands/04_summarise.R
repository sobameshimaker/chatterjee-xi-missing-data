# 7-3 (2) ξ 以外の推定対象の集計：Table 12〜14 と、ρ・τ のバイアス
#   使い方：Rscript 7_study3/7-3-2_other_estimands/04_summarise.R → results/table12.csv〜table14.csv、summary.csv、summary_poisson.csv、rank_correlation_bias.csv
source("4_common_methods/functions/load.R", encoding = "UTF-8")
source("4_common_methods/functions/plot_style.R", encoding = "UTF-8")
dir <- "7_study3/7-3-2_other_estimands"
key <- c("model", "rate", "mech", "dir", "beta", "method")
summarise_intervals <- function(raw) {
  raw$truth <- truth_of(raw$model, raw$estimand)
  raw %>% group_by(across(all_of(c("estimand", key)))) %>%
    summarise(reps = n(), bias = mean(est - truth), cover = mean(lo <= truth & truth <= hi), width = mean(hi - lo), .groups = "drop") %>%
    mutate(cover_mcse = mcse_prop(cover, reps))
}
S <- summarise_intervals(read_raw(dir, "bootstrap"))
write_csv(as.data.frame(S), file.path(dir, "results", "summary.csv"))

# ---- Table 12：連続 3 モデルの平均（MAR は β = 1） ----
order_estimand <- function(d) d %>% mutate(estimand = factor(estimand, levels = c("mean_y", "sd_y", "q10_y", "q90_y", "slope", "pearson"))) %>% arrange(estimand)
t12 <- order_estimand(S) %>% group_by(estimand, rate, mech, dir, method) %>% summarise(cover = mean(cover), cover_mcse = mcse_avg(cover_mcse), .groups = "drop")
message("被覆率（3 モデルの平均）のモンテカルロ標準誤差の最大：", signif(max(t12$cover_mcse), 2))
t12 <- row_order(as.data.frame(t12 %>% select(-cover_mcse) %>% pivot_wider(names_from = estimand, values_from = cover)))
t12 <- t12[order(t12$rate), ]
write_csv(cbind(rate = t12$rate, condition = cell_name(t12$mech, t12$dir), label = unname(method_labels[t12$method]), t12[-(1:4)]), file.path(dir, "results", "table12.csv"))
# ---- Table 13：完全データ、モデル別 ----
t13 <- order_estimand(S) %>% filter(method == "complete") %>% select(model, estimand, cover) %>% pivot_wider(names_from = estimand, values_from = cover) %>%
  arrange(match(model, continuous_models))
write_csv(as.data.frame(t13), file.path(dir, "results", "table13.csv"))
# ---- Table 14：ポアソンモデル（MAR は β = 1）。本文で述べる傾きと r のバイアスは summary_poisson.csv ----
P <- order_estimand(summarise_intervals(read_raw(dir, "poisson_intervals")))
message("被覆率（ポアソン）のモンテカルロ標準誤差の最大：", signif(max(P$cover_mcse), 2))
write_csv(as.data.frame(P), file.path(dir, "results", "summary_poisson.csv"))
t14 <- row_order(as.data.frame(P %>% select(estimand, rate, mech, dir, method, cover) %>% pivot_wider(names_from = estimand, values_from = cover)))
t14 <- t14[order(t14$rate), ]
write_csv(cbind(rate = t14$rate, condition = cell_name(t14$mech, t14$dir), label = unname(method_labels[t14$method]), t14[-(1:4)]), file.path(dir, "results", "table14.csv"))
# ---- 本文：ρ と τ のバイアス ----
rk <- read_raw(dir, "rank_correlations") %>% pivot_longer(c(spearman, kendall), names_to = "estimand", values_to = "est")
rk$truth <- truth_of(rk$model, rk$estimand)
B <- rk %>% group_by(estimand, model, rate, mech, dir, method) %>% summarise(bias = mean(est - truth), bias_mcse = mcse(est), .groups = "drop") %>%
  group_by(estimand, rate, mech, dir, method) %>% summarise(bias = mean(bias), bias_mcse = mcse_avg(bias_mcse), .groups = "drop")
write_csv(as.data.frame(B), file.path(dir, "results", "rank_correlation_bias.csv"))
