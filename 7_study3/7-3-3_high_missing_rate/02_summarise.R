# 7-3 (3) 欠測率が高い場合の集計：Table 15、Figure 12 と、補正した標準PMMの ξn の平均
#   使い方：Rscript 7_study3/7-3-3_high_missing_rate/02_summarise.R → results/table15.csv、figure12.png、mean_xi.csv
source("4_common_methods/functions/load.R", encoding = "UTF-8")
source("4_common_methods/functions/plot_style.R", encoding = "UTF-8")
dir <- "7_study3/7-3-3_high_missing_rate"
raw <- read_raw(dir, "main", "poisson_pmm")
A <- raw %>% group_by(model, rate, n, method) %>%
  summarise(difference = mean(xi - xi_complete), difference_mcse = mcse(xi - xi_complete), donor_distance = mean(donor_distance), q_shared = mean(q_shared),
            released = mean(released), mean_xi = mean(xi), mean_xi_corrected = mean(xi_corrected), .groups = "drop") %>%
  mutate(g = grp_of(model)) %>% group_by(g, rate, n, method) %>%
  summarise(across(c(difference, donor_distance, q_shared, released, mean_xi, mean_xi_corrected), mean), difference_mcse = mcse_avg(difference_mcse), .groups = "drop")
message("ξ の差のモンテカルロ標準誤差の最大：", signif(max(A$difference_mcse), 2))
t15 <- A %>% select(g, rate, n, method, difference, donor_distance, q_shared, released) %>%
  pivot_wider(names_from = method, values_from = c(difference, donor_distance, q_shared, released)) %>% select(-released_pmm_d5) %>%
  select(g, rate, n, starts_with("difference"), starts_with("donor_distance"), starts_with("q_shared"), released_pmm_adj)
write_csv(as.data.frame(t15), file.path(dir, "results", "table15.csv"))

# 本文：n = 100・欠測率 .8 では ξn の平均が負になる（重複なしPMMと、補正した標準PMM）
mx <- A %>% select(g, rate, n, method, mean_xi, mean_xi_corrected) %>% pivot_wider(names_from = method, values_from = c(mean_xi, mean_xi_corrected)) %>%
  select(g, rate, n, pmm_d5 = mean_xi_pmm_d5, corrected = mean_xi_corrected_pmm_d5, pmm_adj = mean_xi_pmm_adj)
write_csv(as.data.frame(mx), file.path(dir, "results", "mean_xi.csv"))

D <- A %>% mutate(method_f = factor(meth_lab[method], levels = meth_lab[c("pmm_d5", "pmm_adj")]), g_f = factor(grp_lab[g], levels = grp_lab), rate_f = rate_lab(rate))
p <- ggplot(D, aes(x = n, y = difference, colour = method_f, shape = method_f)) +
  geom_hline(yintercept = 0, colour = ink$axis, linewidth = 0.3) + geom_line(linewidth = 0.5) + geom_point(size = 1.4) + facet_grid(g_f ~ rate_f) +
  scale_x_log10(breaks = study_ns, expand = expansion(mult = 0.1)) + scale_meth(c("pmm_d5", "pmm_adj")) +
  labs(x = "標本サイズ n", y = "ξ の完全データとの差（MCAR）") + base_theme +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), panel.spacing.x = grid::unit(0.9, "lines"))
save_figure(p, file.path(dir, "results", "figure12.png"), height = 9)
