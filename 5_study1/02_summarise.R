# 5 検討1の集計：Table 5、Figure 4・5
#   使い方：Rscript 5_study1/02_summarise.R → results/summary.csv、table05.csv、figure04.png、figure05.png
source("4_common_methods/functions/load.R", encoding = "UTF-8")
source("4_common_methods/functions/plot_style.R", encoding = "UTF-8")
dir <- "5_study1"
raw <- read_raw(dir, "main", "poisson_pmm")
key <- c("model", "n", "rate", "mech", "dir", "beta", "method")
long <- do.call(rbind, lapply(index_names, function(i) cbind(raw[key], index = i, est = raw[[i]], truth = truth_of(raw$model, i))))
S <- as.data.frame(long %>% group_by(across(all_of(c("index", key)))) %>%
  summarise(reps = sum(is.finite(est)), truth = truth[1], bias = mean_na(est - truth), bias_mcse = mcse(est), rmse = sqrt(mean_na((est - truth)^2)), .groups = "drop"))
write_csv(S, file.path(dir, "results", "summary.csv"))
# 連続 3 モデルの平均と、ポアソン
A <- S %>% mutate(g = grp_of(model)) %>% group_by(index, g, n, rate, mech, dir, beta, method) %>%
  summarise(bias = mean(bias), bias_mcse = mcse_avg(bias_mcse), rmse = mean(rmse), .groups = "drop")

# ---- Table 5：連続 3 モデルの平均、n = 1000、欠測率 .3（MAR・MNAR は β = 1） ----
t5 <- A %>% filter(g == "cont3", n == 1000, rate %in% c(0, 0.3), beta %in% c(0, 1), !(mech == "MNAR" & dir == "LEFT"),
                   mech %in% c("COMPLETE", "MCAR") | !(method %in% c("mean", "regression"))) %>%
  mutate(index = factor(index, levels = index_names)) %>% arrange(index)
t5w <- t5 %>% select(mech, dir, method, index, bias) %>% pivot_wider(names_from = index, values_from = bias) %>%
  left_join(t5 %>% group_by(mech, dir, method) %>% summarise(mcse_xi = bias_mcse[index == "xi"], mcse_max = max(bias_mcse), .groups = "drop"), by = c("mech", "dir", "method"))
t5w <- row_order(as.data.frame(t5w))
write_csv(cbind(condition = cell_name(t5w$mech, t5w$dir), label = unname(method_labels[t5w$method]), t5w[-(1:2)]), file.path(dir, "results", "table05.csv"))

# ---- Figure 4・5：MCAR、欠測率 .3 ----
idx_lab <- c(xi = "ξ", pearson = "r", spearman = "ρ", kendall = "τ", dcor = "dCor", mic = "MIC", hsic = "HSIC")
m1 <- c("listwise", "pmm_d5", "mice_norm")
comp_key <- "完全データ（破線）"
A <- A %>% mutate(idx = factor(idx_lab[index], levels = idx_lab))
d1 <- A %>% filter(mech == "MCAR", rate == 0.3, method %in% m1) %>% mutate(method_f = factor(meth_lab[method], levels = meth_lab[m1]))
c1 <- A %>% filter(mech == "COMPLETE")
draw <- function(yvar, ylab, zero) {
  one <- function(gk) {
    p <- ggplot(d1 %>% filter(g == gk), aes(x = n, y = .data[[yvar]], colour = method_f, shape = method_f))
    if (zero) p <- p + geom_hline(yintercept = 0, colour = ink$axis, linewidth = 0.4)
    p + geom_line(data = c1 %>% filter(g == gk), aes(x = n, y = .data[[yvar]], linetype = comp_key), inherit.aes = FALSE, colour = ink$muted, linewidth = 0.4) +
      scale_linetype_manual(values = setNames("22", comp_key), name = NULL) +
      geom_line(linewidth = 0.5) + geom_point(size = 1.3) +
      facet_wrap(~ idx, nrow = 2) + scale_x_log10(breaks = c(100, 300, 1000), expand = expansion(mult = 0.12)) + scale_meth(m1) +
      guides(colour = guide_legend(order = 1), shape = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
      labs(x = "標本サイズ n", y = ylab, title = grp_lab[[gk]]) + base_theme +
      theme(panel.spacing.x = grid::unit(0.9, "lines"),
            plot.title = element_text(colour = ink$primary, face = "bold", size = rel(1.05), margin = margin(4, 0, 2, 0)))
  }
  (guide_area() / one("cont3") / one("Poisson")) + plot_layout(guides = "collect", heights = c(0.13, 1, 1)) &
    theme(legend.direction = "horizontal", legend.box = "vertical", legend.box.just = "left", legend.justification = "left",
          legend.spacing.y = grid::unit(1, "pt"))
}
save_figure(draw("bias", "バイアス（推定値 − 真値）", zero = TRUE), file.path(dir, "results", "figure04.png"), height = 17)
save_figure(draw("rmse", "RMSE", zero = FALSE), file.path(dir, "results", "figure05.png"), height = 17)
