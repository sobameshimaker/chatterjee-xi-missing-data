# 4-2 (2) 欠測の生成：Figure 3（線形、n = 1000、欠測率 .3 の 1 つの標本に、欠測条件ごとに欠測を生じさせた例）
#   使い方：Rscript 4_common_methods/4-2-2_missing/figure03.R
source("4_common_methods/functions/load.R", encoding = "UTF-8")
source("4_common_methods/functions/plot_style.R", encoding = "UTF-8")
dir <- "4_common_methods/4-2-2_missing/results"
dir.create(dir, showWarnings = FALSE)
fix_rng()
dat <- generate_data("Linear", 1000L, data_seed("Linear", 1L), calibrate_dgp_params())
P <- bind_rows(lapply(c("MAR", "MNAR"), function(mech) bind_rows(lapply(c("LEFT", "RIGHT"), function(di) bind_rows(lapply(betas, function(b) {
  data.frame(dat, miss = make_mask(dat$x, dat$y, 0.3, mech, di, b, rep_i = 1L), cell = paste0(mech, "-", di), beta = b)
})))))) %>% mutate(
  cell_f = factor(cell, levels = cells4),
  beta_f = factor(beta, levels = betas, labels = c("β = 0\n（MCAR）", paste0("β = ", betas[-1]))),
  kind = factor(miss, levels = c(FALSE, TRUE), labels = c("観測した点", "欠測した点（Y が欠測）")))
p <- ggplot(P %>% arrange(miss), aes(x = x, y = y)) +
  geom_point(aes(colour = kind, size = kind), alpha = 0.75, stroke = 0) +
  facet_grid(beta_f ~ cell_f) +
  scale_colour_manual(values = setNames(c("#2a78d6", "#a3a199"), levels(P$kind)), name = NULL) +
  scale_size_manual(values = setNames(c(0.45, 0.55), levels(P$kind)), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)), size = "none") +
  scale_x_continuous(breaks = c(0, 2, 4, 6)) + labs(x = "X", y = "Y") + base_theme +
  theme(strip.text.y = element_text(angle = 0, hjust = 0, lineheight = 0.95), panel.spacing.y = grid::unit(0.6, "lines"),
        panel.grid.major = element_line(colour = ink$grid, linewidth = 0.3))
save_figure(p, file.path(dir, "figure03.png"), height = 17)
