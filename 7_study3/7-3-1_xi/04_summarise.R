# 7-3 (1) ξ の点推定と区間推定の集計：Table 8〜11、Figure 7〜12
#   点推定は 01、多重代入の区間は 02 の結果。完全データとリストワイズ削除の区間は 01 の結果
#   使い方：Rscript 7_study3/7-3-1_xi/04_summarise.R → results/
source("4_common_methods/functions/load.R", encoding = "UTF-8")
source("4_common_methods/functions/plot_style.R", encoding = "UTF-8")
dir <- "7_study3/7-3-1_xi"
out <- function(name) file.path(dir, "results", name)
key <- c("model", "n", "rate", "mech", "dir", "beta", "method")
single <- c("complete", "listwise")
summarise_raw <- function(raw) {
  raw$truth <- truth_of(raw$model, "xi")
  by_group(add_corrected_rows(raw), key, evaluate_intervals)
}
raw_point <- read_raw(dir, "main", "poisson_pmm")
raw_beta2 <- read_raw(dir, "intervals_beta2")
raw_all <- read_raw(dir, "intervals_all")
point <- summarise_raw(raw_point)
beta2 <- summarise_raw(raw_beta2)
all_sub <- summarise_raw(raw_all)

# 1 つの表にする：バイアスと RMSE は点推定から、被覆率（cover）と区間幅（width）は本文の図表で使う区間から
cover_cols <- c(cover = "_cover", cover_mcse = "_cover_mcse", width = "_width", width_mcse = "_width_mcse", interval_reps = "_reps")
pick <- function(d, type) { d[names(cover_cols)] <- d[paste0(type, cover_cols)]; d[c(key, names(cover_cols))] }
combine <- function(mi) {
  merge(point[c(key, "reps", "bias", "bias_mcse", "rmse", "rmse_mcse")], rbind(pick(point[point$method %in% single, ], "rubin"), pick(mi, "sub")), by = key)
}
S <- combine(all_sub)
S <- S[order(match(S$model, names(mod_lab)), S$n, S$rate, S$beta, match(S$method, c("complete", names(meth_lab)))), ]
write_csv(row_order(S), out("summary.csv"))
wide <- function(d, vars) {  # モデルを列に並べる
  d <- row_order(d)
  w <- d %>% select(all_of(c("mech", "dir", "method", "model", vars))) %>%
    pivot_wider(names_from = model, values_from = all_of(vars), names_glue = "{model}_{.value}", names_vary = "slowest")
  cbind(condition = cell_name(w$mech, w$dir), label = unname(method_labels[w$method]), as.data.frame(w[-(1:3)]))
}

# ---- Table 8・9：連続 3 モデル、n = 1000、欠測率 .3、β = 2 ----
T89 <- combine(beta2)
T89 <- T89[T89$model %in% continuous_models & T89$n == 1000 & T89$rate %in% c(0, 0.3) & T89$beta %in% c(0, 2), ]
T89 <- T89[order(match(T89$model, names(mod_lab))), ]
write_csv(wide(T89, c("bias", "rmse", "bias_mcse", "rmse_mcse")), out("table08.csv"))
write_csv(wide(T89, c("cover", "width", "cover_mcse", "width_mcse")), out("table09.csv"))

# ---- Table 10：Rubin のルールによる区間と部分標本による区間。注の、分散の内訳（推定値の反復間の分散に対する比） ----
sds <- point[point$method == "complete" & point$n == 1000, ]
parts <- by_group(raw_beta2, key, function(d) data.frame(within = mean(d$ubar), between = (1 + 1 / M_IMP) * mean(d$b)))
t10 <- merge(beta2, parts, by = key, all.x = TRUE)
t10$within_ratio <- t10$within / t10$emp_sd^2
t10$between_ratio <- t10$between / t10$emp_sd^2
t10$total_ratio <- t10$rubin_se_ratio^2
t10$var_vs_complete <- (t10$emp_sd / sds$emp_sd[match(t10$model, sds$model)])^2
t10 <- row_order(t10[order(match(t10$model, names(mod_lab))), ])
t10 <- cbind(condition = cell_name(t10$mech, t10$dir), label = unname(method_labels[t10$method]),
             t10[c("model", paste0("rubin", c("_cover", "_width", "_se_ratio", "_cover_debiased")), paste0("sub", c("_cover", "_width", "_se_ratio", "_cover_debiased")),
                   "within_ratio", "between_ratio", "total_ratio", "var_vs_complete")])
write_csv(t10[t10$model == "Linear", ], out("table10.csv"))
write_csv(t10[t10$model != "Linear", ], out("table10_other_models.csv"))

# ---- Table 11：ポアソン、n = 1000、欠測率 .3、β = 2 ----
t11 <- row_order(S[S$model == "Poisson" & S$n == 1000 & S$rate %in% c(0, 0.3) & S$beta %in% c(0, 2), ])
write_csv(cbind(condition = cell_name(t11$mech, t11$dir), label = unname(method_labels[t11$method]),
                t11[c("bias", "rmse", "cover", "width", "bias_mcse", "rmse_mcse", "cover_mcse", "width_mcse", "reps", "interval_reps")]), out("table11.csv"))

# ---- Figure 12 の注：観測個体が少ないために除いた部分標本の割合 ----
excl <- by_group(raw_all, key, function(d) data.frame(excluded = mean(d$sub_rule / (d$sub_valid + d$sub_rule + d$sub_fail))))
write_csv(excl[order(-excl$excluded), ], out("excluded_subsamples.csv"))

# ---- Figure 7〜9：β による変化（連続 3 モデル、n = 1000、欠測率 .3） ----
m3 <- names(meth_lab)
fig_beta <- function(yvar, ylab, hline = NULL, band = NULL, reference = FALSE, y_axis = NULL, top = NULL) {  # top：いちばん上に描く手法
  d <- expand_mcar(S %>% filter(model %in% continuous_models, n == 1000, rate == 0.3)) %>%
    mutate(method_f = factor(meth_lab[method], levels = meth_lab), cell_f = factor(cell_name(mech, dir), levels = cells4),
           model_f = factor(mod_lab[model], levels = mod_lab[continuous_models]), bx = beta_pos(beta)) %>%
    arrange(method %in% top)
  ref <- S %>% filter(model %in% continuous_models, n == 1000, method == "complete") %>% mutate(model_f = factor(mod_lab[model], levels = mod_lab[continuous_models]))
  p <- ggplot(d, aes(x = bx, y = .data[[yvar]], colour = method_f, shape = method_f))
  if (!is.null(band)) p <- p + annotate("rect", xmin = -Inf, xmax = Inf, ymin = band[1], ymax = band[2], fill = ink$grid, alpha = 0.6)
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, colour = ink$axis, linewidth = 0.3)
  if (reference) p <- p + geom_hline(data = ref, aes(yintercept = .data[[yvar]]), colour = ink$muted, linewidth = 0.35, linetype = "22")
  p + geom_line(linewidth = 0.5) + geom_point(size = 1.3) + facet_grid(model_f ~ cell_f) + beta_axis + scale_meth(m3) + two_row_legend +
    labs(x = "β（欠測の強さ）", y = ylab) + base_theme + theme(panel.spacing.x = grid::unit(0.8, "lines")) + y_axis
}
reps_all <- max(all_sub$sub_reps)
save_figure(fig_beta("bias", "ξ のバイアス（推定値 − 真値）", hline = 0, top = "corrected"), out("figure07.png"), height = 12)
save_figure(fig_beta("cover", "95% 信頼区間の被覆率", hline = 0.95, band = cover_band(reps_all), reference = TRUE,
                     y_axis = scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = function(x) nz(x))), out("figure08.png"), height = 12)
save_figure(fig_beta("width", "95% 信頼区間の区間幅", reference = TRUE), out("figure09.png"), height = 12)

# ---- Figure 10：zip plot（線形、n = 1000、欠測率 .3） ----
cols <- c(key, "repetition", "est", "lo", "hi")
limits <- function(d, type) {
  if (type == "rubin") { d$lo <- d$rubin_lo; d$hi <- d$rubin_hi } else {
    half <- stats::qnorm(0.975) * sqrt(d$sub_var)
    d$lo <- d$est - half
    d$hi <- d$est + half
  }
  d[cols]
}
theta <- truth_of("Linear", "xi")
zc <- data.frame(mech = c("MCAR", "MAR", "MAR"), dir = c("NONE", "LEFT", "RIGHT"), beta = c(0, 2, 2), cell_lab = c("MCAR", "MAR-LEFT\nβ=2", "MAR-RIGHT\nβ=2"))
cov_cols <- c("真値を含む" = "#a8a6a0", "真値を含まない" = "#d6402b")
z <- rbind(limits(raw_point %>% filter(method == "listwise", model == "Linear", n == 1000, rate == 0.3), "rubin"),
           limits(add_corrected_rows(raw_beta2) %>% filter(model == "Linear"), "sub")) %>%
  inner_join(zc, by = c("mech", "dir", "beta")) %>%
  mutate(covers = lo <= theta & theta <= hi, ratio = abs(est - theta) / ((hi - lo) / 2)) %>%
  group_by(cell_lab, method) %>% mutate(centile = rank(ratio, ties.method = "first") / n(), cover = mean(covers), se = sqrt(cover * (1 - cover) / n())) %>% ungroup() %>%
  mutate(cov_f = factor(ifelse(covers, "真値を含む", "真値を含まない"), levels = names(cov_cols)), cell_f = factor(cell_lab, levels = zc$cell_lab),
         meth_f = factor(meth_lab[method], levels = meth_lab))
zl <- z %>% distinct(cell_f, meth_f, cover, se) %>% mutate(lo = cover - 1.96 * se, hi = cover + 1.96 * se, txt = sprintf("被覆率 %s\n[%s, %s]", nz(cover, 3), nz(lo, 3), nz(hi, 3)))
p <- ggplot(z) +
  geom_segment(aes(x = lo - theta, xend = hi - theta, y = centile, yend = centile, colour = cov_f), linewidth = 0.12, alpha = 0.9) +
  geom_vline(xintercept = 0, colour = ink$primary, linewidth = 0.35) +
  geom_hline(data = zl, aes(yintercept = lo), colour = ink$secondary, linewidth = 0.25) +
  geom_hline(data = zl, aes(yintercept = hi), colour = ink$secondary, linewidth = 0.25) +
  geom_hline(yintercept = 0.95, colour = ink$primary, linewidth = 0.35, linetype = "22") +
  geom_label(data = zl, aes(label = txt), x = -Inf, y = 0.5, hjust = -0.04, vjust = 0.5, size = 2.8, family = font_family,
             colour = ink$secondary, fill = ink$surface, label.size = 0, lineheight = 0.95) +
  facet_grid(meth_f ~ cell_f, labeller = labeller(meth_f = function(v) sub("^(リストワイズ|補正した|重複なし|ベイズ)\\s*", "\\1\n", v))) +
  scale_colour_manual(values = cov_cols, name = NULL) +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 0.95), labels = c("0", ".25", ".50", ".75", ".95")) +
  scale_x_continuous(breaks = c(-0.1, 0, 0.1), labels = c("−0.1", "0", "0.1")) +
  guides(colour = guide_legend(override.aes = list(linewidth = 1.2))) + base_theme +
  theme(panel.spacing.x = grid::unit(0.9, "lines"), strip.text.y = element_text(angle = 0, hjust = 0, lineheight = 0.95)) +
  labs(x = sprintf("95%% 信頼区間 − 真値（縦の実線 = 真値 %s）", nz(theta, 3)), y = "|推定値 − 真値| ÷ 区間の半幅 の分位")
save_figure(p, out("figure10.png"), height = 16)

# ---- Figure 11：標準PMMと重複なしPMMのバイアスの差（連続 3 モデルの平均、n = 1000）。注の、共有ペアの寄与（標準PMM − 補正した標準PMM）と割合 ----
shared <- by_group(raw_point[raw_point$method == "pmm_d5", ], key, function(d) data.frame(q_shared = mean(d$q_shared)))
d11 <- point %>% filter(model %in% continuous_models, n == 1000, method %in% c("pmm_d5", "pmm_adj", "corrected")) %>%
  select(all_of(key), bias) %>% pivot_wider(names_from = method, values_from = bias) %>%
  left_join(shared %>% select(-method), by = setdiff(key, "method")) %>%
  group_by(rate, mech, dir, beta) %>% summarise(difference = mean(pmm_d5 - pmm_adj), contribution = mean(pmm_d5 - corrected), q_shared = mean(q_shared), .groups = "drop")
write_csv(as.data.frame(d11), out("figure11.csv"))
D <- expand_mcar(d11) %>% mutate(dir_f = factor(dir, levels = c("LEFT", "RIGHT"), labels = c("LEFT（小さい側ほど欠測）", "RIGHT（大きい側ほど欠測）")),
                                rate_f = factor(rate_lab(rate)), bx = beta_pos(beta))
p <- ggplot(D, aes(x = bx, y = difference, colour = rate_f, shape = rate_f)) +
  geom_hline(yintercept = 0, colour = ink$axis, linewidth = 0.3) + geom_line(linewidth = 0.5) + geom_point(size = 1.4) + facet_grid(mech ~ dir_f) + beta_axis +
  scale_colour_manual(values = setNames(c(ink$secondary, ink$muted), rate_lab(study_rates)), name = NULL) +
  scale_shape_manual(values = setNames(c(16, 17), rate_lab(study_rates)), name = NULL) +
  labs(x = "β（欠測の強さ）", y = "ξ のバイアスの差（標準 PMM − 重複なし PMM）") + base_theme
save_figure(p, out("figure11.png"), height = 9.5)

# ---- Figure 12：MCAR の被覆率と n（モデル別） ----
D <- S %>% filter(mech == "MCAR") %>% mutate(method_f = factor(meth_lab[method], levels = meth_lab), model_f = factor(mod_lab[model], levels = mod_lab), rate_f = rate_lab(rate))
ref <- crossing(S %>% filter(method == "complete") %>% select(model, n, cover), rate_f = unique(D$rate_f)) %>% mutate(model_f = factor(mod_lab[model], levels = mod_lab))
p <- ggplot(D, aes(x = n, y = cover, colour = method_f, shape = method_f)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = cover_band(reps_all)[1], ymax = cover_band(reps_all)[2], fill = ink$grid, alpha = 0.6) +
  geom_hline(yintercept = 0.95, colour = ink$axis, linewidth = 0.3) +
  geom_line(data = ref, aes(x = n, y = cover), inherit.aes = FALSE, colour = ink$muted, linewidth = 0.4, linetype = "22") +
  geom_line(linewidth = 0.5) + geom_point(size = 1.3) + facet_grid(rate_f ~ model_f) +
  scale_x_log10(breaks = study_ns, expand = expansion(mult = 0.1)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), labels = function(x) nz(x)) + scale_meth(m3) + two_row_legend +
  labs(x = "標本サイズ n", y = "95% 信頼区間の被覆率（MCAR）") + base_theme +
  theme(panel.spacing.x = grid::unit(0.9, "lines"), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
save_figure(p, out("figure12.png"), height = 10)
