# 6 検討2の集計：Table 6・7、Figure 6
#   使い方：Rscript 6_study2/03_summarise.R → results/summary.csv、table06.csv、table07.csv、figure06.png
source("4_common_methods/functions/load.R", encoding = "UTF-8")
source("4_common_methods/functions/plot_style.R", encoding = "UTF-8")
dir <- "6_study2"
raw <- read_raw(dir, "main", "poisson_pmm")
cmp <- raw %>% filter(method == "complete") %>% select(repetition, model, n, rate, c_xi = xi, c_spearman = spearman, c_pearson = pearson)
d <- raw %>% filter(method != "complete") %>% left_join(cmp, by = c("repetition", "model", "n", "rate")) %>%
  mutate(diff_xi = xi - c_xi,                       # ξ の完全データとの差
         contribution = xi - xi_replaced,           # 共有ペアの寄与
         rest = xi_replaced - c_xi,                 # 残り
         diff_spearman = spearman - c_spearman, diff_pearson = pearson - c_pearson,
         type2 = q_shared - type1)                  # 共有ペアのうち、欠測個体とそのドナー自身
vars <- c("diff_xi", "q_shared", "contribution", "rest", "diff_spearman", "diff_pearson", "type1", "type2")
S <- d %>% group_by(model, n, rate, method) %>% summarise(reps = n(), across(all_of(vars), list(mean = mean, mcse = mcse)), .groups = "drop")
write_csv(as.data.frame(S), file.path(dir, "results", "summary.csv"))
A <- S %>% mutate(g = grp_of(model)) %>% group_by(g, n, rate, method) %>%
  summarise(across(ends_with("_mean"), mean), across(ends_with("_mcse"), mcse_avg), .groups = "drop") %>% rename_with(~ sub("_mean$", "", .x))
donor_d <- c(pmm_d1 = 1, pmm_d3 = 3, pmm_d5 = 5, pmm_d10 = 10, pmm_d20 = 20)
rows <- A %>% filter(g == "cont3", n == 1000, rate == 0.3) %>% arrange(match(method, names(method_labels))) %>% mutate(label = unname(method_labels[method]))

# ---- Table 6：n = 1000、欠測率 .3。ポアソンの列のほかは連続 3 モデルの平均 ----
pois <- A %>% filter(g == "Poisson", n == 1000, rate == 0.3) %>% select(method, diff_xi_poisson = diff_xi, diff_xi_poisson_mcse = diff_xi_mcse)
t6 <- rows %>% left_join(pois, by = "method") %>%
  mutate(across(starts_with(c("q_shared", "contribution", "rest")), ~ ifelse(method == "mice_norm", NA, .x))) %>%
  select(label, method, diff_xi, q_shared, contribution, rest, diff_spearman, diff_pearson, diff_xi_poisson,
         diff_xi_mcse, rest_mcse, diff_spearman_mcse, diff_pearson_mcse, diff_xi_poisson_mcse)
write_csv(as.data.frame(t6), file.path(dir, "results", "table06.csv"))

# ---- Table 7：共有ペアの内訳（前者の目安 = .3²/d）と、ドナーとの X の距離 ----
dist <- read_raw(dir, "donor_distance") %>% group_by(model, method) %>% summarise(v = mean(donor_distance), .groups = "drop") %>%
  group_by(method) %>% summarise(donor_distance = mean(v), .groups = "drop")
t7 <- rows %>% filter(method != "mice_norm") %>% mutate(type1_expected = 0.3^2 / donor_d[method]) %>% left_join(dist, by = "method") %>%
  select(label, method, q_shared, type1, type2, type1_expected, donor_distance)
write_csv(as.data.frame(t7), file.path(dir, "results", "table07.csv"))

# ---- Figure 6：上段は n による変化（欠測率 .3）、下段は欠測率による変化（n = 1000） ----
m2 <- c("pmm_d5", "pmm_adj", "mice_norm")
D <- A %>% filter(method %in% m2) %>% mutate(method_f = factor(meth_lab[method], levels = meth_lab[m2]), g_f = factor(grp_lab[g], levels = grp_lab))
panel <- function(data, x, xlab) ggplot(data, aes(x = {{ x }}, y = diff_xi, colour = method_f, shape = method_f, group = method_f)) +
  geom_hline(yintercept = 0, colour = ink$axis, linewidth = 0.3) + geom_line(linewidth = 0.5) + geom_point(size = 1.4) +
  facet_wrap(vars(g_f), ncol = 2) + scale_meth(m2) + labs(x = xlab, y = "ξ の完全データとの差") + base_theme
p <- wrap_plots(panel(D %>% filter(rate == 0.3), factor(n), "標本サイズ n"),
                panel(D %>% filter(n == 1000), factor(nz(rate, 1)), "欠測率"), ncol = 1, guides = "collect", axis_titles = "collect") &
  theme(legend.position = "top", legend.justification = "left")
save_figure(p, file.path(dir, "results", "figure06.png"), height = 10)
