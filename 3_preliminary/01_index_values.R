# 3 予備的検討：完全データでの ξn とほかの指標の値（Table 1）と、関係の形の散布図（Figure 1・2）
#   6 種類の関係（独立・線形・単調・U字・正弦波・円）と、本研究の 4 つのモデル。n = 1000 の標本 200 個の平均
#   使い方：Rscript 3_preliminary/01_index_values.R [--reps=200] [--cores=4]（--cores は Windows では 1）
source("4_common_methods/functions/load.R", encoding = "UTF-8")
source("4_common_methods/functions/plot_style.R", encoding = "UTF-8")
cfg <- parse_args(list(reps = 200L, cores = 4L))
dir <- "3_preliminary/results"
dir.create(dir, showWarnings = FALSE)
params <- calibrate_dgp_params()
N <- 1000L
shapes <- c(independent = "独立", linear = "線形", monotone = "単調（exp(3X)）", u_shape = "U字（X²）", sine = "正弦波", circle = "円")
study <- c(Linear = "線形", Quadratic = "二次", Poisson = "ポアソン", Exponential = "指数")
rels <- c(names(shapes), names(study))

generate_relationship <- function(rel, n, seed) {
  if (rel %in% names(study)) return(generate_data(rel, n, seed, params))
  set.seed(seed)
  if (rel == "circle") {
    th <- stats::runif(n, 0, 2 * pi)
    return(data.frame(x = cos(th) + stats::rnorm(n, 0, 0.05), y = sin(th) + stats::rnorm(n, 0, 0.05)))
  }
  x <- stats::runif(n, -1, 1)
  y <- switch(rel,
    independent = stats::rnorm(n, 0, 0.5),
    linear = x + stats::rnorm(n, 0, 1),
    monotone = exp(3 * x) + stats::rnorm(n, 0, 1),
    u_shape = x^2 + stats::rnorm(n, 0, 0.05),
    sine = sin(2 * pi * x) + stats::rnorm(n, 0, 0.1))
  data.frame(x = x, y = y)
}

# ---- Table 1 ----
tasks <- expand.grid(rep = seq_len(cfg$reps), k = seq_along(rels))
vals <- do.call(rbind, parallel::mclapply(seq_len(nrow(tasks)), function(i) {
  d <- generate_relationship(rels[tasks$k[i]], N, seed = 25000000L + 10000L * tasks$k[i] + tasks$rep[i])
  v <- all_indices(d$x, d$y)
  c(xi_xy = v[["xi"]], xi_yx = xi_tieavg(d$y, d$x), v[-1])
}, mc.cores = cfg$cores))
k <- factor(tasks$k, levels = seq_along(rels))
means <- apply(vals, 2, tapply, k, mean)
tab <- data.frame(relationship = rels, label = c(shapes, paste0(study, "（本研究）")), means, sd_xi_xy = tapply(vals[, "xi_xy"], k, stats::sd), reps = cfg$reps)
write_csv(tab, file.path(dir, "table01.csv"))

# ---- Figure 1・2：1 つの標本の散布図。見出しの値は Table 1 ----
scatter_theme <- theme_minimal(base_family = if (Sys.info()[["sysname"]] == "Darwin") "Hiragino Sans" else font_family, base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e5e1", linewidth = 0.3),
    strip.text = element_text(colour = ink$primary, size = 9, hjust = 0, lineheight = 1.1), axis.text = element_text(colour = ink$secondary, size = 8),
    axis.title = element_text(colour = ink$secondary, size = 9), plot.background = element_rect(fill = "white", colour = NA),
    panel.spacing = unit(10, "pt"))
scatter <- function(which, labels, seed_base, ncol) {
  fmt2 <- function(v) sprintf("%.2f", ifelse(abs(v) < 0.005, 0, v))
  titles <- sprintf("%s\nξₙ = %s　r = %s", labels, fmt2(tab$xi_xy[match(which, rels)]), fmt2(tab$pearson[match(which, rels)]))
  pts <- do.call(rbind, lapply(seq_along(which), function(i) {
    d <- generate_relationship(which[i], N, seed = seed_base + i)
    if (which[i] == "Poisson") {  # X・Y とも整数で点が重なるので、表示のときだけ少しずらす
      set.seed(1)
      d$x <- d$x + stats::runif(N, -0.25, 0.25)
      d$y <- d$y + stats::runif(N, -0.25, 0.25)
    }
    cbind(d, panel = titles[i])
  }))
  pts$panel <- factor(pts$panel, levels = titles)
  ggplot(pts, aes(x, y)) + geom_point(colour = "#2a78d6", alpha = 0.35, size = 0.6, stroke = 0) +
    facet_wrap(~ panel, ncol = ncol, scales = "free") + labs(x = "X", y = "Y") + scatter_theme
}
save_figure(scatter(names(shapes), shapes, 26000000L, ncol = 3), file.path(dir, "figure01.png"), height = 10.5, width = 16)
save_figure(scatter(names(study), study, 27000000L, ncol = 2), file.path(dir, "figure02.png"), height = 11)
