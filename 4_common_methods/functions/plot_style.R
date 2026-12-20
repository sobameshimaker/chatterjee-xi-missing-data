# 図の体裁（色・文字・凡例）。集計と作図のスクリプトが読む
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })

# 日本語のフォント：Meiryo があれば使う（Windows、または Word の入った macOS）。なければ OS の既定のフォント
font_family <- "sans"
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(Meiryo = grDevices::windowsFont("Meiryo"))
  font_family <- "Meiryo"
} else {
  meiryo <- "/Applications/Microsoft Word.app/Contents/Resources/DFonts/meiryo.ttc"
  if (file.exists(meiryo) && requireNamespace("systemfonts", quietly = TRUE)) {
    systemfonts::register_font("Meiryo", plain = list(meiryo, 0L), bold = list(sub("meiryo.ttc", "meiryob.ttc", meiryo, fixed = TRUE), 0L))
    font_family <- "Meiryo"
  }
}

ink <- list(primary = "#0b0b0b", secondary = "#52514e", muted = "#898781", grid = "#e1e0d9", axis = "#c3c2b7", surface = "#ffffff")
base_theme <- theme_minimal(base_size = 9, base_family = font_family) +
  theme(
    text = element_text(colour = ink$primary, family = font_family),
    axis.text = element_text(colour = ink$secondary, size = rel(0.9)), axis.title = element_text(colour = ink$secondary),
    strip.text = element_text(colour = ink$primary, face = "bold", size = rel(1)),
    panel.grid.major = element_line(colour = ink$grid, linewidth = 0.25), panel.grid.minor = element_blank(),
    panel.spacing.x = grid::unit(1, "lines"), panel.spacing.y = grid::unit(0.8, "lines"),
    legend.position = "top", legend.justification = "left", legend.text = element_text(colour = ink$secondary, size = rel(1)),
    legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -4, 0),
    plot.background = element_rect(fill = ink$surface, colour = NA), panel.background = element_rect(fill = ink$surface, colour = NA)
  )
save_figure <- function(p, path, height, width = 14) {  # 幅・高さは cm（本文での大きさ）
  args <- list(path, p, width = width, height = height, units = "cm", dpi = 300, bg = ink$surface)
  if (.Platform$OS.type == "windows") args <- c(args, list(device = grDevices::png, type = "windows"))
  do.call(ggsave, args)
  message("saved: ", path)
}

# ---- 手法・モデルの名前、色、記号 ----
meth_lab <- c(listwise = "リストワイズ削除", pmm_d5 = "標準 PMM", corrected = "補正した標準 PMM", pmm_adj = "重複なし PMM", mice_norm = "ベイズ線形回帰")
meth_cols <- c(listwise = "#eda100", pmm_d5 = "#2a78d6", corrected = "#8e5cd9", pmm_adj = "#eb6834", mice_norm = "#1baf7a")
meth_shapes <- c(listwise = 18, pmm_d5 = 16, corrected = 1, pmm_adj = 17, mice_norm = 15)
scale_meth <- function(levels) list(
  scale_colour_manual(values = setNames(meth_cols[levels], meth_lab[levels]), name = NULL),
  scale_shape_manual(values = setNames(meth_shapes[levels], meth_lab[levels]), name = NULL)
)
two_row_legend <- guides(colour = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE))
mod_lab <- c(Linear = "線形", Quadratic = "二次", Exponential = "指数", Poisson = "ポアソン")
grp_lab <- c(cont3 = "連続 3 モデル平均", Poisson = "ポアソン（参考）")
grp_of <- function(model) ifelse(model == "Poisson", "Poisson", "cont3")

# ---- 軸 ----
nz <- function(x, d = 2) {  # .95 のように 1 の位の 0 を省く
  s <- sub("^(-?)0\\.", "\\1.", sprintf(paste0("%.", d, "f"), x))
  s[x == 0] <- "0"
  s
}
rate_lab <- function(r) paste0("欠測率 ", nz(r, 1))
betas <- c(0, 0.5, 1, 2, 4)
beta_pos <- function(b) match(b, betas) - 1   # β = 0, .5, 1, 2, 4 を等間隔に置く
beta_axis <- scale_x_continuous(breaks = 0:4, labels = c("0\n(MCAR)", "0.5", "1", "2", "4"), expand = expansion(add = 0.3))
cells4 <- c("MAR-LEFT", "MAR-RIGHT", "MNAR-LEFT", "MNAR-RIGHT")
cover_band <- function(R) 0.95 + c(-1, 1) * 2 * sqrt(0.95 * 0.05 / R)   # 名目の被覆率の ±2 モンテカルロ標準誤差
expand_mcar <- function(d) {  # MCAR（β = 0）の値を、MAR・MNAR × LEFT・RIGHT の 4 つのパネルに置く
  mc <- d %>% filter(mech == "MCAR")
  bind_rows(d %>% filter(mech %in% c("MAR", "MNAR")),
            bind_rows(lapply(c("MAR", "MNAR"), function(m) bind_rows(lapply(c("LEFT", "RIGHT"), function(di) mc %>% mutate(mech = m, dir = di))))))
}

# ---- 表の行 ----
cell_levels <- c("欠測なし", "MCAR", cells4)
cell_name <- function(mech, dir) ifelse(mech == "COMPLETE", "欠測なし", ifelse(mech == "MCAR", "MCAR", paste0(mech, "-", dir)))
row_order <- function(d) d[order(match(cell_name(d$mech, d$dir), cell_levels), match(d$method, names(method_labels))), ]
