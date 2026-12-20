# ξ と比べる相関・依存指標（3-1 と 5-2）。距離相関と HSIC は自作、MIC は minerva パッケージ
#   距離相関（dCor）：Székely et al. (2007) の定義どおり
#   HSIC：ガウスカーネル（幅は 0 でない 2 点間の距離の中央値）で計算し、0〜1 に正規化したもの
#   二重中心化した行列 A, B の要素の積の平均は mean(A * B) − 2 mean_i(ā_i b̄_i) + ā b̄ に等しいので、中心化した行列は作らない

centered_inner <- function(A, B) {
  ra <- rowMeans(A)
  rb <- rowMeans(B)
  mean(A * B) - 2 * mean(ra * rb) + mean(ra) * mean(rb)
}

dcor_v <- function(x, y) {
  A <- abs(outer(x, x, "-"))
  B <- abs(outer(y, y, "-"))
  dcov2 <- centered_inner(A, B)
  dvx <- centered_inner(A, A)
  dvy <- centered_inner(B, B)
  if (!is.finite(dcov2) || dvx <= 0 || dvy <= 0) return(NA_real_)
  r2 <- dcov2 / sqrt(dvx * dvy)
  if (r2 <= 0) 0 else sqrt(r2)
}

gauss_gram <- function(v) {
  dv <- stats::dist(v)
  pos <- dv[dv > 0]
  if (!length(pos)) return(NULL)
  s <- stats::median(pos)
  if (!is.finite(s) || s <= 0) return(NULL)
  exp(-(outer(v, v, "-")^2) / (2 * s^2))
}

hsic_norm <- function(x, y) {
  K <- gauss_gram(x)
  L <- gauss_gram(y)
  if (is.null(K) || is.null(L)) return(NA_real_)
  hxy <- centered_inner(K, L)
  hxx <- centered_inner(K, K)
  hyy <- centered_inner(L, L)
  if (!is.finite(hxy) || hxx <= 0 || hyy <= 0) return(NA_real_)
  hxy / sqrt(hxx * hyy)
}

mic_stat <- function(x, y) {
  suppressWarnings(tryCatch(as.numeric(minerva::mine_stat(x, y, measure = "mic")), error = function(e) NA_real_))
}

# 7 つの指標（検討1）
index_names <- c("xi", "pearson", "spearman", "kendall", "dcor", "mic", "hsic")
all_indices <- function(x, y) {
  if (length(x) < 5L || length(unique(x)) < 2L || length(unique(y)) < 2L) return(stats::setNames(rep(NA_real_, 7), index_names))
  c(xi = xi_tieavg(x, y), pearson = stats::cor(x, y), spearman = stats::cor(x, y, method = "spearman"),
    kendall = stats::cor(x, y, method = "kendall"), dcor = dcor_v(x, y), mic = mic_stat(x, y), hsic = hsic_norm(x, y))
}
