# 4-2 (4) 欠測処理法（リストワイズ削除は、観測された組をそのまま使うので関数はない）
#   どの関数も y（欠測の位置の値は使わない）、ry（観測されていれば TRUE）、x を受け取り、
#   y（代入後の値）と donor（ドナーの番号。ドナーを使わない方法では NA）のリストを返す

# ---- mice の版 ----
# mice 3.19.0 には、予測値が同じ観測個体が多いとき、予測値が同じ欠測個体がいつも同じ候補からドナーを選ぶ不具合がある（3.19.12 で修正）。
#   標準PMMは mice の内部関数で候補を選ぶので、読み込んだ版に従う。重複なしPMMも、読み込んだ版に合わせてタイの扱いを変える
mice_version <- as.character(getNamespaceVersion("mice"))
mice_fixed <- utils::compareVersion(mice_version, "3.19.12") >= 0
require_mice <- function(version) {
  ok <- if (version == "3.19.0") mice_version == "3.19.0" else mice_fixed
  if (!ok) stop("この計算には mice ", version, " を使います（読み込まれたのは ", mice_version, "）。README の「必要なもの」を見てください", call. = FALSE)
}

fill_values <- function(y, ry, values, donor = NULL, by_value = FALSE) {
  out <- y
  out[!ry] <- as.numeric(values)
  d <- rep(NA_integer_, length(y))
  if (!is.null(donor)) d[!ry] <- donor
  if (by_value) {  # ドナーの番号が返らない関数では、Y が連続なので値の一致から求める
    obs <- which(ry)
    d[!ry] <- obs[match(as.numeric(values), y[obs])]
  }
  list(y = out, donor = d)
}

# ---- 平均値代入・回帰代入 ----
impute_mean <- function(y, ry) fill_values(y, ry, rep(mean(y[ry]), sum(!ry)))
impute_regression <- function(y, ry, x) {
  fit <- stats::lm.fit(cbind(1, x[ry]), y[ry])
  fill_values(y, ry, as.numeric(cbind(1, x[!ry]) %*% fit$coefficients))
}

# ---- ベイズ線形回帰（mice の norm 法） ----
impute_norm <- function(y, ry, x) fill_values(y, ry, mice::mice.impute.norm(y, ry, matrix(x, ncol = 1, dimnames = list(NULL, "x"))))

# ---- 標準PMM（mice.impute.pmm と同じ手順）。d はドナーの候補の数 ----
# 予測値：観測個体は回帰係数の推定値から、欠測個体は事後分布から抽出した値から求める（タイプ1マッチング）
pmm_predict <- function(y, ry, x) {
  X <- cbind(1, as.matrix(x))
  parm <- mice:::.norm.draw(y, ry, X, ridge = 1e-05)
  list(
    yhat_obs = as.numeric(X[ry, , drop = FALSE] %*% parm$coef),
    yhat_mis = as.numeric(X[!ry, , drop = FALSE] %*% parm$beta),
    obs_rows = which(ry),
    mis_rows = which(!ry)
  )
}

impute_pmm_std <- function(y, ry, x, d = 5L) {
  s <- pmm_predict(y, ry, x)
  donors <- s$obs_rows[mice:::matchindex(s$yhat_obs, s$yhat_mis, as.integer(d))]
  fill_values(y, ry, y[donors], donors)
}

# ---- 重複なしPMM（本研究で提案） ----
# 観測個体を無作為に並べ替えてから、予測値の順に並べる（予測値が同じ個体は無作為な順になる）
sort_donors <- function(yhat_obs) {
  shuf <- sample.int(length(yhat_obs))
  o <- shuf[order(yhat_obs[shuf], method = "radix")]
  list(val = yhat_obs[o], pos = o)
}

# 予測値が t に近い順に L 個の位置（並べ替えた配列の上）。距離が同じときは matchindex と同じく値の大きい側を先にとる
nearest_donors <- function(t, sval, L) {
  n1 <- length(sval)
  L <- min(L, n1)
  r <- findInterval(t, sval, left.open = TRUE) + 1L
  lo <- if (r > 1L) seq.int(r - 1L, max(1L, r - L)) else integer(0)
  hi <- if (r <= n1) seq.int(r, min(n1, r + L - 1L)) else integer(0)
  dist <- c(t - sval[lo], sval[hi] - t)
  side <- c(rep.int(1L, length(lo)), rep.int(0L, length(hi)))
  seqi <- c(seq_along(lo), seq_along(hi))
  o <- order(dist, side, seqi)
  c(lo, hi)[o][seq_len(min(L, length(o)))]
}

# 予測値が同じ観測個体の順番を、呼ぶたびに無作為に決め直す版（mice 3.19.12 以降の matchindex と同じ考え方）。タイがなければ nearest_donors と同じ
nearest_donors_random_ties <- function(t, sval, L) {
  w <- nearest_donors(t, sval, L)
  if (!length(w)) return(w)
  dmax <- abs(sval[w[length(w)]] - t)
  pool <- which(abs(sval - t) <= dmax)
  if (!anyDuplicated(sval[pool])) return(w)
  dd <- abs(sval[pool] - t)
  pool[order(dd, stats::runif(length(pool)))][seq_len(min(L, length(pool)))]
}

# 欠測個体を X の小さい順に処理し、次の個体をドナーの候補から除く
#   (i) X の順で直前の欠測個体が使ったドナー、(ii) X の順で自分の左右に隣接する観測個体
# X が同じ欠測個体は 1 つのグループとし、互いに異なるドナーを使う（(ii) は適用せず、直前のグループが使ったドナーを除く）
# 候補が尽きたときは、除外を解除して選び直す（released = 解除した欠測個体の数）
#   random_ties：予測値のタイを欠測個体のグループごとに決め直すか、reverse：X の大きい順に処理するか（4-2-4_imputation_checks で使う）
impute_pmm_adj <- function(y, ry, x, d = 5L, random_ties = mice_fixed, reverse = FALSE) {
  nearest <- if (random_ties) nearest_donors_random_ties else nearest_donors
  s <- pmm_predict(y, ry, x)
  n <- length(y)
  d <- min(as.integer(d), length(s$obs_rows))
  sorted <- sort_donors(s$yhat_obs)
  mis <- s$mis_rows
  xm <- x[mis]
  groups <- split(seq_along(mis), match(xm, sort(unique(xm))))
  xo <- order(x)
  rank_pos <- integer(n)
  rank_pos[xo] <- seq_len(n)
  tied_x <- duplicated(x) | duplicated(x, fromLast = TRUE)
  donors <- integer(length(mis))
  prev_used <- integer(0)
  released <- 0L
  for (g in if (reverse) rev(seq_along(groups)) else seq_along(groups)) {
    ids <- groups[[g]]
    if (length(ids) > 1L) ids <- ids[sample.int(length(ids))]
    excl <- prev_used
    if (length(ids) == 1L) {
      r <- mis[ids]
      if (!tied_x[r]) {
        p <- rank_pos[r]
        nb <- xo[c(p - 1L, p + 1L)[c(p > 1L, p < n)]]
        excl <- c(excl, nb[ry[nb]])
      }
    }
    t <- s$yhat_mis[ids[1L]]
    cand <- s$obs_rows[sorted$pos[nearest(t, sorted$val, d + length(excl) + length(ids) - 1L)]]
    cand <- cand[!(cand %in% excl)]
    for (j in seq_along(ids)) {
      if (length(cand) == 0L) {
        cand <- s$obs_rows[sorted$pos[nearest(t, sorted$val, d)]]
        released <- released + 1L
      }
      u <- sample.int(min(d, length(cand)), 1L)
      donors[ids[j]] <- cand[u]
      cand <- cand[-u]
    }
    prev_used <- donors[ids]
  }
  out <- fill_values(y, ry, y[donors], donors)
  out$released <- released
  out
}

# ---- 手法の名前から呼ぶ ----
#   *_x2：予測変数に X² を加えたもの（7-3 (5) の逆U字）、midastouch：9 章の比較
impute <- function(method, y, ry, x) {
  switch(method,
    mean = impute_mean(y, ry),
    regression = impute_regression(y, ry, x),
    pmm_d1 = impute_pmm_std(y, ry, x, d = 1L),
    pmm_d3 = impute_pmm_std(y, ry, x, d = 3L),
    pmm_d5 = impute_pmm_std(y, ry, x, d = 5L),
    pmm_d10 = impute_pmm_std(y, ry, x, d = 10L),
    pmm_d20 = impute_pmm_std(y, ry, x, d = 20L),
    pmm_adj = impute_pmm_adj(y, ry, x),
    mice_norm = impute_norm(y, ry, x),
    mice_norm_x2 = fill_values(y, ry, mice::mice.impute.norm(y, ry, cbind(x = x, x2 = x^2))),
    pmm_x2 = fill_values(y, ry, mice::mice.impute.pmm(y, ry, cbind(x = x, x2 = x^2), donors = 5L), by_value = TRUE),
    midastouch = fill_values(y, ry, mice::mice.impute.midastouch(y, ry, matrix(x, ncol = 1, dimnames = list(NULL, "x"))), by_value = TRUE),
    stop("unknown method: ", method))
}
M_IMP <- 5L     # 代入データの数
K_TIE <- 10L    # 補正した標準PMMの s を求めるときの、X のタイの並び順の数（X にタイがあるときだけ）

method_labels <- c(complete = "完全データ", listwise = "リストワイズ削除", mean = "平均値代入", regression = "回帰代入",
                   pmm_d1 = "標準PMM（d = 1）", pmm_d3 = "標準PMM（d = 3）", pmm_d5 = "標準PMM", pmm_d10 = "標準PMM（d = 10）", pmm_d20 = "標準PMM（d = 20）",
                   corrected = "補正した標準PMM", pmm_adj = "重複なしPMM", mice_norm = "ベイズ線形回帰", mice_norm_x2 = "ベイズ線形回帰（X²）",
                   pmm_x2 = "標準PMM（X²）", midastouch = "midastouch")
