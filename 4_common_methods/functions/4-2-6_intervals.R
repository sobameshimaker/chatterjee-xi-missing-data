# 4-2 (6) 標準誤差と信頼区間

# ---- サブサンプリング（式 4.2）：復元なしで m 点を抜き出した B 個の部分標本から SE = √(m Var(ξ*_m) / n) を求める ----
subsample_size <- function(n, c = 2) max(10L, as.integer(floor(c * sqrt(n))))   # m = ⌊2√n⌋（10 未満なら 10）
subsample_se <- function(x, y, m, B, seed) {
  n <- length(x)
  m <- min(as.integer(m), n)
  set.seed(seed)
  idx <- unlist(lapply(seq_len(B), function(b) sample.int(n, m)), use.names = FALSE)
  xb <- xi_tieavg_groups(rep.int(seq_len(B), rep.int(m, B)), x[idx], y[idx])
  ok <- is.finite(xb)
  v <- if (sum(ok) >= 2) stats::var(xb[ok]) else NA_real_
  sqrt(m * v / n)
}
ci_normal <- function(est, se) c(lo = est - stats::qnorm(0.975) * se, hi = est + stats::qnorm(0.975) * se)

# 完全データとリストワイズ削除：ξn ± 1.96 SE
xi_single <- function(x, y, seed, B = 500L) {
  est <- xi_tieavg(x, y)
  se <- subsample_se(x, y, subsample_size(length(x)), B, seed)
  ci <- ci_normal(est, se)
  c(est = est, rubin_se = se, rubin_lo = ci[["lo"]], rubin_hi = ci[["hi"]])
}

# ---- Rubin のルール（式 4.3・4.4）。q = 代入データごとの推定値、u = その分散 ----
rubin_pool <- function(q, u) {
  m <- length(q)
  ubar <- mean(u)
  b <- stats::var(q)
  t <- ubar + (1 + 1 / m) * b
  r <- (1 + 1 / m) * b / ubar
  nu <- if (b > 0 && is.finite(r)) (m - 1) * (1 + 1 / r)^2 else Inf
  c(est = mean(q), se = sqrt(t), df = nu, b = b, ubar = ubar)
}
ci_t <- function(est, se, df) {
  q <- if (is.finite(df)) stats::qt(0.975, df) else stats::qnorm(0.975)
  c(lo = est - q * se, hi = est + q * se)
}

# ---- 多重代入（データ全体） ----
#   est = M 個の ξn の平均、rubin_* = Rubin のルールによる区間（B > 0 のとき）
#   corr_est = 補正した標準PMM：代入データごとに 1 − (1 − ξn)/(1 − s) を求めた平均、q_shared = s の平均（seed_pairs を渡したとき）
#   seed_imp(j)・seed_boot(j)・seed_pairs(j) は、代入番号 j からシードを返す関数
xi_mi_names <- c("est", "b", "ubar", "rubin_se", "rubin_lo", "rubin_hi", "q_shared", "corr_est")
xi_mi <- function(method, x, y, miss, seed_imp, seed_boot = NULL, B = 0L, seed_pairs = NULL, K = 1L, M = M_IMP) {
  q <- u <- s <- rep(NA_real_, M)
  for (j in seq_len(M)) {
    set.seed(seed_imp(j))
    imp <- impute(method, y, !miss, x)
    q[j] <- xi_tieavg(x, imp$y)
    if (B > 0) u[j] <- subsample_se(x, imp$y, subsample_size(length(x)), B, seed_boot(j))^2
    if (!is.null(seed_pairs)) {
      set.seed(seed_pairs(j))
      s[j] <- shared_pair_rate(x, imp$y, miss, imp$donor, K)
    }
  }
  out <- stats::setNames(rep(NA_real_, length(xi_mi_names)), xi_mi_names)
  out[["est"]] <- mean(q)
  out[["b"]] <- stats::var(q)
  if (B > 0) {
    P <- rubin_pool(q, u)
    ci <- ci_t(P[["est"]], P[["se"]], P[["df"]])
    out[c("ubar", "rubin_se", "rubin_lo", "rubin_hi")] <- c(P[["ubar"]], P[["se"]], ci[["lo"]], ci[["hi"]])
  }
  if (any(is.finite(s))) {
    out[["q_shared"]] <- mean(s)
    out[["corr_est"]] <- mean(1 - (1 - q) / (1 - s))
  }
  out
}

# ---- 部分標本による区間：欠測のあるデータから m 個体を抜き出し、その中で代入する ----
#   sub_var = (m/n) × 部分標本の間の分散（sub_var_corr は補正した標準PMM）。区間は、データ全体での点推定値 ± 1.96 √sub_var
#   観測個体が min_observed に満たない部分標本は除く（sub_rule = 除いた数、sub_fail = 代入が失敗した数）
min_observed <- c(pmm_d5 = 5L, pmm_adj = 8L, mice_norm = 3L, mice_norm_x2 = 4L, pmm_x2 = 5L)
sub_names <- c("sub_var", "sub_var_corr", "sub_valid", "sub_rule", "sub_fail")
xi_subsample_then_impute <- function(method, x, y, miss, seed, B_sub = 200L, corrected = FALSE, K = 1L, M = M_IMP) {
  n <- length(x)
  m <- min(subsample_size(n), n)
  set.seed(seed)
  est <- corr <- rep(NA_real_, B_sub)
  n_rule <- n_fail <- 0L
  for (b in seq_len(B_sub)) {
    i <- sample.int(n, m)
    mi <- miss[i]
    if (sum(!mi) < min_observed[[method]]) { n_rule <- n_rule + 1L; next }
    r <- tryCatch({
      if (!any(mi)) {  # 欠測がなければ代入しない
        v <- xi_tieavg(x[i], y[i])
        c(v, v)
      } else {
        qq <- ss <- numeric(M)
        for (j in seq_len(M)) {
          imp <- impute(method, y[i], !mi, x[i])
          qq[j] <- xi_tieavg(x[i], imp$y)
          if (corrected) ss[j] <- shared_pair_rate(x[i], imp$y, mi, imp$donor, K)
        }
        c(mean(qq), if (corrected) mean(1 - (1 - qq) / (1 - ss)) else NA_real_)
      }
    }, error = function(e) NULL)
    if (is.null(r) || !is.finite(r[1])) { n_fail <- n_fail + 1L; next }
    est[b] <- r[1]
    corr[b] <- r[2]
  }
  ok <- is.finite(est)
  c(sub_var = if (sum(ok) >= 2) (m / n) * stats::var(est[ok]) else NA_real_,
    sub_var_corr = if (corrected && sum(ok) >= 2) (m / n) * stats::var(corr[ok]) else NA_real_,
    sub_valid = sum(ok), sub_rule = n_rule, sub_fail = n_fail)
}
