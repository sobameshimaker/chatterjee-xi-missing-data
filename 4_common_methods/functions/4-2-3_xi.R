# 4-2 (3) ξn の計算（式 1.2）と、ドナーを共有する隣接ペア

# X のタイの並び順を乱数で 1 つに決めて計算する（検討2と、共有ペアを数えるとき）。XICOR::calculateXI と同じ計算
#   ord = X の順に並べたときの個体の番号、dfr = 隣接順位差（n で割ったもの）、CU = 式 (1.2) の分母にあたる量
xi_random_ties <- function(x, y) {
  n <- length(x)
  PI <- rank(x, ties.method = "random")
  fr <- rank(y, ties.method = "max") / n
  gr <- rank(-y, ties.method = "max") / n
  ord <- order(PI)
  frs <- fr[ord]
  dfr <- abs(frs[-n] - frs[-1])
  CU <- mean(gr * (1 - gr))
  list(xi = 1 - (sum(dfr) / (2 * n)) / CU, ord = ord, dfr = dfr, CU = CU, n = n)
}

# 隣接順位差を、X のタイの並び順を無作為に決めたときの期待値に置き換えた ξn（検討1・3）
#   X にタイがなければ xi_random_ties と同じ値。タイがあるときは、同じ X のブロックについて
#     E[Σ|Δfr|] = Σ_ブロック 2 P(ブロック)/s + Σ_隣り合うブロック [P(A∪B) − P(A) − P(B)] / (s_A s_B)
#     P(S) = Σ_{i<j} |v_j − v_i| = Σ_k v_(k) (2k − |S| − 1)（v を昇順に並べたとき）
#   g はデータセットの番号（1..G）。部分標本をまとめて計算するため、複数のデータセットを一度に受け取る
xi_tieavg_groups <- function(g, x, y) {
  N <- length(x)
  G <- max(g)
  m_g <- tabulate(g, G)
  rank_max_within <- function(v) {
    o <- order(g, v)
    gs <- g[o]
    vs <- v[o]
    pos <- sequence(m_g)
    last <- c(vs[-1] != vs[-N] | gs[-1] != gs[-N], TRUE)
    nxt <- rev(cummin(rev(ifelse(last, seq_len(N), Inf))))
    r <- integer(N)
    r[o] <- pos[nxt]
    r
  }
  fr <- rank_max_within(y) / m_g[g]
  gr <- rank_max_within(-y) / m_g[g]
  CU <- numeric(G)
  cu_sum <- rowsum(gr * (1 - gr), g)
  CU[as.integer(rownames(cu_sum))] <- cu_sum[, 1]
  CU <- CU / m_g
  # X のブロック（g、x の順。ブロックの中は fr の昇順）
  o <- order(g, x, fr)
  gs <- g[o]
  xs <- x[o]
  fs <- fr[o]
  newblock <- c(TRUE, gs[-1] != gs[-N] | xs[-1] != xs[-N])
  b <- cumsum(newblock)
  nb <- b[N]
  s_b <- tabulate(b, nb)
  k <- sequence(s_b)
  P_b <- rowsum(fs * (2 * k - s_b[b] - 1), b)[, 1]
  g_b <- gs[newblock]
  within <- numeric(G)
  w_sum <- rowsum(2 * P_b / s_b, g_b)
  within[as.integer(rownames(w_sum))] <- w_sum[, 1]
  # 隣り合うブロック（同じデータセットの中）の和集合
  has_next <- c(g_b[-1] == g_b[-nb], FALSE)
  has_prev <- c(FALSE, has_next[-nb])
  across <- numeric(G)
  if (any(has_next)) {
    e_next <- has_next[b]
    e_prev <- has_prev[b]
    u <- c(b[e_next], b[e_prev] - 1L)
    fu <- c(fs[e_next], fs[e_prev])
    ou <- order(u, fu)
    us <- u[ou]
    fus <- fu[ou]
    s_u <- tabulate(us, nb)
    ku <- sequence(s_u[s_u > 0])
    P_u <- rowsum(fus * (2 * ku - s_u[us] - 1), us)
    uid <- as.integer(rownames(P_u))
    cross <- (P_u[, 1] - P_b[uid] - P_b[uid + 1L]) / (as.numeric(s_b[uid]) * as.numeric(s_b[uid + 1L]))
    a_sum <- rowsum(cross, g_b[uid])
    across[as.integer(rownames(a_sum))] <- a_sum[, 1]
  }
  1 - ((within + across) / (2 * m_g)) / CU
}

xi_tieavg <- function(x, y) xi_tieavg_groups(rep.int(1L, length(x)), x, y)

# 共有ペア：X の順で隣り合うペアのうち、同じドナーをもつ 2 つの欠測個体と、欠測個体とそのドナー自身
#   res = xi_random_ties の返り値、miss = 欠測（代入した個体）、donor = ドナーの番号（代入していない個体は NA）
#   q_shared = 共有ペアの割合、type1 = そのうち同じドナーをもつ欠測個体どうしの割合
#   xi_replaced = 共有ペアの隣接順位差を、共有していないペアの平均に置き換えた ξn = 1 − (1 − ξn)/(1 − s)（s = q_shared）
shared_pairs <- function(res, miss, donor) {
  n <- res$n
  a <- res$ord[-n]
  b <- res$ord[-1]
  ia <- miss[a]
  ib <- miss[b]
  da <- donor[a]
  db <- donor[b]
  shared <- (ia & ib & !is.na(da) & !is.na(db) & da == db) |
    (ia & !is.na(da) & da == b) |
    (ib & !is.na(db) & db == a)
  shared[is.na(shared)] <- FALSE
  xi_replaced <- res$xi
  if (any(shared) && any(!shared)) {
    dfr <- res$dfr
    dfr[shared] <- mean(res$dfr[!shared])
    xi_replaced <- 1 - (sum(dfr) / (2 * n)) / res$CU
  }
  c(q_shared = mean(shared), type1 = mean(shared & ia & ib), xi_replaced = xi_replaced)
}

# X のタイの並び順を K 通り決めて数えた、共有ペアの割合の平均（補正した標準PMMの s。X にタイがなければ K = 1）
shared_pair_rate <- function(x, y_imp, miss, donor, K = 1L) {
  if (all(is.na(donor[miss]))) return(NA_real_)
  mean(vapply(seq_len(K), function(k) shared_pairs(xi_random_ties(x, y_imp), miss, donor)[["q_shared"]], numeric(1)))
}

# 欠測個体とそのドナーの X の差の絶対値の平均（X の標準偏差で割った値）
donor_distance <- function(x, miss, donor) mean(abs(x[miss] - x[donor[miss]])) / stats::sd(x)
