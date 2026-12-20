# 4-2 (2) 欠測の生成
#   logit P(R = 1) = α + β w（式 4.1）。w は標準化した X（MAR）または Y（MNAR）で、LEFT では符号を反転する
#   α は、欠測確率の平均が目標の欠測率に一致するようにデータセットごとに決める。β = 0 が MCAR

# 17 の欠測条件：1 = MCAR、2〜17 = MAR・MNAR × LEFT・RIGHT × β = 0.5, 1, 2, 4（番号はシードに使う）
missing_conditions <- rbind(
  data.frame(mech = "MCAR", dir = "NONE", beta = 0, stringsAsFactors = FALSE),
  expand.grid(mech = c("MAR", "MNAR"), dir = c("LEFT", "RIGHT"), beta = c(0.5, 1, 2, 4), stringsAsFactors = FALSE)
)
missing_conditions$cell_no <- seq_len(nrow(missing_conditions))
study_ns <- c(100L, 300L, 1000L, 3000L)
study_rates <- c(0.3, 0.5)

# シードに使う β と欠測率の番号（位置で決まるので並び順を変えない）
beta_seed_levels <- c(0, 0.5, 1, 2, 3, 4)
rate_seed_levels <- c(0.3, 0.5, 0.1, 0.7, 0.8)

standardize0 <- function(v) {
  z <- as.numeric(scale(v))
  z[!is.finite(z)] <- 0
  z
}

logistic_mask <- function(z, rate, beta) {
  n <- length(z)
  if (beta == 0) return(stats::rbinom(n, 1, rate) == 1)
  score <- beta * z
  alpha <- stats::uniroot(function(a) mean(stats::plogis(a + score)) - rate, c(-30, 30), extendInt = "yes")$root
  stats::rbinom(n, 1, stats::plogis(alpha + score)) == 1
}

# 検討1・3の欠測。TRUE が欠測
draw_missing <- function(x, y, rate, mech, dir, beta, rep_i) {
  bi <- match(beta, beta_seed_levels)
  ri <- match(rate, rate_seed_levels)
  stopifnot(!is.na(bi), !is.na(ri), mech %in% c("MCAR", "MAR", "MNAR"))
  set.seed(10000 + 1000 * bi + rep_i + 1e6 * (ri - 1))
  if (beta == 0) return(logistic_mask(numeric(length(y)), rate, 0))
  w <- standardize0(if (mech == "MAR") x else y)
  logistic_mask(w, rate, if (dir == "RIGHT") beta else -beta)
}
# 観測個体が 10 個に満たないときは、無作為に選んだ 10 個体を観測されたものとする
make_mask <- function(x, y, rate, mech, dir, beta, rep_i) {
  miss <- draw_missing(x, y, rate, mech, dir, beta, rep_i)
  if (sum(!miss) < 10L) miss[sample.int(length(y), 10L)] <- FALSE
  miss
}

# 検討2の欠測（MCAR だけ。観測個体の下限は 3 個）
make_mask_study2 <- function(n, rate, rep_i) {
  seed <- 11000L + as.integer(rep_i)
  if (!isTRUE(all.equal(rate, 0.3))) seed <- seed + as.integer(round(rate * 1e6))
  set.seed(seed)
  miss <- stats::rbinom(n, size = 1, prob = rep(rate, n)) == 1
  if (sum(!miss) < 3L) miss[sample.int(n, 3L)] <- FALSE
  miss
}
