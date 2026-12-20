# 4-2 (7) 乱数：シードは、反復と条件の番号から決まる整数にする。計算の順番やワーカーの数が変わっても同じ結果になる
#   式の定数を変えると論文の値を再現できない

# 乱数生成器を L'Ecuyer-CMRG に固定する（並列でも 1 つのプロセスでも同じ乱数になる）
fix_rng <- function() {
  if (RNGkind()[1] != "L'Ecuyer-CMRG") suppressWarnings(RNGkind("L'Ecuyer-CMRG"))
  invisible(NULL)
}

# 手法の番号
method_no <- c(complete = 0L, listwise = 1L, pmm_d5 = 2L, pmm_adj = 3L, mice_norm = 4L, mice_norm_x2 = 5L, pmm_x2 = 6L, midastouch = 7L)

# 検討1と 7-3 (1)〜(3) の条件の番号：4 モデル × n × 欠測率（.3・.5）× 17 の欠測条件
condition_no <- function(model, n, rate, cell_no) {
  mi <- match(model, main_models)
  ni <- match(n, study_ns)
  ri <- match(rate, study_rates)
  stopifnot(!is.na(mi), !is.na(ni), !is.na(ri), cell_no >= 1L, cell_no <= 17L)
  ((((mi - 1L) * 4L + (ni - 1L)) * 2L + (ri - 1L)) * 17L) + cell_no
}

# 代入（impute）とサブサンプリング（boot）のシード。cond = condition_no の値、j = 代入番号
seed_of <- function(kind, cond, method, j, rep_i) {
  stopifnot(cond >= 0, cond <= 999, method >= 0, method <= 15, j >= 0, j <= 20, rep_i >= 1, rep_i <= 4999)
  base <- c(impute = 0, boot = 1050000000)[[kind]]
  s <- base + ((cond * 16 + method) * 21 + j) * 5000 + rep_i
  stopifnot(s < 2147483647)
  as.integer(s)
}
# 部分標本による区間（seed_sub）と、共有ペアを数えるときのタイの並び（seed_pairs）のシード
seed_sub <- function(cond, method, rep_i) {
  stopifnot(cond >= 1, cond <= 544, method >= 0, method <= 7, rep_i >= 1, rep_i <= 9999)
  as.integer(930000000 + (cond * 8 + method) * 10000 + rep_i)
}
seed_pairs <- function(cond, method, j, rep_i) {
  stopifnot(cond >= 1, cond <= 544, method >= 0, method <= 7, j >= 0, j <= 5, rep_i >= 1, rep_i <= 1999)
  as.integer(980000000 + ((cond * 8 + method) * 6 + j) * 2000 + rep_i)
}
# 独自の条件の番号（99 以下）を使う計算のシード：7-3 (2)・(4)・(5)、9 章
seed_section <- function(kind, cond, method, j, rep_i) {
  stopifnot(cond >= 1, cond <= 99, method >= 0, method <= 15, j >= 0, j <= 10, rep_i >= 1, rep_i <= 9999)
  base <- c(impute = 0, boot = 2e8, sub = 4e8, pairs = 6e8)[[kind]]
  as.integer(base + ((cond * 16 + method) * 11 + j) * 10000 + rep_i)
}

# 検討2のシード。kind は代入（impute）と、ξn を計算するときの X のタイの並び（ties）
study2_ns <- c(100L, 300L, 1000L, 3000L)
study2_rates <- c(0.1, 0.2, 0.3, 0.4, 0.5)
study2_method_no <- c(complete = 0L, mice_norm = 2L, pmm_d1 = 3L, pmm_d3 = 4L, pmm_d5 = 5L, pmm_d10 = 6L, pmm_d20 = 7L, pmm_adj = 8L)
seed_study2 <- function(kind, model, n, rate, method, j, rep_i) {
  stopifnot(rep_i >= 1L, rep_i <= 4999L, j <= 5L)
  cond <- ((match(model, main_models) - 1L) * 4L + (match(n, study2_ns) - 1L)) * 5L + match(rate, study2_rates)
  base <- c(impute = 50000000, ties = 200000000)[[kind]]
  as.integer(base + ((cond * 11L + study2_method_no[[method]]) * 6L + j) * 5000L + rep_i)
}
