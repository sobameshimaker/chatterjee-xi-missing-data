# 4-2 (5) 評価指標：バイアス・RMSE・被覆率・区間幅と、モンテカルロ標準誤差（MCSE）・SE比・偏りを除いた被覆率（Morris et al., 2019）

# 真値（Table 4）。4-2-1_true_values の 2 つのスクリプトが作る
truth_file <- "4_common_methods/4-2-1_true_values/truth_values.csv"
truth_of <- function(model, metric) {
  tv <- utils::read.csv(truth_file, fileEncoding = "UTF-8")
  v <- tv$truth[match(paste(model, metric), paste(tv$model, tv$metric))]
  if (anyNA(v)) stop("真値がありません：", paste(unique(paste(model, metric)[is.na(v)]), collapse = ", "), call. = FALSE)
  v
}
update_truth <- function(d) {  # truth_values.csv の、同じモデルと指標の行を入れ替える
  old <- if (file.exists(truth_file)) utils::read.csv(truth_file, fileEncoding = "UTF-8") else NULL
  d <- rbind(old[!(paste(old$model, old$metric) %in% paste(d$model, d$metric)), ], d)
  metrics <- c("xi", "pearson", "spearman", "kendall", "dcor", "mic", "hsic", "mean_y", "sd_y", "q10_y", "q90_y", "slope")
  d <- d[order(model_id(d$model), match(d$metric, metrics)), ]
  utils::write.csv(d, truth_file, row.names = FALSE, fileEncoding = "UTF-8")
  print(d, row.names = FALSE)
}

mean_na <- function(v) { m <- mean(v, na.rm = TRUE); if (is.nan(m)) NA_real_ else m }
mcse <- function(v) stats::sd(v, na.rm = TRUE) / sqrt(sum(is.finite(v)))
mcse_avg <- function(v) sqrt(sum(v^2)) / length(v)          # モデルの平均の MCSE（モデル間は独立とする）
mcse_prop <- function(p, R) sqrt(p * (1 - p) / R)            # 割合の MCSE

# 条件ごとに関数 f を当てて、行をつなぐ
by_group <- function(d, key, f) {
  g <- interaction(d[key], drop = TRUE, lex.order = TRUE)
  out <- do.call(rbind, lapply(split(seq_len(nrow(d)), g), function(ix) cbind(d[ix[1], key, drop = FALSE], f(d[ix, , drop = FALSE]))))
  rownames(out) <- NULL
  out
}

# 補正した標準PMM（標準PMMと同じ代入から求めた推定値と区間）を、1 つの手法として加える
add_corrected_rows <- function(raw) {
  cr <- raw[raw$method == "pmm_d5", ]
  cr$est <- cr$corr_est
  if ("sub_var_corr" %in% names(cr)) cr$sub_var <- cr$sub_var_corr
  cr$method <- "corrected"
  cr[, intersect(c("rubin_se", "rubin_lo", "rubin_hi", "b", "ubar"), names(cr))] <- NA
  rbind(raw, cr)
}

# 1 つの条件・手法の、バイアスと 2 つの区間の評価。d の列：est、truth、rubin_lo・rubin_hi・rubin_se、sub_var
#   rubin_*：Rubin のルールによる区間（完全データとリストワイズ削除では式 4.2 の区間）、sub_*：部分標本による区間（est ± 1.96 √sub_var）
evaluate_intervals <- function(d) {
  if (is.null(d$sub_var)) d$sub_var <- NA_real_
  mu <- mean(d$est, na.rm = TRUE)
  sdv <- stats::sd(d$est, na.rm = TRUE)
  R <- sum(is.finite(d$est))
  err2 <- (d$est - d$truth)^2
  rmse <- sqrt(mean(err2, na.rm = TRUE))
  one <- function(lo, hi, var, nm) {
    ok <- is.finite(lo) & is.finite(hi)
    v <- if (!any(ok)) rep(NA_real_, 7) else {
      cv <- mean(lo[ok] <= d$truth[ok] & d$truth[ok] <= hi[ok])
      w <- hi[ok] - lo[ok]
      c(cv, mcse_prop(cv, sum(ok)), mean(w), mcse(w), sum(ok), sqrt(mean(var[ok])) / sdv, mean(lo[ok] <= mu & mu <= hi[ok]))
    }
    stats::setNames(as.data.frame(t(v)), paste0(nm, c("_cover", "_cover_mcse", "_width", "_width_mcse", "_reps", "_se_ratio", "_cover_debiased")))
  }
  z <- stats::qnorm(0.975)
  cbind(data.frame(reps = R, truth = d$truth[1], est = mu, bias = mean(d$est - d$truth, na.rm = TRUE), bias_mcse = sdv / sqrt(R), emp_sd = sdv,
                   rmse = rmse, rmse_mcse = mcse(err2) / (2 * rmse)),
        one(d$rubin_lo, d$rubin_hi, d$rubin_se^2, "rubin"),
        one(d$est - z * sqrt(d$sub_var), d$est + z * sqrt(d$sub_var), d$sub_var, "sub"))
}
