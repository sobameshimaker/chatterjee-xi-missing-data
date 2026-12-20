# 4-2 (6)：m = ⌊√n⌋ と m = ⌊2√n⌋（7-3 (1) の結果）の被覆率・区間幅・SE比を、同じ反復どうしで比べる
#   使い方：Rscript 4_common_methods/4-2-6_subsample_size/02_summarise.R（先に 7_study3/7-3-1_xi/01_run_point_estimates.R を実行する）→ results/subsample_size.csv
source("4_common_methods/functions/load.R", encoding = "UTF-8")
dir <- "4_common_methods/4-2-6_subsample_size"
key <- c("model", "n", "rate", "mech", "dir", "beta", "method")
m <- merge(read_raw(dir, "sqrt_n"), read_raw("7_study3/7-3-1_xi", "main")[c("repetition", key, "est", "rubin_se")], by = c("repetition", key))
stopifnot(max(abs(m$est.x - m$est.y)) < 1e-12)
m$truth <- truth_of(m$model, "xi")
S <- by_group(m, key, function(d) {
  one <- function(se) c(cover = mean(abs(d$est.x - d$truth) <= stats::qnorm(0.975) * se), width = mean(2 * stats::qnorm(0.975) * se), se_ratio = sqrt(mean(se^2)) / stats::sd(d$est.x))
  data.frame(reps = nrow(d), m_sqrt = t(one(d$se_sqrt)), m_2sqrt = t(one(d$rubin_se)))
})
write_csv(S[order(S$n, S$method, S$mech, S$dir), ], file.path(dir, "results", "subsample_size.csv"))
