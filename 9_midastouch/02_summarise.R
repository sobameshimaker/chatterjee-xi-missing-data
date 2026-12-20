# 9 課題と展望：midastouch との比較の集計（ξ のバイアスと、共有ペアの割合）
#   使い方：Rscript 9_midastouch/02_summarise.R → results/midastouch.csv
source("4_common_methods/functions/load.R", encoding = "UTF-8")
raw <- read_raw("9_midastouch", "main")
raw$truth <- truth_of(raw$model, "xi")
S <- by_group(raw, c("model", "n", "mech", "dir", "beta", "method"), function(d)
  data.frame(reps = nrow(d), bias = mean(d$est - d$truth), bias_mcse = mcse(d$est), q_shared = mean(d$q_shared)))
write_csv(S, "9_midastouch/results/midastouch.csv")
