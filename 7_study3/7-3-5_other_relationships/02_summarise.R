# 7-3 (5) 関係の形と強さを変えた場合の集計：Table 18
#   使い方：Rscript 7_study3/7-3-5_other_relationships/02_summarise.R → results/summary.csv、table18.csv
source("4_common_methods/functions/load.R", encoding = "UTF-8")
source("4_common_methods/functions/plot_style.R", encoding = "UTF-8")
dir <- "7_study3/7-3-5_other_relationships"
raw <- read_raw(dir, "main")
raw$truth <- truth_of(raw$model, "xi")
S <- by_group(add_corrected_rows(raw), c("model", "n", "rate", "mech", "dir", "beta", "method"), evaluate_intervals)
# 完全データとリストワイズ削除は式 (4.2) による区間、多重代入は部分標本による区間
single <- S$method %in% c("complete", "listwise")
S$cover <- ifelse(single, S$rubin_cover, S$sub_cover)
S$width <- ifelse(single, S$rubin_width, S$sub_width)
S <- row_order(S[order(match(S$model, added_models), S$n), ])
write_csv(S, file.path(dir, "results", "summary.csv"))
t18 <- S %>% filter(n == 1000) %>% select(mech, dir, method, model, bias, cover, width, bias_mcse) %>%
  pivot_wider(names_from = model, values_from = c(bias, cover, width, bias_mcse), names_glue = "{model}_{.value}", names_vary = "slowest")
write_csv(cbind(condition = cell_name(t18$mech, t18$dir), label = unname(method_labels[t18$method]), as.data.frame(t18[-(1:3)])), file.path(dir, "results", "table18.csv"))
