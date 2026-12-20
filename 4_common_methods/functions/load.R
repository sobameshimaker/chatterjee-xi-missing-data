# 共通の関数をすべて読み込む。どのスクリプトも、リポジトリの最上位のフォルダで実行する
#   例：Rscript 5_study1/01_run.R
options(scipen = 999, width = 200)
if (!file.exists("4_common_methods/functions/load.R")) stop("リポジトリの最上位のフォルダで実行してください")
suppressPackageStartupMessages(library(mice))
for (f in c("4-2-1_data.R", "4-2-2_missing.R", "4-2-3_xi.R", "4-2-4_imputation.R", "4-2-5_evaluation.R", "4-2-6_intervals.R",
            "4-2-7_random_numbers.R", "other_indices.R", "simulation.R")) {
  source(file.path("4_common_methods", "functions", f), encoding = "UTF-8")
}
