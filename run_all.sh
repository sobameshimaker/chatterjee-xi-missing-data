#!/usr/bin/env bash
# すべての計算と集計を、論文の順に実行する（リポジトリの最上位のフォルダで）
#   bash run_all.sh 30          本実行（30 ワーカー。検討3の区間に時間がかかり、全体で 30 時間ほど）
#   bash run_all.sh 2 smoke     動作確認（シミュレーションを 2 反復・一部の条件だけ。集計はしない）
# 途中で止まったときは、もう一度実行すると続きから計算する
# mice 3.19.0 がふだんのライブラリに、3.20.0 が MICE_NEW_LIB（既定は ~/R/mice-new）に必要（4_common_methods/4-2-7_random_numbers/install_mice_new.R）
set -eu
cd "$(dirname "$0")"
WORKERS="${1:-4}"
MODE="${2:-full}"
NEW_LIB="${MICE_NEW_LIB:-$HOME/R/mice-new}"
ARGS=(--workers="$WORKERS")
if [ "$MODE" = smoke ]; then ARGS+=(--smoke=true); fi
old() { echo "== $*"; Rscript "$@" "${ARGS[@]}"; }                          # mice 3.19.0
new() { echo "== $* (R_LIBS=$NEW_LIB)"; R_LIBS="$NEW_LIB" Rscript "$@" "${ARGS[@]}"; }   # mice 3.20.0
sum() { if [ "$MODE" != smoke ]; then echo "== $*"; Rscript "$@"; fi; }      # 集計・作図

# 1-2・3章・4-2 (1)(2)
sum 1-2_xi_definition/check_xicor.R
sum 3_preliminary/01_index_values.R
sum 3_preliminary/02_computing_time.R
sum 4_common_methods/4-2-1_true_values/01_numerical_integration.R
sum 4_common_methods/4-2-1_true_values/02_large_sample.R
sum 4_common_methods/4-2-2_missing/figure03.R
sum 4_common_methods/4-2-2_missing/few_observed.R

# 4-2 (4) 欠測処理法の確認
old 4_common_methods/4-2-4_imputation_checks/01_run_same_as_mice.R
new 4_common_methods/4-2-4_imputation_checks/01_run_same_as_mice.R
new 4_common_methods/4-2-4_imputation_checks/02_run_processing_order.R
sum 4_common_methods/4-2-4_imputation_checks/03_summarise.R

# 5 検討1
old 5_study1/01_run.R --part=main
new 5_study1/01_run.R --part=poisson_pmm
sum 5_study1/02_summarise.R

# 6 検討2
old 6_study2/01_run.R --part=main
new 6_study2/01_run.R --part=poisson_pmm
old 6_study2/02_run_donor_distance.R
sum 6_study2/03_summarise.R

# 7 検討3
P=7_study3/7-3-1_xi
old $P/01_run_point_estimates.R --part=main
new $P/01_run_point_estimates.R --part=poisson_pmm
new $P/02_run_intervals.R --part=beta2
new $P/02_run_intervals.R --part=all
old $P/03_run_norm_rounding.R
sum $P/04_summarise.R
P=7_study3/7-3-2_other_estimands
new $P/01_run_bootstrap_then_impute.R
old $P/02_run_rank_correlations.R
sum $P/03_summarise.R
P=7_study3/7-3-3_high_missing_rate
old $P/01_run.R --part=main
new $P/01_run.R --part=poisson_pmm
sum $P/02_summarise.R
P=7_study3/7-3-4_independence_test
new $P/01_run.R
sum $P/02_summarise.R
P=7_study3/7-3-5_other_relationships
new $P/01_run.R
sum $P/02_summarise.R

# 4-2 (6)(7)：7-3 (1) の結果を使う確認
old 4_common_methods/4-2-6_subsample_size/01_run.R
sum 4_common_methods/4-2-6_subsample_size/02_summarise.R
sum 4_common_methods/4-2-7_random_numbers/correlation_between_models.R

# 9 課題と展望
new 9_midastouch/01_run.R
sum 9_midastouch/02_summarise.R
echo "done"
