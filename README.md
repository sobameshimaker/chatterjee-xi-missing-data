# chatterjee-xi-missing-data

Simulation code for a master's thesis on Chatterjee's rank correlation ξ under missing data and predictive mean matching (PMM). Folders are numbered by the chapters and sections of the thesis. The notes below and the comments in the code are in Japanese.

Yの一部が欠測したデータからChatterjeeの順位相関係数ξを推定するとき、欠測処理法（リストワイズ削除、代入法、多重代入）によってどのような偏りが生じるかを調べたシミュレーションのRコードです。PMMでドナーの値が隣り合うことによるξの過大推定と、それを防ぐ「重複なしPMM」「補正した標準PMM」の実装を含みます。

フォルダ名の先頭の番号は、論文の章と節の番号です。論文の分析と図表に使ったコードだけを置いています。

## 論文の章・節とコードの対応

| 章・節 | 内容 | コード | 図表 |
| --- | --- | --- | --- |
| 1-2 | ξの定義：式(1.2)の計算がXICORパッケージと一致することの確認 | [1-2_xi_definition/](1-2_xi_definition/) | — |
| 3 | 予備的検討：完全データでの各指標の値 | [3_preliminary/01_index_values.R](3_preliminary/01_index_values.R) | Table 1、Figure 1・2 |
| 3 | 予備的検討：計算時間 | [3_preliminary/02_computing_time.R](3_preliminary/02_computing_time.R) | Table 2 |
| 4-2 | 共通の設定：データ生成、欠測、ξの計算、欠測処理法、評価指標、区間、乱数 | [4_common_methods/functions/](4_common_methods/functions/)（下の表） | — |
| 4-2 (1) | 推定対象の真値 | [4_common_methods/4-2-1_true_values/](4_common_methods/4-2-1_true_values/) | Table 4 |
| 4-2 (2) | 欠測の起こり方の例、観測個体が10個に満たなかった回数 | [4_common_methods/4-2-2_missing/](4_common_methods/4-2-2_missing/) | Figure 3 |
| 4-2 (4) | 標準PMMの関数とmiceの一致、重複なしPMMの処理の順の比較 | [4_common_methods/4-2-4_imputation_checks/](4_common_methods/4-2-4_imputation_checks/) | — |
| 4-2 (6) | 部分標本の大きさ（⌊√n⌋と⌊2√n⌋）の比較 | [4_common_methods/4-2-6_subsample_size/](4_common_methods/4-2-6_subsample_size/) | — |
| 4-2 (7) | 新しいmiceの用意、モデル間の推定値の相関 | [4_common_methods/4-2-7_random_numbers/](4_common_methods/4-2-7_random_numbers/) | — |
| 5 | 検討1：ξと他の相関・依存指標の比較 | [5_study1/](5_study1/) | Table 5、Figure 4・5 |
| 6 | 検討2：PMMでξが過大推定される原因の特定 | [6_study2/](6_study2/) | Table 6・7、Figure 6 |
| 7-3 (1) | 検討3：ξの点推定と区間推定 | [7_study3/7-3-1_xi/](7_study3/7-3-1_xi/) | Table 8〜11、Figure 7〜12 |
| 7-3 (2) | 検討3：ξ以外の推定対象 | [7_study3/7-3-2_other_estimands/](7_study3/7-3-2_other_estimands/) | Table 12・13 |
| 7-3 (3) | 検討3：欠測率が高い場合 | [7_study3/7-3-3_high_missing_rate/](7_study3/7-3-3_high_missing_rate/) | Table 14、Figure 13 |
| 7-3 (4) | 検討3：独立性の検定 | [7_study3/7-3-4_independence_test/](7_study3/7-3-4_independence_test/) | Table 15・16 |
| 7-3 (5) | 検討3：関係の形と強さを変えた場合 | [7_study3/7-3-5_other_relationships/](7_study3/7-3-5_other_relationships/) | Table 17 |
| 9 | 課題と展望：midastouchとの比較 | [9_midastouch/](9_midastouch/) | — |

Table 3は条件の一覧で、計算はありません。2章、8章、10章には対応するコードがありません。

各フォルダの中は、`01_run…`・`02_run…` がシミュレーション、最後の番号の `…_summarise.R` が集計と作図です。結果は各フォルダの `results/` に、図表の番号のついた名前（`table08.csv`、`figure07.png` など）で保存されます。

### 4-2の設定と関数の対応

| 節 | 内容 | ファイル（`4_common_methods/functions/`） | 主な関数 |
| --- | --- | --- | --- |
| 4-2 (1) | データ生成モデル | [4-2-1_data.R](4_common_methods/functions/4-2-1_data.R) | `generate_data` |
| 4-2 (2) | 欠測の生成 | [4-2-2_missing.R](4_common_methods/functions/4-2-2_missing.R) | `make_mask` |
| 4-2 (3) | ξの計算、ドナーを共有する隣接ペア | [4-2-3_xi.R](4_common_methods/functions/4-2-3_xi.R) | `xi_tieavg`、`shared_pairs` |
| 4-2 (4) | 欠測処理法（標準PMM、重複なしPMMなど） | [4-2-4_imputation.R](4_common_methods/functions/4-2-4_imputation.R) | `impute_pmm_std`、`impute_pmm_adj` |
| 4-2 (5) | 評価指標とモンテカルロ標準誤差 | [4-2-5_evaluation.R](4_common_methods/functions/4-2-5_evaluation.R) | `evaluate_intervals` |
| 4-2 (6) | 標準誤差と信頼区間（式(4.2)、Rubinのルール、部分標本による区間）、補正した標準PMM | [4-2-6_intervals.R](4_common_methods/functions/4-2-6_intervals.R) | `xi_single`、`xi_mi`、`xi_subsample_then_impute` |
| 4-2 (7) | 乱数のシード | [4-2-7_random_numbers.R](4_common_methods/functions/4-2-7_random_numbers.R) | `fix_rng`、`seed_of` |
| 3、5-2 | ξ以外の相関・依存指標 | [other_indices.R](4_common_methods/functions/other_indices.R) | `all_indices` |
| — | 並列計算と途中経過の保存、図の体裁 | [simulation.R](4_common_methods/functions/simulation.R)、[plot_style.R](4_common_methods/functions/plot_style.R) | `run_chunked`、`save_figure` |

## 必要なもの

- R 4.6.1とmice 3.19.0、R 4.6.2とmice 3.20.0（使い分けは下のとおり）
- XICOR 0.4.1、minerva 1.5.10、future、future.apply
- 集計と作図：dplyr、tidyr、ggplot2、patchwork、ragg、systemfonts、microbenchmark

mice 3.19.0には、予測値が同じ観測個体が多いとき、予測値が同じ欠測個体がいつも同じ候補からドナーを選ぶ不具合があります。そのため、Xが離散のポアソンモデルのPMM（`--part=poisson_pmm`）、多重代入の区間、独立性の検定、関係の形と強さを変えた場合、midastouchとの比較には、mice 3.20.0を使います。各スクリプトは、必要な版と違うmiceが読み込まれると止まります。

[install_mice_new.R](4_common_methods/4-2-7_random_numbers/install_mice_new.R) は、新しいmiceをふだんのライブラリとは別の場所（既定は `~/R/mice-new`）に入れます。入るのはその時点でCRANにある版なので、論文と同じにするには3.20.0を指定してください。この版を使うときは、`R_LIBS=~/R/mice-new Rscript …` のように実行します。

## 実行の順

どのスクリプトも、リポジトリの最上位のフォルダで実行します。

```bash
# 新しい mice を用意する（最初の 1 回だけ）
Rscript 4_common_methods/4-2-7_random_numbers/install_mice_new.R

# 動作確認（2 ワーカー、2 反復、一部の条件だけ。集計はしない）
bash run_all.sh 2 smoke

# 論文の順に、すべての計算・集計・作図（30 ワーカーで、合わせて 30 時間ほど）
bash run_all.sh 30
```

1つの節だけを計算するときは、そのフォルダの番号の順に実行します。使い方は各スクリプトの先頭に書いてあります。たとえば検討2は次のとおりです。

```bash
Rscript 6_study2/01_run.R --part=main --workers=30
R_LIBS=~/R/mice-new Rscript 6_study2/01_run.R --part=poisson_pmm --workers=30
Rscript 6_study2/02_run_donor_distance.R --workers=30
Rscript 6_study2/03_summarise.R
```

乱数のシードは反復と条件の番号から決まるので、計算の順番やワーカーの数が変わっても同じ結果になります。途中で止まったときは、同じコマンドで続きから計算します。

`4-2-6_subsample_size` と `4-2-7_random_numbers/correlation_between_models.R` は7-3 (1) の結果を使うので、`run_all.sh` では検討3の後に実行します。

## 注意

- 計算の結果（反復ごとの結果、集計、図）は含みません。含まれるCSVは真値（`4_common_methods/4-2-1_true_values/truth_values.csv`）だけです。
- 論文の計算は作業の順に分かれたコードで行い、公開にあたって論文の章と節に合わせて整理しました。整理したコードは、次の2つで確かめました。シミュレーション全体を整理後のコードで計算し直してはいません。
  - 計算：各シミュレーションで一部の反復と条件を計算し直し、論文で使った反復ごとの結果と一致すること
  - 集計：論文で使った反復ごとの結果を読み込み、論文の表の値（Table 1・4〜17）と図（Figure 1〜13）が再現されること
- 計算時間（Table 2）は計測した値なので、計算機と実行のたびに変わります。
- 多重代入の区間（`02_run_intervals.R --part=all`）は、論文では500反復を予定し、時間の上限までに計算が終わった482反復（一部の条件は481反復）を使いました。
- 補正した標準PMMの点推定は、論文ではmice 3.20.0で計算しました。このコードでは標準PMMと同じ実行の中で計算するので、Xが連続な3モデルではmice 3.19.0を使います（代入値は2つの版で同じです）。

## 生成AIの利用

シミュレーション・集計・作図のコードと自作の関数、およびこのREADMEは、生成AIのClaude Code（Anthropic; モデルはClaude Opus 5.5など）を用いて作成しました。リポジトリの作成は著者が行い、コミットの作成とプッシュではClaude Codeの支援を受けました。

## ライセンス

MIT License（[LICENSE](LICENSE)）
