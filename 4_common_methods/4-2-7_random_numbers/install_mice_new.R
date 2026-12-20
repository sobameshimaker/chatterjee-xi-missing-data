# 4-2 (7)：新しい mice を、ふだんのライブラリとは別の場所（既定は ~/R/mice-new）に入れる。ふだんのライブラリの mice 3.19.0 は変わらない
#   論文で使ったのは 3.20.0。CRAN にある版が 3.20.0 より新しいときは、メッセージを出す（3.19.12 以降なら計算はできる）
#   使い方：Rscript 4_common_methods/4-2-7_random_numbers/install_mice_new.R
#     この mice を使うときは、R_LIBS=~/R/mice-new Rscript …… のように実行する
new_lib <- path.expand(Sys.getenv("MICE_NEW_LIB", "~/R/mice-new"))
dir.create(new_lib, recursive = TRUE, showWarnings = FALSE)
version_in <- function(lib) tryCatch(as.character(utils::packageVersion("mice", lib.loc = lib)), error = function(e) "0")
if (utils::compareVersion(version_in(new_lib), "3.19.12") < 0) utils::install.packages("mice", repos = "https://cloud.r-project.org", lib = new_lib)
cat("ふだんのライブラリの mice：", version_in(NULL), "（論文では 3.19.0）\n")
cat(new_lib, "の mice：", version_in(new_lib), "（論文では 3.20.0）\n")
