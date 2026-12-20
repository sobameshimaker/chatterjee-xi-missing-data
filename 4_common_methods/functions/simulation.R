# シミュレーションを実行するための関数：引数、途中経過の保存と再開、並列計算、結果の読み書き

# 引数は --名前=値 の形。既定値の型に合わせて読む
parse_args <- function(defaults) {
  args <- commandArgs(trailingOnly = TRUE)
  out <- lapply(names(defaults), function(k) {
    default <- defaults[[k]]
    hit <- args[startsWith(args, paste0("--", gsub("_", "-", k), "="))]
    if (!length(hit)) return(default)
    v <- sub("^--[^=]+=", "", hit[[1]])
    if (is.logical(default)) tolower(v) %in% c("true", "1", "yes") else if (is.integer(default)) as.integer(v) else if (is.numeric(default)) as.numeric(v) else v
  })
  stats::setNames(out, names(defaults))
}

# シミュレーションに共通する引数
#   --reps=反復の数 --workers=並列の数 --chunk-size=途中経過を保存する単位 --max-hours=時間の上限（0 ならなし）--smoke=true 動作確認（2 反復・条件を減らす）
run_config <- function(dir, run_id, reps) {
  cfg <- parse_args(list(reps = as.integer(reps), workers = 1L, chunk_size = 20L, max_hours = 0, smoke = FALSE))
  if (cfg$smoke) {
    run_id <- paste0(run_id, "_smoke")
    cfg$reps <- min(cfg$reps, 2L)
  }
  cfg$dir <- dir
  cfg$run_id <- run_id
  dir.create(file.path(dir, "results"), recursive = TRUE, showWarnings = FALSE)
  cfg
}

# 作業の単位（反復 × モデル × n）。同じ反復の中では、時間のかかる n の大きい順に配る
make_units <- function(reps, models, ns) {
  u <- expand.grid(n = rev(sort(ns)), model = models, repetition = seq_len(reps), stringsAsFactors = FALSE)
  u[, c("repetition", "model", "n")]
}

# one_unit(u) は units の 1 行を受け取り、結果の data.frame を返す。results/raw_<run_id>.rds にまとめて保存する
#   途中経過は results/chunks/<run_id>/ に保存し、同じ引数で実行し直すと続きから始める
run_chunked <- function(one_unit, units, cfg) {
  units$unit_id <- seq_len(nrow(units))
  res_dir <- file.path(cfg$dir, "results")
  chunk_dir <- file.path(res_dir, "chunks", cfg$run_id)
  if (cfg$smoke) unlink(chunk_dir, recursive = TRUE)   # 動作確認では、毎回はじめから計算する
  dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)
  say <- function(...) message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", cfg$dir, " (", cfg$run_id, ") | ", ...)
  chunk_files <- function() list.files(chunk_dir, pattern = "^chunk_.*\\.rds$", full.names = TRUE)
  done <- unique(unlist(lapply(chunk_files(), function(f) unique(readRDS(f)$unit_id))))
  remaining <- setdiff(units$unit_id, done)
  say(cfg$reps, " reps, ", nrow(units), " units (", length(done), " done), ", cfg$workers, " workers, R ", getRversion(), ", mice ", mice_version)
  if (cfg$workers > 1L && length(remaining)) {
    options(parallelly.maxWorkers.localhost = Inf, future.globals.maxSize = 2 * 1024^3)
    future::plan(future::multisession, workers = cfg$workers)
    on.exit(future::plan(future::sequential), add = TRUE)
  }
  run_one <- function(id) {
    out <- one_unit(as.list(units[units$unit_id == id, , drop = FALSE]))
    out$unit_id <- as.integer(id)
    out
  }
  started <- Sys.time()
  n_start <- length(remaining)
  while (length(remaining)) {
    ids <- utils::head(remaining, if (length(remaining) == n_start) max(1L, min(cfg$workers, cfg$chunk_size)) else cfg$chunk_size)
    chunk <- if (cfg$workers > 1L) {
      future.apply::future_lapply(ids, run_one, future.seed = TRUE, future.chunk.size = 1, future.packages = "mice")
    } else {
      lapply(ids, run_one)
    }
    save_rds(do.call(rbind, chunk), file.path(chunk_dir, sprintf("chunk_%06d_%06d.rds", min(ids), max(ids))))
    remaining <- setdiff(remaining, ids)
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    say(nrow(units) - length(remaining), "/", nrow(units), " units, ", sprintf("%.1f min elapsed, %.1f min left", elapsed / 60, elapsed / (n_start - length(remaining)) * length(remaining) / 60))
    if (length(remaining) && cfg$max_hours > 0 && elapsed > cfg$max_hours * 3600) {
      say("時間の上限に達したので、ここまでに終わった反復だけを保存する")
      break
    }
  }
  raw <- do.call(rbind, lapply(chunk_files(), readRDS))
  raw <- raw[raw$repetition <= cfg$reps, , drop = FALSE]
  save_rds(raw, file.path(res_dir, paste0("raw_", cfg$run_id, ".rds")))
  writeLines(c(R.version.string, paste("mice", mice_version), paste("date", Sys.Date())), file.path(res_dir, paste0("session_", cfg$run_id, ".txt")))
  say("done: ", nrow(raw), " rows")
  invisible(raw)
}

# ---- 結果の 1 行 ----
#   u = 作業の単位、cl = 欠測条件（missing_conditions の 1 行）、values = 名前の付いた数値、... = そのほかの列
complete_condition <- data.frame(mech = "COMPLETE", dir = "NONE", beta = 0)   # 完全データ（rate = 0）
result_row <- function(u, rate, cl, method, values, ...) {
  data.frame(repetition = as.integer(u$repetition), model = u$model, n = as.integer(u$n), rate = rate, mech = cl$mech, dir = cl$dir, beta = cl$beta,
             method = method, ..., as.list(values), stringsAsFactors = FALSE)
}
with_names <- function(values, names) {  # names の列をそろえる（values にないものは NA）
  out <- stats::setNames(rep(NA_real_, length(names)), names)
  out[base::names(values)] <- values
  out
}

# ---- 結果の読み書き ----
save_rds <- function(object, path) {  # 書きかけのファイルが残らないように、別名で書いてから名前を変える
  tmp <- tempfile(tmpdir = dirname(path), fileext = ".rds")
  saveRDS(object, tmp)
  file.rename(tmp, path)
}
read_raw <- function(dir, ...) {  # 複数の run_id をつなぐ（同じ行が 2 回出るときは先のものを残す）
  d <- do.call(rbind, lapply(c(...), function(id) readRDS(file.path(dir, "results", paste0("raw_", id, ".rds")))))
  d$unit_id <- NULL
  d[!duplicated(d[intersect(c("repetition", "type", "model", "n", "rate", "mech", "dir", "beta", "method", "estimand"), names(d))]), ]
}
write_csv <- function(d, path, digits = 6) {  # 小数は 6 桁。Excel で文字が化けないように BOM を付ける
  num <- vapply(d, function(v) is.numeric(v) && !is.integer(v), logical(1))
  d[num] <- lapply(d[num], function(v) ifelse(is.na(v), "", formatC(v, digits = digits, format = "f")))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- file(path, "wb")
  writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con)
  close(con)
  suppressWarnings(utils::write.table(d, path, sep = ",", row.names = FALSE, append = TRUE, fileEncoding = "UTF-8", na = "", qmethod = "double"))
  message("saved: ", path)
}
