# 获取 count matrix 和 series matrix

align <- function(rawdata, pdata, log) {
  count_ids <- colnames(rawdata)
  pdata_ids <- rownames(pdata)
  
  # 情况 1: 列名直接就是 GSM 编号
  if (all(count_ids %in% pdata_ids)) {
    rawdata <- rawdata[, pdata_ids]
    log("Alignment strategy 1: count colnames ARE pData rownames (GSM IDs).")
    return(list(rawdata = rawdata, pdata = pdata))
  }
  
  # 情况 2: pData 里某列的值 == count matrix 列名
  # 遍历 pData 所有字符型列，找到一列能完美匹配 count matrix 列名的
  char_cols <- names(pdata)[sapply(pdata, is.character)]
  for (col in char_cols) {
    vals <- as.character(pdata[[col]])
    
    # 2a: 精确匹配
    if (all(count_ids %in% vals)) {
      idx <- match(count_ids, vals)
      if (!any(is.na(idx)) && length(unique(idx)) == length(count_ids)) {
        pdata <- pdata[idx, ]
        log(sprintf("Alignment strategy 2a: exact match on pData column '%s'.",
                    col))
        return(list(rawdata = rawdata, pdata = pdata))
      }
    }
    
    # 2b: count 列名是 pData 该列值的子串
    match_idx <- sapply(count_ids, function(cid) {
      hits <- which(startsWith(vals, cid) | startsWith(cid, vals))
      if (length(hits) == 1) hits else NA_integer_
    })
    
    if (!any(is.na(match_idx)) && length(unique(match_idx)) == length(count_ids)) {
      pdata <- pdata[match_idx, ]
      log(sprintf("Alignment strategy 2b: substring match on pData column '%s'.",
                  col))
      return(list(rawdata = rawdata, pdata = pdata))
    }
  }
  
  # 情况 3: GEO supplementary file 名称匹配
  # 检查 pData 的 relation 列（通常包含 SRA 链接）
  relation_cols <- grep("relation", colnames(pdata), value = TRUE,
                        ignore.case = TRUE)
  for (col in relation_cols) {
    vals <- as.character(pdata[[col]])
    sra_ids <- sub(".*term=(SR[RX]\\d+).*", "\\1", vals)
    if (all(count_ids %in% sra_ids)) {
      idx <- match(count_ids, sra_ids)
      pdata <- pdata[idx, ]
      log(sprintf("Alignment strategy 3: SRA ID match from column '%s'.", col))
      return(list(rawdata = rawdata, pdata = pdata))
    }
  }
  
  # ---- 全部失败 ----
  log("ERROR: Cannot align count matrix to pData. Sample IDs do not match.",
      "ERROR")
  log(sprintf("  Count cols (first 5): %s",
              paste(head(count_ids, 5), collapse = ", ")), "ERROR")
  log(sprintf("  pData rows (first 5): %s",
              paste(head(pdata_ids, 5), collapse = ", ")), "ERROR")
  stop("Sample alignment failed. Fix manually in 00b_fix_pdata.R.")
}

fetch <- function(ctx) {
  cfg  <- ctx$cfg
  dirs <- ctx$dirs
  log  <- ctx$log_msg
  
  count_path  <- file.path(dirs$raw, cfg$count_file)
  matrix_path <- file.path(dirs$raw, basename(cfg$series_matrix))
  
  # Count matrix
  if (file.exists(count_path)) {
    log("Count matrix found (checkpoint hit), skipping download.")
  } else {
    log("Count matrix not found locally. Please place it in data/raw/.")
    stop(sprintf("Count file not found: %s", count_path))
  }
  
  rawdata <- tryCatch({
    df <- read.table(count_path, header = TRUE, row.names = 1,
                     check.names = FALSE)
    log(sprintf("Count matrix loaded: %d genes x %d samples",
                nrow(df), ncol(df)))
    df
  }, error = function(e) {
    log(sprintf("FAILED to read count matrix: %s", e$message), "ERROR")
    stop(e)
  })
  
  # Series matrix
  pdata_cache <- file.path(dirs$processed, paste0(cfg$geo_id, "_pdata.rda"))
  
  if (file.exists(pdata_cache)) {
    log("pData checkpoint found, loading cached version.")
    load(pdata_cache)  # loads 'pdata'
  } else if (!is.null(cfg$series_matrix) && file.exists(matrix_path)) {
    pdata <- tryCatch({
      gse <- getGEO(filename = matrix_path)
      pdata <- pData(gse)
      save(pdata, file = pdata_cache)
      log(sprintf("pData extracted: %d samples, %d fields",
                  nrow(pdata), ncol(pdata)))
      pdata
    }, error = function(e) {
      log(sprintf("FAILED to parse series matrix: %s", e$message), "WARN")
      log("Falling back to manual group assignment.")
      NULL
    })
  } else {
    log("No series matrix available. Will rely on manual group or config.",
        "WARN")
    pdata <- NULL
  }
  
  if (!is.null(pdata)) {
    aligned <- align(rawdata, pdata, log)
    rawdata <- aligned$rawdata
    pdata   <- aligned$pdata
    log(sprintf("Alignment check — first 3 samples: count=[%s], pdata=[%s]",
                paste(head(colnames(rawdata), 3), collapse=", "),
                paste(head(rownames(pdata), 3), collapse=", ")))
  }
  ctx$rawdata <- rawdata
  ctx$pdata <- pdata
  ctx
}