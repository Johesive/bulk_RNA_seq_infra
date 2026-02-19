# Gene ID 多体系映射

standardize_gene_id <- function(ctx) {
  cfg <- ctx$cfg
  log <- ctx$log_msg
  org <- get(cfg$org_db)
  
  rawdata <- ctx$rawdata
  original_ids <- rownames(rawdata)
  log(sprintf("Starting gene ID standardization: %d genes", length(original_ids)))
  
  # 剥离 ENSEMBL 版本号
  if (cfg$strip_ensembl_version && cfg$input_id_type == "ENSEMBL") {
    stripped <- sub("\\.\\d+$", "", original_ids)
    n_changed <- sum(stripped != original_ids)
    log(sprintf("Stripped ENSEMBL version from %d IDs", n_changed))
    rownames(rawdata) <- stripped
    original_ids <- stripped
  }
  
  # 去重：保留表达量最高的行
  dup_ids <- duplicated(original_ids)
  if (any(dup_ids)) {
    row_sums <- rowSums(rawdata)
    rawdata$`.gene_id` <- original_ids
    rawdata <- rawdata[order(-row_sums), ]
    rawdata <- rawdata[!duplicated(rawdata$`.gene_id`), ]
    rownames(rawdata) <- rawdata$`.gene_id`
    rawdata$`.gene_id` <- NULL
    log(sprintf("Removed %d duplicate gene IDs (kept highest expression)",
                sum(dup_ids)))
  }
  
  # 映射
  id_map <- data.frame(input_id = rownames(rawdata),
                       stringsAsFactors = FALSE)
  
  for (target in cfg$target_id_types) {
    if (target == cfg$input_id_type) {
      id_map[[target]] <- id_map$input_id
      next
    }
    mapped <- tryCatch({
      AnnotationDbi::mapIds(
        org,
        keys      = id_map$input_id,
        keytype   = cfg$input_id_type,
        column    = target,
        multiVals = "first"   # 一对多时取第一个
      )
    }, error = function(e) {
      log(sprintf("WARN: mapping to %s failed: %s", target, e$message), "WARN")
      rep(NA, nrow(id_map))
    })
    id_map[[target]] <- as.character(mapped)
    n_mapped <- sum(!is.na(id_map[[target]]))
    log(sprintf("Mapped to %s: %d / %d (%.1f%%)",
                target, n_mapped, nrow(id_map),
                100 * n_mapped / nrow(id_map)))
  }
  
  ctx$rawdata <- rawdata
  ctx$id_map  <- id_map
  log(sprintf("Gene ID standardization complete: %d genes retained",
              nrow(rawdata)))
  ctx
}