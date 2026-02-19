# 从 pData 自动提取分组信息；失败时 fallback 到手动配置

assign_group <- function(ctx) {
  cfg   <- ctx$cfg
  pdata <- ctx$pdata
  log   <- ctx$log_msg
  
  group <- NULL
  
  # 策略 1: 从 pData 自动提取
  if (!is.null(pdata) && !is.null(cfg$group_field)) {
    if (cfg$group_field %in% colnames(pdata)) {
      matched_col <- cfg$group_field
    } else {
      # fallback 到正则匹配
      matched_col <- grep(cfg$group_field, colnames(pdata),
                          value = TRUE, ignore.case = TRUE)
    }
    
    if (length(matched_col) == 1) {
      raw_labels <- as.character(pdata[[matched_col]])
      
      if (!is.null(cfg$label_map)) {
        mapped <- cfg$label_map[raw_labels]
        unmapped <- is.na(mapped)
        if (any(unmapped)) {
          unknown <- unique(raw_labels[unmapped])
          log(sprintf("WARNING: Unmapped labels found: %s",
                      paste(unknown, collapse = ", ")), "WARN")
          log("These samples will be labeled as 'UNKNOWN'.", "WARN")
          mapped[unmapped] <- "UNKNOWN"
        }
        group <- unlist(mapped)
      } else {
        group <- raw_labels
      }
      log(sprintf("Group auto-parsed from column '%s': %s",
                  matched_col, paste(names(table(group)), collapse = ", ")))
      
    } else if (length(matched_col) > 1) {
      log(sprintf("Ambiguous group field: matched %d columns (%s). Skipping.",
                  length(matched_col),
                  paste(matched_col, collapse = ", ")), "WARN")
    } else {
      log(sprintf("Group field '%s' not found in pData.", cfg$group_field),
          "WARN")
    }
  }
  
  # 策略 2: 手动 fallback
  if (is.null(group) && !is.null(cfg$group_manual)) {
    group <- cfg$group_manual
    log("Using manual group assignment from config.")
  }
  
  if (is.null(group)) {
    stop("Cannot determine sample groups. Please set 'group_field' or 'group_manual' in config.")
  }
  
  # 校验：样本数是否匹配
  n_samples <- ncol(ctx$rawdata)
  if (length(group) != n_samples) {
    stop(sprintf(
      "Group length (%d) != sample count (%d). Check config.",
      length(group), n_samples
    ))
  }
  
  log(sprintf("Final grouping: %s",
              paste(sprintf("%s=%d", names(table(group)), table(group)),
                    collapse = ", ")))
  
  ctx$group <- factor(group)
  ctx
}