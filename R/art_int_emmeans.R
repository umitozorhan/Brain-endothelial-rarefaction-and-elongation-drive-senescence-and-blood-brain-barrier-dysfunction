library(lme4)
library(lmerTest)
library(emmeans)

calc_holm_sidak <- function(p) {
  p_clean <- p[!is.na(p)]
  k <- length(p_clean)
  if (k == 0) return(p)
  ord <- order(p_clean)
  p_ord <- p_clean[ord]
  p_adj_ord <- numeric(k)
  for (i in 1:k) {
    p_adj_ord[i] <- 1 - (1 - p_ord[i])^(k - i + 1)
  }
  if (k > 1) {
    for (i in 2:k) {
      p_adj_ord[i] <- max(p_adj_ord[i], p_adj_ord[i - 1])
    }
  }
  p_adj_ord <- pmin(p_adj_ord, 1)
  p_adj_clean <- numeric(k)
  p_adj_clean[ord] <- p_adj_ord
  out <- p
  out[!is.na(p)] <- p_adj_clean
  return(out)
}

calc_bky <- function(p, alpha = 0.05) {
  p_clean <- p[!is.na(p)]
  m <- length(p_clean)
  if (m == 0) return(p)
  q_prime <- alpha / (1 + alpha)
  ord <- order(p_clean)
  p_sorted <- p_clean[ord]
  comp_s1 <- p_sorted <= (1:m) / m * q_prime
  k <- max(c(0, which(comp_s1)))
  m0 <- if (k == 0) m else max(1, m - k)
  x <- (p_sorted * m0) / (1:m)
  if (m > 1) {
    for (i in (m - 1):1) {
      x[i] <- min(x[i], x[i + 1])
    }
  }
  x_capped <- pmin(x, 0.999999)
  q_bky_sorted <- x_capped / (1 - x_capped)
  q_bky_sorted <- pmin(q_bky_sorted, 1)
  q_bky_clean <- numeric(m)
  q_bky_clean[ord] <- q_bky_sorted
  out <- p
  out[!is.na(p)] <- q_bky_clean
  return(out)
}

to_int_luepsen <- function(x) {
  r <- rank(round(x, digits = 7), ties.method = "average")
  N <- length(r)
  qnorm(r / (N + 1))
}

analyze_art_emmeans <- function(file_path, 
                                factor1 = "Genotype", 
                                factor2 = "Treatment", 
                                subject_id = NULL,
                                response_cols = NULL,
                                contrast_type = "simple_effects", 
                                custom_pairs = NULL) {
  
  options(contrasts = c("contr.sum", "contr.poly"))
  
  req_pkgs <- c("lme4", "lmerTest", "emmeans")
  for (pkg in req_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(paste0("Package '", pkg, "' is required."))
    }
  }
  
  if (is.character(file_path)) {
    if (grepl("\\.csv$", file_path, ignore.case = TRUE)) {
      df <- read.csv(file_path, check.names = FALSE)
    } else if (grepl("\\.(xlsx?|xls)$", file_path, ignore.case = TRUE)) {
      if (!requireNamespace("readxl", quietly = TRUE)) {
        stop("Package 'readxl' is required to read Excel files.")
      }
      df <- as.data.frame(readxl::read_excel(file_path))
    } else {
      df <- read.table(file_path, header = TRUE, check.names = FALSE)
    }
  } else if (is.data.frame(file_path)) {
    df <- file_path
  } else {
    stop("Input must be a valid file path or data frame.")
  }
  
  df[[factor1]] <- factor(trimws(as.character(df[[factor1]])))
  df[[factor2]] <- factor(trimws(as.character(df[[factor2]])))
  if (!is.null(subject_id)) df[[subject_id]] <- factor(df[[subject_id]])
  
  exclude_cols <- c(factor1, factor2, "ID", "Id", "id", subject_id)
  if (is.null(response_cols)) {
    all_cols <- setdiff(names(df), exclude_cols)
    response_cols <- all_cols[sapply(df[all_cols], is.numeric)]
  }
  
  results <- list()
  
  for (y in response_cols) {
    valid_rows <- !is.na(df[[y]]) & !is.na(df[[factor1]]) & !is.na(df[[factor2]])
    if (!is.null(subject_id)) valid_rows <- valid_rows & !is.na(df[[subject_id]])
    df_sub <- df[valid_rows, , drop = FALSE]
    
    if (nrow(df_sub) < 4) {
      warning(paste("Variable", y, "has fewer than 4 valid observations. Skipping."))
      next
    }
    
    # -------------------------------------------------------------------------
    # Residual Alignment & INT Transformations
    # -------------------------------------------------------------------------
    y_val <- df_sub[[y]]
    f1    <- df_sub[[factor1]]
    f2    <- df_sub[[factor2]]
    
    ai  <- ave(y_val, f1, FUN = mean)
    bi  <- ave(y_val, f2, FUN = mean)
    abi <- ave(y_val, f1, f2, FUN = mean)
    mm  <- mean(y_val)
    
    r_full <- y_val - abi
    
    # Alignments for ANOVA effects
    df_sub$Y_align_f1  <- r_full + ai - mm
    df_sub$Y_align_f2  <- r_full + bi - mm
    df_sub$Y_align_int <- r_full + abi - ai - bi + 2 * mm
    
    # INT Transformations
    df_sub$Z_raw <- to_int_luepsen(y_val) # For Pairwise Post-Hocs
    df_sub$Z_f1  <- to_int_luepsen(df_sub$Y_align_f1)
    df_sub$Z_f2  <- to_int_luepsen(df_sub$Y_align_f2)
    df_sub$Z_int <- to_int_luepsen(df_sub$Y_align_int)
    
    # -------------------------------------------------------------------------
    # Model Fitting & Type III ANOVA Extraction
    # -------------------------------------------------------------------------
    anova_out <- tryCatch({
      if (!is.null(subject_id)) {
        fit_f1  <- suppressMessages(lmerTest::lmer(as.formula(paste0("Z_f1 ~ `", factor1, "` * `", factor2, "` + (1|`", subject_id, "`)")), data = df_sub))
        fit_f2  <- suppressMessages(lmerTest::lmer(as.formula(paste0("Z_f2 ~ `", factor1, "` * `", factor2, "` + (1|`", subject_id, "`)")), data = df_sub))
        fit_int <- suppressMessages(lmerTest::lmer(as.formula(paste0("Z_int ~ `", factor1, "` * `", factor2, "` + (1|`", subject_id, "`)")), data = df_sub))
        
        a_f1  <- stats::anova(fit_f1, type = 3, ddf = "Kenward-Roger")
        a_f2  <- stats::anova(fit_f2, type = 3, ddf = "Kenward-Roger")
        a_int <- stats::anova(fit_int, type = 3, ddf = "Kenward-Roger")
        
        get_row_lmer <- function(an_tab, term_str) {
          rn <- gsub("`", "", rownames(an_tab))
          an_tab[rn == term_str, , drop = FALSE]
        }
        
        row_f1  <- get_row_lmer(a_f1, factor1)
        row_f2  <- get_row_lmer(a_f2, factor2)
        row_int <- get_row_lmer(a_int, paste0(factor1, ":", factor2))
        
        data.frame(
          Effect   = c(factor1, factor2, paste0(factor1, ":", factor2)),
          F_val    = c(row_f1$`F value`, row_f2$`F value`, row_int$`F value`),
          Num_DF   = c(row_f1$NumDF, row_f2$NumDF, row_int$NumDF),
          Den_DF   = c(row_f1$DenDF, row_f2$DenDF, row_int$DenDF),
          p_val    = c(row_f1$`Pr(>F)`, row_f2$`Pr(>F)`, row_int$`Pr(>F)`),
          stringsAsFactors = FALSE
        )
      } else {
        fit_f1  <- lm(as.formula(paste0("Z_f1 ~ `", factor1, "` * `", factor2, "`")), data = df_sub)
        fit_f2  <- lm(as.formula(paste0("Z_f2 ~ `", factor1, "` * `", factor2, "`")), data = df_sub)
        fit_int <- lm(as.formula(paste0("Z_int ~ `", factor1, "` * `", factor2, "`")), data = df_sub)
        
        d_f1  <- drop1(fit_f1, scope = ~., test = "F")
        d_f2  <- drop1(fit_f2, scope = ~., test = "F")
        d_int <- drop1(fit_int, scope = ~., test = "F")
        
        get_row_drop1 <- function(d_tab, fit_obj, term_str) {
          rn <- gsub("`", "", rownames(d_tab))
          r  <- d_tab[rn == term_str, , drop = FALSE]
          data.frame(
            F_val  = r$`F value`,
            Num_DF = r$Df,             Den_DF = df.residual(fit_obj),             p_val  = r$`Pr(>F)`
          )
        }
        
        row_f1  <- get_row_drop1(d_f1, fit_f1, factor1)
        row_f2  <- get_row_drop1(d_f2, fit_f2, factor2)
        row_int <- get_row_drop1(d_int, fit_int, paste0(factor1, ":", factor2))
        
        data.frame(
          Effect   = c(factor1, factor2, paste0(factor1, ":", factor2)),
          F_val    = c(row_f1$F_val, row_f2$F_val, row_int$F_val),
          Num_DF   = c(row_f1$Num_DF, row_f2$Num_DF, row_int$Num_DF),
          Den_DF   = c(row_f1$Den_DF, row_f2$Den_DF, row_int$Den_DF),
          p_val    = c(row_f1$p_val, row_f2$p_val, row_int$p_val),
          stringsAsFactors = FALSE
        )
      }
    }, error = function(e) {
      warning(paste("ART+INT Model fitting failed for variable", y, ":", e$message))
      return(NULL)
    })
    
    # -------------------------------------------------------------------------
    # Post-Hoc Level: emmeans Contrasts on Z_raw (Unaligned INT)
    # -------------------------------------------------------------------------
    posthoc_df <- tryCatch({
      lmer_df_mode <- if (!is.null(subject_id)) "kenward-roger" else "asymptotic"
      
      # Fit model on Z_raw for pairwise comparisons
      if (!is.null(subject_id)) {
        fit_raw <- suppressMessages(lmerTest::lmer(as.formula(paste0("Z_raw ~ `", factor1, "` * `", factor2, "` + (1|`", subject_id, "`)")), data = df_sub))
      } else {
        fit_raw <- lm(as.formula(paste0("Z_raw ~ `", factor1, "` * `", factor2, "`")), data = df_sub)
      }
      
      if (contrast_type == "simple_effects") {
        emm_formula <- as.formula(paste0("pairwise ~ `", factor1, "` | `", factor2, "`"))
        emm_obj     <- emmeans::emmeans(fit_raw, specs = emm_formula, lmer.df = lmer_df_mode)
        emm_pairs   <- summary(emm_obj$contrasts, adjust = "none")
        ph_df       <- as.data.frame(emm_pairs)
      } else if (contrast_type == "custom_pairs" && !is.null(custom_pairs)) {
        emm_formula <- as.formula(paste0("~ `", factor1, "` * `", factor2, "`"))
        emm_grid    <- emmeans::emmeans(fit_raw, specs = emm_formula, lmer.df = lmer_df_mode)
        emm_pairs   <- summary(pairs(emm_grid, adjust = "none"))
        ph_df       <- as.data.frame(emm_pairs)
        
        clean_str <- function(s) gsub("[ (),_\\-]", "", s)
        matched_rows <- vector("list", length(custom_pairs))
        
        for (cp_idx in seq_along(custom_pairs)) {
          pair_vec <- custom_pairs[[cp_idx]]
          target1 <- clean_str(pair_vec[1])
          target2 <- clean_str(pair_vec[2])
          
          sub_match <- ph_df[sapply(ph_df$contrast, function(cnt) {
            cnt_clean <- clean_str(cnt)
            grepl(target1, cnt_clean) && grepl(target2, cnt_clean)
          }), ]
          
          matched_rows[[cp_idx]] <- sub_match
        }
        ph_df <- do.call(rbind, matched_rows)
      } else {
        emm_formula <- as.formula(paste0("pairwise ~ `", factor1, "` * `", factor2, "`"))
        emm_obj     <- emmeans::emmeans(fit_raw, specs = emm_formula, lmer.df = lmer_df_mode)
        emm_pairs   <- summary(emm_obj$contrasts, adjust = "none")
        ph_df       <- as.data.frame(emm_pairs)
      }
      
      ph_df$Variable <- y
      names(ph_df)[names(ph_df) == "p.value"] <- "p_raw"
      names(ph_df)[names(ph_df) == "t.ratio"] <- "t_statistic"
      
      p_raw_valid <- ph_df$p_raw[!is.na(ph_df$p_raw)]
      
      ph_df$p_adj_Sidak <- NA_real_
      ph_df$p_adj_Bonferroni  <- NA_real_
      ph_df$p_adj_Holm        <- NA_real_
      ph_df$p_adj_HolmSidak   <- NA_real_
      ph_df$p_adj_BH          <- NA_real_
      ph_df$p_adj_BY          <- NA_real_
      ph_df$p_adj_BKY         <- NA_real_
      
      if (length(p_raw_valid) > 0) {
        m_comp <- length(p_raw_valid)
        ph_df$p_adj_Sidak[!is.na(ph_df$p_raw)] <- 1 - (1 - p_raw_valid)^m_comp
        ph_df$p_adj_Bonferroni[!is.na(ph_df$p_raw)]  <- p.adjust(p_raw_valid, method = "bonferroni")
        ph_df$p_adj_Holm[!is.na(ph_df$p_raw)]        <- p.adjust(p_raw_valid, method = "holm")
        ph_df$p_adj_HolmSidak[!is.na(ph_df$p_raw)]   <- calc_holm_sidak(p_raw_valid)
        ph_df$p_adj_BH[!is.na(ph_df$p_raw)]          <- p.adjust(p_raw_valid, method = "BH")
        ph_df$p_adj_BY[!is.na(ph_df$p_raw)]          <- p.adjust(p_raw_valid, method = "BY")
        ph_df$p_adj_BKY[!is.na(ph_df$p_raw)]         <- calc_bky(p_raw_valid)
      }
      
      ph_df
    }, error = function(e) {
      warning(paste("emmeans post-hoc failed for variable", y, ":", e$message))
      return(NULL)
    })
    
    results[[y]] <- list(
      Anova_Table = anova_out,
      PostHoc     = posthoc_df
    )
  }
  
  return(results)
}