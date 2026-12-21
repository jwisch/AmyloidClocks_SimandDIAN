##This script lets you run the bootstrapping to generate the data that goes into the
#MAE and RMSE plots that compare the relative importance of the skew-normal parameters

# --- libraries ---
library(mgcv)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(data.table)
library(grid)
library(export)
library(Budgeon)
source("./functions.R")
source("./Simulation_functions.R")
source("./Simulation_functions_revision.R")
out_dir <- "./Simulations20261221"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

combos <- expand.grid(
  xi    = c(-1, 0, 0.5, 1),
  omega = c(2, 1.5, 1, 0.5),
  alpha = c(-2, -1, 1, 2),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)


NBoots <- 1000 #set to 1000
min_merged_rows <- 50 #need to have at least this many rows of true converters to evaluate how well it worked
n_ids <- 300
n_visits <- 8
num_of_scans_for_model <- 2
max_followup_years <- 16

minMeaningfulZ <- 0.9022
AposThresh     <- 2.600
maxMeaningfulZ <- 25
plateau_decay  <- 0.15

#Comes from DIAN CL data
annual_rate     <- 0.601
var_annual_rate <- 0.934
avg_interval    <- 2.02
interval_noise  <- 1.06

measurement_cv <- 0.10
reference_mean <- 4
reference_sd   <- 6.759
# mean_within_above <- 0.08 # PIB: 8% ± 7% from Tolboom 2009 paper
# # 10.3% ± 1.25% for pTau217 alzpath from brum 2023
# # 16.7% ± 1.8% for pTau181 gothenberg simoa from brum 2023

#probability of conversion/starting points
baseline_probs <- c(
  below            = 0.12,
  conversionWindow = 0.75,
  between          = 0.10,
  above            = 0.03
)


time_grid <- seq(from = -5, to = 20, by = 0.5)
base_seed <- 8675309

# Diagnostic: checking measurement-error variance relative to reference SD
#Based on reviewer feedback
sigma_log <- sqrt(log(1 + measurement_cv^2))
implied_error_sd_z <- (reference_mean * measurement_cv) / reference_sd
message(sprintf(
  "Measurement CV=%.2f -> sigma_log=%.4f, approx baseline Z error SD=%.3f",
  measurement_cv, sigma_log, implied_error_sd_z
))

# ---- Main loop over parameter combinations ----
summary_metrics <- vector("list", nrow(combos))

for (combo_idx in seq_len(nrow(combos))) {
  xi    <- combos$xi[combo_idx]
  omega <- combos$omega[combo_idx]
  alpha <- combos$alpha[combo_idx]
  
  # Non-overlapping seed blocks per combo (latent vs error separated inside wrapper)
  combo_seed <- base_seed + combo_idx * 100000L
  
  combo_ok <- tryCatch({ #try catch to rule out distributions when they are too negative
    sim_out <- generate_simulated_cohort(
      n_ids            = n_ids,
      n_visits         = n_visits,
      avg_interval     = avg_interval,
      interval_noise   = interval_noise,
      minMeaningfulZ   = minMeaningfulZ,
      AposThresh       = AposThresh,
      maxMeaningfulZ   = maxMeaningfulZ,
      plateau_decay    = plateau_decay,
      xi               = xi,
      omega            = omega,
      alpha            = alpha,
      annual_rate      = annual_rate,
      var_annual_rate  = var_annual_rate,
      baseline_probs   = baseline_probs,
      measurement_cv   = measurement_cv,
      reference_mean   = reference_mean,
      reference_sd     = reference_sd,
      seed             = combo_seed,
      id_name          = "ID",
      value_name       = "Z_true",
      time_name        = "TimefromBaseline"
    )
    
    prefix <- sprintf("Simulation_alpha_%s_omega_%s_xi_%s_CV_%s", alpha, omega, xi, measurement_cv)
    saveRDS(sim_out, file.path(out_dir, paste0(prefix, "_generate_simulated_cohort_output.RDS")))
    
    cohort_df <- sim_out$data %>%
      mutate(Z = Z_observed) %>%
      filter(TimefromBaseline < max_followup_years)
    
    noise_induced_n <- sum(sim_out$participant_summary$noise_induced_conversion, na.rm = TRUE)
    
    mae_vec      <- rep(NA_real_, NBoots)
    rmse_vec     <- rep(NA_real_, NBoots)
    r2_vec       <- rep(NA_real_, NBoots)
    merged_n_vec <- integer(NBoots)
    
    curves_list <- vector("list", NBoots)
    interp_list <- vector("list", NBoots)
    
    for (b in seq_len(NBoots)) {
      boot_seed <- combo_seed + 50000L + b
      df_sample <- sample_participant_bootstrap(
        df_cohort = cohort_df,
        n_scans   = num_of_scans_for_model,
        seed      = boot_seed
      )
      
      # Fit clock on sampled visits using Boot_ID as subject identifier
      fit_input <- df_sample %>%
        filter(Z > minMeaningfulZ) %>%
        mutate(Orig_ID = ID, ID = Boot_ID) %>%
        as.data.frame()
      
      df_result <- get_Time_to_Positivity(
        fit_input,
        AposThresh,
        id_name    = "ID",
        time_name  = "TimefromBaseline",
        value_name = "Z"
      )
      colnames(df_result) <- c("ID", "Estimate", "Time_to_Positivity")
      df_result$run <- b
      
      # Held-out visits for out-of-window crossing reference (noise-free Z_true)
      used_keys <- paste(df_sample$ID, round(df_sample$TimefromBaseline, 6), sep = "_")
      all_keys  <- paste(cohort_df$ID, round(cohort_df$TimefromBaseline, 6), sep = "_")
      df_excluded <- cohort_df[!(all_keys %in% used_keys), , drop = FALSE]
      
      df_crossings_true <- extract_heldout_crossings(df_excluded, threshold = AposThresh)
      
      df_excluded_baseline <- df_excluded %>%
        filter(Z > minMeaningfulZ) %>%
        distinct(ID, .keep_all = TRUE)
      
      valid_idx <- which(!is.na(df_result$Time_to_Positivity) & !is.na(df_result$Estimate))
      if (length(valid_idx) >= 2L) {
        df_excluded_baseline$timefromApos <- approx(
          x    = df_result$Estimate[valid_idx],
          y    = df_result$Time_to_Positivity[valid_idx],
          xout = df_excluded_baseline$Z,
          rule = 1
        )$y
      } else {
        df_excluded_baseline$timefromApos <- NA_real_
      }
      
      df_excluded_baseline <- df_excluded_baseline %>%
        mutate(Estimated_Time_Crossing = TimefromBaseline - timefromApos) %>%
        filter(!is.na(Estimated_Time_Crossing), Estimated_Time_Crossing > 0)
      
      # Score strictly against NOISE-FREE crossing times
      merged_df <- inner_join(
        df_crossings_true,
        df_excluded_baseline %>% select(ID, Estimated_Time_Crossing),
        by = "ID"
      )
      merged_n_vec[b] <- nrow(merged_df)
      
      if (nrow(merged_df) >= min_merged_rows) {
        mae_vec[b]  <- MLmetrics::MAE(merged_df$Estimated_Time_Crossing, merged_df$Time_Crossing_true)
        rmse_vec[b] <- MLmetrics::RMSE(merged_df$Estimated_Time_Crossing, merged_df$Time_Crossing_true)
        r2_vec[b]   <- MLmetrics::R2_Score(merged_df$Estimated_Time_Crossing, merged_df$Time_Crossing_true)
      } else {
        warning(sprintf(
          "Combo %d (%s, %s, %s) boot %d: only %d matched crossings; recording NA.",
          combo_idx, xi, omega, alpha, b, nrow(merged_df)
        ), call. = FALSE)
      }
      
      curves_list[[b]] <- as.data.table(df_result)
      
      dt_res <- as.data.table(df_result)[!is.na(Time_to_Positivity) & !is.na(Estimate)]
      setorder(dt_res, Time_to_Positivity)
      if (nrow(dt_res) >= 2L) {
        interp <- approx(
          x    = dt_res$Time_to_Positivity,
          y    = dt_res$Estimate,
          xout = time_grid,
          rule = 1,
          ties = "ordered"
        )
        interp_list[[b]] <- data.table(
          run                = b,
          Time_to_Positivity = interp$x,
          Estimate           = interp$y
        )
      }
    }
    
    saveRDS(rbindlist(curves_list, fill = TRUE), file.path(out_dir, paste0(prefix, "_ResultingCurves_withinabove0.RDS")))
    saveRDS(rbindlist(interp_list, fill = TRUE), file.path(out_dir, paste0(prefix, "_InterpolatedCurves_withinabove0.RDS")))
    saveRDS(mae_vec,  file.path(out_dir, paste0(prefix, "_MAE_withinabove0.RDS")))
    saveRDS(rmse_vec, file.path(out_dir, paste0(prefix, "_RMSE_withinabove0.RDS")))
    saveRDS(r2_vec,   file.path(out_dir, paste0(prefix, "_R2_withinabove0.RDS")))
    
    summary_metrics[[combo_idx]] <- data.frame(
      combo_idx            = combo_idx,
      xi                   = xi,
      omega                = omega,
      alpha                = alpha,
      status               = "ok",
      error_msg            = NA_character_,
      noise_induced_n      = noise_induced_n,
      valid_boots          = sum(!is.na(mae_vec)),
      min_merged_n         = min(merged_n_vec, na.rm = TRUE),
      median_merged_n      = median(merged_n_vec, na.rm = TRUE),
      na_rate_metrics      = mean(is.na(mae_vec)),
      median_MAE_true_ref  = median(mae_vec, na.rm = TRUE),
      median_RMSE_true_ref = median(rmse_vec, na.rm = TRUE),
      median_R2_true_ref   = median(r2_vec, na.rm = TRUE)
    )
    
    message(sprintf(
      "[%d/%d] xi=%s, omega=%s, alpha=%s | noise_induced=%d | median MAE(true)=%.3f",
      combo_idx, nrow(combos), xi, omega, alpha, noise_induced_n,
      summary_metrics[[combo_idx]]$median_MAE_true_ref
    ))
    
    TRUE
  }, error = function(e) {
    msg <- sprintf(
      "xi = %s, omega = %s, alpha = %s failed to lead to a viable simulation cohort (%s)",
      xi, omega, alpha, conditionMessage(e)
    )
    message(msg)
    
    summary_metrics[[combo_idx]] <<- data.frame(
      combo_idx            = combo_idx,
      xi                   = xi,
      omega                = omega,
      alpha                = alpha,
      status               = "failed",
      error_msg            = conditionMessage(e),
      noise_induced_n      = NA_integer_,
      valid_boots          = 0L,
      min_merged_n         = NA_integer_,
      median_merged_n      = NA_real_,
      na_rate_metrics      = 1,
      median_MAE_true_ref  = NA_real_,
      median_RMSE_true_ref = NA_real_,
      median_R2_true_ref   = NA_real_
    )
    
    FALSE
  })
  
  if (!isTRUE(combo_ok)) next
}
  
  message(sprintf(
    "[%d/%d] xi=%s, omega=%s, alpha=%s | noise_induced=%d | median MAE(true)=%.3f",
    combo_idx, nrow(combos), xi, omega, alpha, noise_induced_n,
    summary_metrics[[combo_idx]]$median_MAE_true_ref
  ))
}

fwrite(rbindlist(summary_metrics), file.path(out_dir, "simulation_summary_true_ref.csv"))
    


