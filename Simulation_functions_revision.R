
# =============================================================================
# UPDATED SIMULATION FUNCTIONS
# 1. Generate latent trajectories
# 2. Calculate true threshold-crossing times
# 3. Add measurement error
# 4. Combine into a simulated cohort
# =============================================================================


# -----------------------------------------------------------------------------
# 1. Generate latent trajectories (NO measurement error)
# -----------------------------------------------------------------------------


generate_latent_trajectories <- function(
    n_ids = 300,
    n_visits = 8,
    avg_interval = 2.02,
    interval_noise = 1.06,
    minMeaningfulZ = 0.9022,
    AposThresh = 2.600,
    maxMeaningfulZ = 25,
    plateau_decay = 0.15,
    xi = 0,
    omega = 0.5,
    alpha = 0,
    annual_rate = 0.601,
    var_annual_rate = 0.934,
    baseline_probs = c(
      below = 0.12,
      conversionWindow = 0.75,
      between = 0.10,
      above = 0.03
    ),
    seed = NULL
) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # ---- Parameter checks ----
  
  stopifnot(n_ids > 0)
  stopifnot(n_visits >= 2)
  stopifnot(avg_interval > 0)
  stopifnot(interval_noise >= 0)
  stopifnot(minMeaningfulZ < AposThresh)
  stopifnot(AposThresh < maxMeaningfulZ)
  
  if (length(baseline_probs) != 4 ||
      any(baseline_probs < 0) ||
      abs(sum(baseline_probs) - 1) > 1e-8) {
    stop("baseline_probs must contain four nonnegative probabilities summing to 1.")
  }
  
  if (!is.null(xi) || !is.null(omega) || !is.null(alpha)) {
    
    if (any(vapply(
      list(xi = xi, omega = omega, alpha = alpha),
      is.null,
      logical(1)
    ))) {
      stop("xi, omega, and alpha must either all be supplied or all be NULL.")
    }
    
    if (omega <= 0) stop("omega must be positive.")
  }
  
  df_list <- vector("list", n_ids)
  
  for (id in seq_len(n_ids)) {
    
    # ---- Baseline amyloid assignment ----
    
    baseline_group <- sample(
      names(baseline_probs),
      size = 1,
      prob = baseline_probs
    )
    
    baseline_Z <- switch(
      baseline_group,
      below = runif(
        1,
        min = 0,
        max = minMeaningfulZ
      ),
      
      # Ensure these participants start below A+.
      conversionWindow = runif(
        1,
        min = minMeaningfulZ,
        max = AposThresh
      ),
      
      # These participants are already A+ at baseline.
      between = runif(
        1,
        min = AposThresh,
        max = maxMeaningfulZ
      ),
      
      above = runif(
        1,
        min = maxMeaningfulZ,
        max = maxMeaningfulZ + 3
      )
    )
    
    # ---- Individual-specific accumulation rate ----
    
    if (!is.null(xi)) {
      
      indiv_rate <- sn::rsn(
        n = 1,
        xi = xi,
        omega = omega,
        alpha = alpha
      )
      
    } else {
      
      indiv_rate <- rnorm(
        1,
        mean = annual_rate,
        sd = var_annual_rate
      )
      
    }
    
    # ---- Visit schedule based on characteristics from observational data----
    intervals <- abs(rnorm(n_visits - 1,
                           mean = avg_interval, sd = interval_noise))
    
    # Prevent exactly zero visit intervals.
    intervals <- pmax(intervals, 1e-6)
    timepoints <- c(0, cumsum(intervals))
    
    # ---- Latent biological trajectory ----
    
    # Z_true <- numeric(n_visits)
    # Z_true[1] <- baseline_Z
    # 
    # for (v in 2:n_visits) {
    #   prevZ_true <- Z_true[v - 1]
    #   years <- timepoints[v] - timepoints[v - 1]
    #   if (prevZ_true < minMeaningfulZ) {
    #     # Assumption:
    #     # No accumulation below minMeaningfulZ.
    #     dZ_true <- 0
    #   } else if (prevZ_true < maxMeaningfulZ) {
    #     # y = mx + b when accumulating
    #     dZ_true <- years * indiv_rate
    #   } else {
    #     # Minimal accumulation above maxMeaningfulZ.
    #     dZ_true <- years * indiv_rate * plateau_decay
    #   }
    #   #forcing a plateau
    #   Z_true[v] <- min(
    #     maxMeaningfulZ + 5,
    #     prevZ_true + dZ_true
    #   )
    # }
    Z_true <- numeric(n_visits)
    
    if (baseline_group == "conversionWindow") {
      
      # Randomly select the visit at which conversion occurs.
      # All visits from 2 through n_visits are eligible.
      conversion_visit <- sample(
        2:n_visits,
        size = 1
      )
      
      # Randomly select the latent Z value at conversion.
      conversion_Z <- runif(
        1,
        min = minMeaningfulZ,
        max = AposThresh
      )
      
      # Conversion time in years from baseline.
      conversion_time <- timepoints[conversion_visit]
      
      # Assign the baseline value exactly as originally generated.
      Z_true[1] <- baseline_Z
      
      # ---- Work backward from conversion ----
      
      if (conversion_visit > 2) {
        pre_conversion_times <- timepoints[2:(conversion_visit - 1)]
        Z_true[2:(conversion_visit - 1)] <-
          baseline_Z +
          (conversion_Z - baseline_Z) *
          pre_conversion_times / conversion_time
      }
      
      # Anchor the conversion visit.
      Z_true[conversion_visit] <- conversion_Z
      
      # ---- Work forward from conversion ----
      
      if (conversion_visit < n_visits) {
        for (v in (conversion_visit + 1):n_visits) {
          prevZ_true <- Z_true[v - 1]
          years <- timepoints[v] - timepoints[v - 1]
          if (prevZ_true < maxMeaningfulZ) {
            dZ_true <- years * indiv_rate
          } else {
            dZ_true <- years * indiv_rate * plateau_decay
              }
          Z_true[v] <- min(
            maxMeaningfulZ + 5,
            prevZ_true + dZ_true
          )
        }
      }
      
    } else {
      
      # ---- Original trajectory generation for non-converters ----
      
      Z_true[1] <- baseline_Z
      for (v in 2:n_visits) {
        prevZ_true <- Z_true[v - 1]
        years <- timepoints[v] - timepoints[v - 1]
        if (prevZ_true < minMeaningfulZ) {
          dZ_true <- 0
        } else if (prevZ_true < maxMeaningfulZ) {
          dZ_true <- years * indiv_rate
        } else {
          dZ_true <- years * indiv_rate * plateau_decay
        }
        
        Z_true[v] <- min(
          maxMeaningfulZ + 5,
          prevZ_true + dZ_true
        )
        
      }
      
    }
    df_list[[id]] <- data.frame(
      ID = rep(id, n_visits),
      TimefromBaseline = timepoints,
      Z_true = Z_true,
      indiv_rate = rep(indiv_rate, n_visits),
      baseline_group = rep(baseline_group, n_visits),
      baseline_Z = rep(baseline_Z, n_visits)
    )
  }
  
  df <- do.call(rbind, df_list)
  
  rownames(df) <- NULL
  
  return(df)
}




# -----------------------------------------------------------------------------
# 2. Calculate threshold-crossing times based on the no-noise scenario
# -----------------------------------------------------------------------------

calculate_true_crossing_time <- function(
    df,
    id_name = "ID",
    value_name = "Z_true",
    time_name = "TimefromBaseline",
    threshold = 2.600
) {

  ids <- unique(df[[id_name]])
  results <- vector("list", length(ids))
  
  for (i in seq_along(ids)) {
    id <- ids[i]
    sub <- df[df[[id_name]] == id, ]
    sub <- sub[order(sub[[time_name]]),]
    values <- sub[[value_name]]
    times <- sub[[time_name]]
    
    valid <- is.finite(values) & is.finite(times)
    values <- values[valid]
    times <- times[valid]
    
    if (length(values) < 2) {
      stop(paste("Insufficient observations for ID:", id))
    }
    
    # Already positive at baseline.
    if (values[1] >= threshold) {
      status <- "positive_at_baseline"
      crossing_time <- NA_real_
    } else {
      # Identify the first threshold crossing.
      crossing_idx <- which(
        values[-length(values)] < threshold &
          values[-1] >= threshold
      )
      if (length(crossing_idx) == 0) {
        status <- "not_converted"
        crossing_time <- NA_real_
      } else {
        j <- crossing_idx[1]
        # Linear interpolation between the two observations.
        crossing_time <- times[j] +
          (threshold - values[j]) *
          (times[j + 1] - times[j]) /
          (values[j + 1] - values[j])
        status <- "converter"
      }
    }
    
    results[[i]] <- data.frame(
      ID = id,
      true_crossing_time = crossing_time,
      true_status = status
    )
  }
  
  do.call(rbind, results)
}



# -----------------------------------------------------------------------------
# 3. Add measurement error to latent trajectories
# -----------------------------------------------------------------------------


add_measurement_error <- function(
    latent_df,
    measurement_cv,
    reference_mean,
    reference_sd,
    seed = NULL
) {

  if (!is.null(seed)) set.seed(seed)
  
  df <- latent_df
  
  # ---- Convert Z-scores to raw biomarker scale ----
  df$raw_true <- reference_mean +
    reference_sd * df$Z_true
  
  if (any(df$raw_true <= 0)) {
   warning(
      "Some latent raw biomarker values are nonpositive. ",
      "Check reference_mean and reference_sd."
    )
  }
  
  # ---- Generate multiplicative measurement error ----
  
  sigma_log <- sqrt(log(1 + measurement_cv^2))
  
  error_multiplier <- exp(
    rnorm(
      nrow(df),
      mean = -0.5 * sigma_log^2,
      sd = sigma_log
    )
  )
  
  df$raw_observed <- df$raw_true * error_multiplier
  
  # ---- Convert noisy measurements back to Z-score scale ----
  
  df$Z_observed <- (
    df$raw_observed - reference_mean
  ) / reference_sd
  
  # ---- Quantify measurement error ----
  
  df$measurement_error_raw <- df$raw_observed - df$raw_true
  
  df$measurement_error_percent <- (
    df$measurement_error_raw / df$raw_true
  ) * 100
  
  df$measurement_error_z <- df$Z_observed - df$Z_true
  
  return(df)
}



# -----------------------------------------------------------------------------
# 4. Wrapper to generate complete simulated cohort
# -----------------------------------------------------------------------------
generate_simulated_cohort <- function(
    n_ids = 300,
    n_visits = 8,
    avg_interval = 2.02,
    interval_noise = 1.06,
    minMeaningfulZ = 0.9022,
    AposThresh = 2.600,
    maxMeaningfulZ = 25,
    plateau_decay = 0.15,
    xi = NULL,
    omega = NULL,
    alpha = NULL,
    annual_rate = 0.601,
    var_annual_rate = 0.934,
    baseline_probs = c(
      below = 0.12,
      conversionWindow = 0.75,
      between = 0.10,
      above = 0.03
    ),
    measurement_cv = 0.10,
    reference_mean,
    reference_sd,
    seed = 6432,
    id_name = "ID",
    value_name = "Z_true",
    time_name = "TimefromBaseline"
) {
  
  # ---- Generate latent trajectories ----
  
  latent_df <- generate_latent_trajectories(
    n_ids = n_ids,
    n_visits = n_visits,
    avg_interval = avg_interval,
    interval_noise = interval_noise,
    minMeaningfulZ = minMeaningfulZ,
    AposThresh = AposThresh,
    maxMeaningfulZ = maxMeaningfulZ,
    plateau_decay = plateau_decay,
    xi = xi,
    omega = omega,
    alpha = alpha,
    seed = seed
    
    
    
  )
  # ---- Calculate true crossing times BEFORE adding noise ----
  
  true_crossings <- calculate_true_crossing_time(
    df = latent_df,
    id_name = id_name,
    value_name = value_name,
    threshold = AposThresh
  )

  # ---- Add raw-scale measurement error ----
  
  observed_df <- add_measurement_error(
    latent_df = latent_df,
    measurement_cv = measurement_cv,
    reference_mean = reference_mean,
    reference_sd = reference_sd,
    seed = seed + 1
  )

  # ---- Calculate observed crossing times separately ----
  
  observed_crossings <- calculate_true_crossing_time(
    df = observed_df,
    id_name = id_name,
    value_name = "Z_observed",
    threshold = AposThresh
  )
  
  # ---- Merge crossing information ----
  
  crossing_info <- merge(
    true_crossings,
    observed_crossings,
    by = id_name,
    suffixes = c("", "_observed")
  )
  
  names(crossing_info)[
    names(crossing_info) == "true_crossing_time_observed"
  ] <- "observed_crossing_time"
  
  names(crossing_info)[
    names(crossing_info) == "true_status_observed"
  ] <- "observed_status"
  
  # ---- Identify noise-induced conversions ----
  
  crossing_info$noise_induced_conversion <-
    crossing_info$observed_status == "converter" &
    crossing_info$true_status != "converter"
  
  # ---- Merge participant-level information into longitudinal data ----
  
  observed_df <- merge(
    observed_df,
    crossing_info,
    by = id_name,
    all.x = TRUE
  )
  
  observed_df <- observed_df[
    order(observed_df[[id_name]], observed_df[[time_name]]),
  ]
  
  rownames(observed_df) <- NULL
  
  return(list(
    data = observed_df,
    participant_summary = crossing_info,
    latent_data = latent_df
  ))
}


# Function to calculate variance explained between baseline/midpoint level and slope

get_variance_explained <- function(data,
                                   id_col,
                                   biomarker_col,
                                   time_col,
                                   cohort,
                                   R = 1000) {
  
  # Calculate individual rates of change using existing function
  roc_df <- get_RofC_df(
    data[!is.na(data[[biomarker_col]]), ],
    id_col,
    biomarker_col,
    time_col
  ) %>%
    as.data.frame()
  
  # Standardize ID column name
  names(roc_df)[names(roc_df) == id_col] <- "ID"
  
  # Extract baseline and midpoint biomarker levels
  level_df <- get_baseline_midpoint(
    data = data,
    id_col = id_col,
    biomarker_col = biomarker_col,
    time_col = time_col
  )
  
  # Merge individual rates with biomarker levels
  analysis_df <- roc_df %>%
    select(ID, rate_of_change) %>%
    inner_join(level_df, by = "ID") %>%
    filter(
      is.finite(rate_of_change),
      is.finite(baseline_level),
      is.finite(midpoint_level)
    )
  
  # Fit separate models
  predictors <- c("baseline_level", "midpoint_level")
  
  results <- lapply(predictors, function(predictor) {
    
    model_df <- analysis_df %>%
      filter(is.finite(.data[[predictor]]))
    
    model <- lm(
      reformulate(predictor, response = "rate_of_change"),
      data = model_df
    )
    
    model_summary <- summary(model)
    
    data.frame(
      cohort = cohort,
      biomarker = biomarker_col,
      predictor = predictor,
      n = nobs(model),
      R_squared = model_summary$r.squared,
      adjusted_R_squared = model_summary$adj.r.squared,
      slope = coef(model)[2],
      p_value = coef(model_summary)[2, 4]
    )
  })
  
  bind_rows(results)
}



#  Function to calculate baseline and midpoint levels ----

get_baseline_midpoint <- function(data,
                                  id_col,
                                  biomarker_col,
                                  time_col) {
  
  data %>%
    filter(
      !is.na(.data[[biomarker_col]]),
      !is.na(.data[[time_col]]),
      !is.na(.data[[id_col]])
    ) %>%
    group_by(.data[[id_col]]) %>%
    group_modify(~ {
      
      d <- .x %>%
        group_by(.data[[time_col]]) %>%
        summarize(
          biomarker = mean(.data[[biomarker_col]], na.rm = TRUE),
          .groups = "drop"
        ) %>%
        arrange(.data[[time_col]])
      
      # Require at least two distinct observations
      if (nrow(d) < 2) {
        return(data.frame(
          baseline_level = NA_real_,
          midpoint_level = NA_real_
        ))
      }
      
      # Baseline = first observed biomarker level
      baseline_level <- d$biomarker[1]
      
      # Midpoint = biomarker level halfway through
      # the individual's observation period
      midpoint_time <- mean(range(d[[time_col]]))
      
      midpoint_level <- approx(
        x = d[[time_col]],
        y = d$biomarker,
        xout = midpoint_time,
        rule = 1
      )$y
      
      data.frame(
        baseline_level = baseline_level,
        midpoint_level = midpoint_level
      )
      
    }) %>%
    ungroup() %>%
    rename(ID = all_of(id_col))
}


# ---- Helper: extract noise-free crossings from held-out visits ----
extract_heldout_crossings <- function(df_excluded, threshold = 2.600) {
  df_excluded %>%
    arrange(ID, TimefromBaseline) %>%
    group_by(ID) %>%
    mutate(
      Z_next      = lead(Z),
      Z_true_next = lead(Z_true),
      Time_next   = lead(TimefromBaseline)
    ) %>%
    filter(
      !is.na(Z_true_next),
      !is.na(Time_next),
      Z_true < threshold & Z_true_next >= threshold
    ) %>%
    mutate(
      Time_Crossing_true = TimefromBaseline +
        (threshold - Z_true) * (Time_next - TimefromBaseline) /
        (Z_true_next - Z_true)
    ) %>%
    slice(1L) %>%
    ungroup() %>%
    select(ID, Time_Crossing_true)
}

# ---- Helper: participant-level bootstrap sample (2 consecutive visits/ID) ----
sample_participant_bootstrap <- function(df_cohort, n_scans = 2L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  ids <- unique(df_cohort$ID)
  boot_ids <- sample(ids, size = length(ids), replace = TRUE)
  
  # Keep unique IDs per replicate for group-level curve fitting while varying cohort composition
  # (or use lapply with synthetic IDs if your downstream model allows duplicate IDs)
  sampled_list <- lapply(seq_along(boot_ids), function(k) {
    sub <- df_cohort[df_cohort$ID == boot_ids[k], , drop = FALSE]
    sub <- sub[order(sub$TimefromBaseline), , drop = FALSE]
    n <- nrow(sub)
    if (n <= n_scans) {
      out <- sub
    } else {
      start_idx <- sample.int(n - n_scans + 1L, size = 1L)
      out <- sub[start_idx:(start_idx + n_scans - 1L), , drop = FALSE]
    }
    out$Boot_ID <- k
    out
  })
  
  bind_rows(sampled_list)
}