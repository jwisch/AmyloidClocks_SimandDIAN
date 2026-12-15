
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
    
    Z_true <- numeric(n_visits)
    Z_true[1] <- baseline_Z
   
     for (v in 2:n_visits) {
      prevZ_true <- Z_true[v - 1]
      years <- timepoints[v] - timepoints[v - 1]
      if (prevZ_true < minMeaningfulZ) {
        # Original model assumption:
        # No accumulation below minMeaningfulZ.
        dZ_true <- 0
      } else if (prevZ_true < maxMeaningfulZ) {
        # y = mx + b when accumulating
        dZ_true <- years * indiv_rate
      } else {
        # Minimal accumulation above maxMeaningfulZ.
        dZ_true <- years * indiv_rate * plateau_decay
      }
      #forcing a plateau
      Z_true[v] <- min(
        maxMeaningfulZ + 5,
        prevZ_true + dZ_true
      )
    }
    
    df_list[[id]] <- data.frame(
      ID = id,
      TimefromBaseline = timepoints,
      Z_true = Z_true,
      indiv_rate = indiv_rate,
      baseline_group = baseline_group,
      baseline_Z = baseline_Z
    )
  }
  
  df <- do.call(rbind, df_list)
  
  rownames(df) <- NULL
  
  return(df)
}
