library(Budgeon)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(cutpointr)
library(mclust)
library(lme4)
library(MuMIn)
library(rlang)
library(forestplot)
library(tidyr)
library(lme4)
library(lmerTest)
library(sn)
library(plotly)
library(forcats)
library(emmeans) # for confidence intervals
library(export)
source("./functions.R")
source("./Simulation_functions.R")
source("./Fig1and2Funcs.R")
source("./ADNI_prep_for_analysis.R")

df_for_positivity <- readRDS("./Data/df_for_positivity_DIAN.RDS")

matched$Apos_by_plasma <- ifelse(matched$pTau217_Z > cp_PET_pT217_obj[[3]]$optimal_cutpoint, 1, 0)


get_nonConverters <- function(
    df,
    id_col,
    apos_col) {
  # Keep only IDs with >= 2 rows
  df_filtered <- df %>%
    group_by({{ id_col }}) %>%
    filter(n() >= 2) %>%
    ungroup()
# 1. Identify IDs that are strictly 0 (Never Positive)
zero_ids <- df %>%
  group_by({{ id_col }}) %>%
  filter(max({{ apos_col }}, na.rm = TRUE) == 0) %>% 
  pull({{ id_col }}) %>%
  unique()

# 2. Identify IDs that are strictly 1 (Always Positive in this window)
solo_ids <- df %>%
  group_by({{ id_col }}) %>%
  filter(min({{ apos_col }}, na.rm = TRUE) == 1) %>% 
  pull({{ id_col }}) %>%
  unique()
return(list(zero_ids, solo_ids))}



plot_nonConverter_histogram <- function(
    df,
    id_col,
    apos_col,
    time_col,
    timefrombaseline_col,
    plotTitle = NULL,
    seed = 123
) {
  
  #-----------------------------
  # Get non-converter IDs
  #-----------------------------
  nonConverter_obj <- get_nonConverters(
    df = df,
    id_col = {{ id_col }},
    apos_col = {{ apos_col }}
  )
  
  set.seed(seed)
  
  #=========================================================
  # ELEMENT 1:
  # Never positive
  # Use FIRST visit estimate logic
  #=========================================================
  zero_df <- df %>%
    filter(
      {{ id_col }} %in% nonConverter_obj[[1]],
      {{ timefrombaseline_col }} > 1
    ) %>%
    group_by({{ id_col }}) %>%
    mutate(
      first_time_val =
        {{ time_col }}[
          which.min({{ timefrombaseline_col }})
        ],
      Estimated_TimefromPositivity =
        first_time_val + {{ timefrombaseline_col }}
    ) %>%
    slice_sample(n = 1) %>%
    ungroup()
  
  #=========================================================
  # ELEMENT 2:
  # Always positive
  # Use LAST visit estimate logic
  #=========================================================
  solo_df <- df %>%
    filter(
      {{ id_col }} %in% nonConverter_obj[[2]],
      {{ timefrombaseline_col }} > 1
    ) %>%
    group_by({{ id_col }}) %>%
    
    # Randomly select ONE earlier row
    slice_sample(n = 1) %>%
    
    mutate(
      random_baseline =
        {{ timefrombaseline_col }}
    ) %>%
    
    # Pull max visit info from original subject data
    left_join(
      df %>%
        group_by({{ id_col }}) %>%
        summarise(
          max_baseline =
            max({{ timefrombaseline_col }}, na.rm = TRUE),
          
          max_timefrompos =
            {{ time_col }}[
              which.max({{ timefrombaseline_col }})
            ],
          
          .groups = "drop"
        ),
      by = rlang::as_name(
        rlang::ensym(id_col)
      )
    ) %>%
    
    mutate(
      Estimated_TimefromPositivity =
        max_timefrompos -
        (max_baseline - random_baseline)
    ) %>%
    ungroup()
  
  #=========================================================
  # Calculate proportions
  #=========================================================
  
  # Orange bars LEFT of zero
  orange_prop <- mean(
    zero_df$Estimated_TimefromPositivity < 0,
    na.rm = TRUE
  )
  
  # Purple bars RIGHT of zero
  purple_prop <- mean(
    solo_df$Estimated_TimefromPositivity > 0,
    na.rm = TRUE
  )
  
  # Labels
  orange_label <- paste0(
    "Always -, Predicted N-: ",
    round(orange_prop * 100, 1),
    "%"
  )
  
  purple_label <- paste0(
    "Always +, Predicted +: ",
    round(purple_prop * 100, 1),
    "%"
  )
  
  #-----------------------------
  # Plot
  #-----------------------------
  p <- ggplot() +
    
    geom_histogram(
      data = zero_df,
      aes(x = Estimated_TimefromPositivity),
      fill = "#E07529",
      alpha = 0.4,
      position = "identity"
    ) +
    
    geom_histogram(
      data = solo_df,
      aes(x = Estimated_TimefromPositivity),
      fill = "#7F7991",
      alpha = 0.4,
      position = "identity"
    ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed"
    ) +
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = orange_label,
      hjust = 1.1,
      vjust = 2,
      color = "#E07529",
      size = 6
    ) +
    
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = purple_label,
      hjust = 1.1,
      vjust = 4,
      color = "#7F7991",
      size = 6
    ) +
    
    theme_bw() +
    
    labs(
      x = "Forecasted Time from Positivity",
      y = "Count",
      title = plotTitle
    )
  
  return(p)
}

pa <- plot_nonConverter_histogram(
  df = matched,
  id_col = PTID,
  apos_col = Apos,
  time_col = TimefromApos_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "A. Amyloid PET, ADNI"
)

pb <- plot_nonConverter_histogram(
  df = matched,
  id_col = PTID,
  apos_col = Apos_by_plasma,
  time_col = TimefromApos_pT217_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "B. Plasma pTau217/AB42, ADNI"
)


pc <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_CL_Z,
  time_col = TimefromApos_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "C. Amyloid PET, DIAN"
)

pd <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_CSFpT181_Nico_Z,
  time_col = TimefromApos_CSFpT181_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "D. CSF pT181 - IPMS, DIAN"
)

pe <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_CSFpT217_Nico_Z,
  time_col = TimefromApos_CSFpT217_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "E. CSF pT217 - IPMS, DIAN"
)

pf <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_LUMIPULSE_CSF_pTau_Z,
  time_col = TimefromApos_LumipulseCSFpT181_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "F. CSF pT181 - Lumipulse, DIAN"
)

pg <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_plasmapTau181_Nico_Z,
  time_col = TimefromApos_plasmapT181_Nico_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "G. Plasma pTau181 - IPMS, DIAN"
)

ph <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_plasmapTau217_Nico_Z,
  time_col = TimefromApos_plasmapT217_Nico_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "H. Plasma pTau217 - IPMS, DIAN"
)

pi <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_plasmapTau181_jucker_Z,
  time_col = TimefromApos_plasmapT181_Jucker_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "I. Plasma pTau181 - Simoa, DIAN"
)

pj <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_AlamarpT181_Z,
  time_col = TimefromApos_AlamarpT181_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "J. Plasma pTau181 - Alamar, DIAN"
)


pk <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_AlamarpT217_Z,
  time_col = TimefromApos_AlamarpT217_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "K. Plasma pTau217 - Alamar, DIAN"
)

pl <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_AlamarCSF_pT181_Z,
  time_col = TimefromApos_AlamarCSFpT181_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "L. CSF pTau181 - Alamar, DIAN"
)

pm <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_AlamarCSF_pT217_Z,
  time_col = TimefromApos_AlamarCSFpT217_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "M. CSF pTau217 - Alamar, DIAN"
)


pn <- plot_nonConverter_histogram(
  df = df_for_positivity,
  id_col = newid18,
  apos_col = Apos_by_BD.pTau.217_Z,
  time_col = TimefromApos_BD.pTau.217_Z,
  timefrombaseline_col = TimefromBaseline,
  plotTitle = "L. CSF BD pTau217 - Alamar, DIAN"
)

layout_matrix <- rbind(c(1, 1, 2, 2),
                       c(3, 3, 4, 5),
                       c(6, 7, 8, 9),
                       c(10, 11, 12, 12))
grid.arrange(pa, pb, pc, pd,
             pe, pf, pg, ph,
             pi, pj, pk, pn, layout_matrix = layout_matrix)
#In both cases of Alamar CSF pTau181 and pTau217 there were no individuals who were always negative or always positive with longitudinal data for evaluation
graph2ppt(file = "./Figures/Supplement_CompareBaselinePredictionsOverTime.pptx", width = 6, height = 9)
