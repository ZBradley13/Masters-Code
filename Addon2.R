
# Extract the variance components
vc <- summary(big6AllModGroupFA5)$varcomp

# Print it to the console
print(vc)
# 1. Isolate the loadings (Lambda) for all 5 factors
# This looks for any row name containing !fa1, !fa2, !fa3, !fa4, or !fa5
loadings <- vc[grep("!fa[1-5]", rownames(vc)), "component"] 

# 2. Isolate the specific variances (Psi)
# This looks for any row name ending in !var
specific_vars <- vc[grep("!var", rownames(vc)), "component"]

# 3. Calculate the Variance Explained by Factors (Sum of squared loadings)
factor_variance <- sum(loadings^2)

# 4. Calculate the Total Genetic Variance
total_variance <- factor_variance + sum(specific_vars)

# 5. Calculate the Percentage
percent_explained <- (factor_variance / total_variance) * 100

print(paste("Your 5 factors explain", round(percent_explained, 2), "% of the total genetic variance."))


# 1. Pull the variance components
vc <- summary(big6AllModGroupFA5)$varcomp

# 2. Isolate ONLY the specific variance rows (!var)
specific_vars <- vc[grep("!var$", rownames(vc)), ]

# 3. Filter for significant Z-ratios (Z > 1.96)
# We also remove NAs just in case ASReml bounded a component and didn't calculate a Z-ratio
sig_specific_vars <- specific_vars[!is.na(specific_vars$z.ratio) & specific_vars$z.ratio > 1.96, ]

# 4. Clean up the names and build a nice data frame
sig_unique_df <- data.frame(
  Trait = gsub(".*!(.*)!var", "\\1", rownames(sig_specific_vars)),
  Unique_Variance = sig_specific_vars$component,
  SE = sig_specific_vars$std.error,
  Z_Ratio = sig_specific_vars$z.ratio
)

# 5. Sort them from highest Z-ratio to lowest so the most significant are at the top
sig_unique_df <- sig_unique_df[order(-sig_unique_df$Z_Ratio), ]
sig_unique_df2 <-sig_unique_df %>%
  select(Trait, Z_Ratio)
# Print the final list of your 7 traits
print(sig_unique_df2)


library(tidyverse)

# 1. Get the variance components table
vc <- summary(big6AllModGroupFA5)$varcomp

# 2. Extract the Loadings and calculate the Shared Variance (Communality) per trait
loading_rows <- vc[grep("!fa[1-5]$", rownames(vc)), ]

loadings_df <- data.frame(
  Trait = gsub(".*!(.*)!fa.*", "\\1", rownames(loading_rows)),
  Loading = loading_rows$component
)

# Square the loadings and sum them up for each trait
communality_df <- loadings_df %>%
  group_by(Trait) %>%
  summarize(Shared_Variance = sum(Loading^2), .groups = "drop")

# 3. Extract the Unique Variances (!var) per trait
specific_rows <- vc[grep("!var$", rownames(vc)), ]

specific_df <- data.frame(
  Trait = gsub(".*!(.*)!var", "\\1", rownames(specific_rows)),
  Specific_Variance = specific_rows$component
)

# 4. Merge them together and calculate the final percentages
variance_explained_df <- left_join(communality_df, specific_df, by = "Trait") %>%
  mutate(
    Total_Genetic_Variance = Shared_Variance + Specific_Variance,
    Percent_Explained = (Shared_Variance / Total_Genetic_Variance) * 100
  ) %>%
  # Sort from highest percentage to lowest
  arrange(desc(Percent_Explained))

# View the beautifully organized results
print(n=50,variance_explained_df)



library(tidyverse)

# 1. Get the variance components
vc <- summary(big6AllModGroupFA5)$varcomp

# 2. Extract the loadings and specific variances
loading_rows <- vc[grep("!fa[1-5]$", rownames(vc)), ]
specific_rows <- vc[grep("!var$", rownames(vc)), ]

# 3. Create a clean data frame for the loadings
loadings_df <- data.frame(
  Trait = gsub(".*!(.*)!fa.*", "\\1", rownames(loading_rows)),
  Factor = gsub(".*!(fa[1-5])$", "\\1", rownames(loading_rows)),
  Loading = loading_rows$component
)

# 4. Calculate the variance explained by EACH factor
factor_variances <- loadings_df %>%
  group_by(Factor) %>%
  summarize(Factor_Variance = sum(Loading^2), .groups = "drop")

# 5. Calculate the Total Genetic Variance across the entire model
total_shared_var <- sum(loadings_df$Loading^2)
total_unique_var <- sum(specific_rows$component)
total_genetic_var <- total_shared_var + total_unique_var

# 6. Calculate the percentage for each factor
factor_variances <- factor_variances %>%
  mutate(
    Percent_of_Total = (Factor_Variance / total_genetic_var) * 100
  ) %>%
  arrange(desc(Percent_of_Total)) # Sort from largest to smallest

# Print the final result
print(factor_variances)


##Ffor all environments now
library(tidyverse)

# ==============================================================================
# PART 1: GLOBAL PERCENTAGE OF VARIANCE EXPLAINED BY ALL FACTORS
# ==============================================================================

# Extract the variance components
vc <- summary(big6AllModFA5Combined)$varcomp

# 1. Isolate the loadings (Lambda) for all 5 factors
# This looks for any row name containing !fa1, !fa2, !fa3, !fa4, or !fa5
loadings <- vc[grep("!fa[1-5]", rownames(vc)), "component"] 

# 2. Isolate the specific variances (Psi)
# This looks for any row name ending in !var
specific_vars <- vc[grep("!var", rownames(vc)), "component"]

# 3. Calculate the Variance Explained by Factors (Sum of squared loadings)
factor_variance <- sum(loadings^2)

# 4. Calculate the Total Genetic Variance
total_variance <- factor_variance + sum(specific_vars)

# 5. Calculate the Percentage
percent_explained <- (factor_variance / total_variance) * 100

print(paste("Your 5 factors explain", round(percent_explained, 2), "% of the total genetic variance."))


# ==============================================================================
# PART 2: ISOLATE TRAITS WITH SIGNIFICANT SPECIFIC VARIANCE (Z > 1.96)
# ==============================================================================

# 1. Pull the variance components (re-pulling just in case, though it's the same vc)
vc <- summary(big6AllModFA5Combined)$varcomp

# 2. Isolate ONLY the specific variance rows (!var)
specific_vars <- vc[grep("!var$", rownames(vc)), ]

# 3. Filter for significant Z-ratios (Z > 1.96)
# We also remove NAs just in case ASReml bounded a component and didn't calculate a Z-ratio
sig_specific_vars <- specific_vars[!is.na(specific_vars$z.ratio) & specific_vars$z.ratio > 1.96, ]

# 4. Clean up the names and build a nice data frame
sig_unique_df <- data.frame(
  Trait = gsub(".*!(.*)!var", "\\1", rownames(sig_specific_vars)),
  Unique_Variance = sig_specific_vars$component,
  SE = sig_specific_vars$std.error,
  Z_Ratio = sig_specific_vars$z.ratio
)

# 5. Sort them from highest Z-ratio to lowest so the most significant are at the top
sig_unique_df <- sig_unique_df[order(-sig_unique_df$Z_Ratio), ]
sig_unique_df2 <- sig_unique_df %>%
  select(Trait, Z_Ratio)

# Print the final list of your significant traits
print(sig_unique_df2)


# ==============================================================================
# PART 3: PERCENTAGE OF VARIANCE EXPLAINED PER TRAIT
# ==============================================================================

# 1. Get the variance components table
vc <- summary(big6AllModFA5Combined)$varcomp

# 2. Extract the Loadings and calculate the Shared Variance (Communality) per trait
loading_rows <- vc[grep("!fa[1-5]$", rownames(vc)), ]

loadings_df <- data.frame(
  Trait = gsub(".*!(.*)!fa.*", "\\1", rownames(loading_rows)),
  Loading = loading_rows$component
)

# Square the loadings and sum them up for each trait
communality_df <- loadings_df %>%
  group_by(Trait) %>%
  summarize(Shared_Variance = sum(Loading^2), .groups = "drop")

# 3. Extract the Unique Variances (!var) per trait
specific_rows <- vc[grep("!var$", rownames(vc)), ]

specific_df <- data.frame(
  Trait = gsub(".*!(.*)!var", "\\1", rownames(specific_rows)),
  Specific_Variance = specific_rows$component
)

# 4. Merge them together and calculate the final percentages
variance_explained_df <- left_join(communality_df, specific_df, by = "Trait") %>%
  mutate(
    Total_Genetic_Variance = Shared_Variance + Specific_Variance,
    Percent_Explained = (Shared_Variance / Total_Genetic_Variance) * 100
  ) %>%
  # Sort from highest percentage to lowest
  arrange(desc(Percent_Explained))

# View the beautifully organized results
print(n=50,variance_explained_df)


# ==============================================================================
# PART 4: VARIANCE ACCOUNTED FOR BY EACH FACTOR
# ==============================================================================

# 1. Get the variance components
vc <- summary(big6AllModFA5Combined)$varcomp

# 2. Extract the loadings and specific variances
loading_rows <- vc[grep("!fa[1-5]$", rownames(vc)), ]
specific_rows <- vc[grep("!var$", rownames(vc)), ]

# 3. Create a clean data frame for the loadings
loadings_df <- data.frame(
  Trait = gsub(".*!(.*)!fa.*", "\\1", rownames(loading_rows)),
  Factor = gsub(".*!(fa[1-5])$", "\\1", rownames(loading_rows)),
  Loading = loading_rows$component
)

# 4. Calculate the variance explained by EACH factor
factor_variances <- loadings_df %>%
  group_by(Factor) %>%
  summarize(Factor_Variance = sum(Loading^2), .groups = "drop")

# 5. Calculate the Total Genetic Variance across the entire model
total_shared_var <- sum(loadings_df$Loading^2)
total_unique_var <- sum(specific_rows$component)
total_genetic_var <- total_shared_var + total_unique_var

# 6. Calculate the percentage for each factor
factor_variances <- factor_variances %>%
  mutate(
    Percent_of_Total = (Factor_Variance / total_genetic_var) * 100
  ) %>%
  arrange(desc(Percent_of_Total)) # Sort from largest to smallest

# Print the final result
print(factor_variances)





roup_names <- unique(big6AllLong$Group) # Replace 'Group' with your actual grouping column name

cor_list <- list()

for(g in group_names){
  # Filter for one group and pivot to wide format
  wide_data <- big6AllLong %>%
    filter(Group == g) %>%
    select(plotNumber, Trait, measure_scaled) %>% # Ensure these column names match yours
    pivot_wider(names_from = Trait, values_from = measure_scaled) %>%
    select(-plotNumber) # Remove IDs so only numbers remain
  
  # Calculate the correlation matrix for this group
  # use = "pairwise.complete.obs" handles missing data (NAs)
  cor_list[[g]] <- cor(wide_data, use = "pairwise.complete.obs")
}
my_traits <- unique(big6AllLong$Trait)

# 2. Start the loop through your correlation list
for(i in seq_along(cor_list)){
  
  # Grab the current matrix
  mat <- cor_list[[i]]
  if(is.null(mat) || ncol(mat) < 2) next
  
  # --- STEP A: MAP MESSY NAMES TO CLEAN NAMES ---
  # We create a vector to hold the new names
  new_names <- colnames(mat)
  
  for(clean_name in my_traits) {
    # We remove dots from the matrix names to make matching easier
    clean_mat_names <- gsub("\\.", " ", colnames(mat))
    
    # Check if the clean trait exists inside the messy matrix name
    # (e.g., does "Heading" exist in "Heading.CO_321...")
    match_idx <- grepl(clean_name, clean_mat_names, fixed = TRUE, ignore.case = TRUE)
    
    if(any(match_idx)) {
      new_names[match_idx] <- clean_name
    }
  }
  
  # --- STEP B: SUBSET THE MATRIX ---
  # Only keep columns that were successfully renamed to one of your 'my_traits'
  keep_indices <- which(new_names %in% my_traits)
  
  if(length(keep_indices) < 2) {
    message(paste("Group", i, "skipped: No traits from your list were found in the matrix."))
    next
  }
  
  final_mat <- mat[keep_indices, keep_indices]
  colnames(final_mat) <- new_names[keep_indices]
  rownames(final_mat) <- new_names[keep_indices]
  
  # --- STEP C: PLOT ---
  # Use a smaller font (tl.cex) to avoid that "text margin" error
  corrplot(final_mat, 
           method = "color", 
           col = col_palette(200),
           type = "upper", 
           order = "original", # Keep your specific trait order
           tl.col = "black", 
           tl.srt = 45, 
           diag = FALSE, 
           addCoef.col = "black", 
           number.cex = 0.01, 
           title = paste("Group:", group_names[i]),
           mar = c(0,0,2,0),
           tl.cex = 0.6)
}


##Show bar graphs of mean performance among groups for yield and also correlations among traits
big6All <- big6All %>%
mutate(Group = case_when(
      grepl("^IL|^07-19334$|^16-8048|^12-26004", germplasmName) ~ "IL",
      grepl("^OH", germplasmName) ~ "OH",
      grepl("^X", germplasmName)  ~ "X",
      grepl("^PU|21PU|22PU", germplasmName) ~ "PU",
      grepl("^NY", germplasmName) ~ "NY",
      grepl("^MI", germplasmName) ~ "MI",
      TRUE ~ "Control"))



big6IL <- big6All %>%
  filter(Group == "IL")%>%
  mutate(groupYield = sum(yield))
 
big6KY <- big6All %>%
  filter(Group == "X")%>%
  mutate(groupYield = sum(yield))

big6MI <- big6All %>%
  filter(Group == "MI")%>%
  mutate(groupYield = sum(yield))

big6OH <- big6All %>%
  filter(Group == "OH")%>%
  mutate(groupYield = sum(yield))

big6IN <- big6All %>%
  filter(Group == "PU")%>%
  mutate(groupYield = sum(yield))

big6NY <- big6All %>%
  filter(Group == "NY")%>%
  mutate(groupYield = sum(yield))

big6CombinedGraphs <- bind_rows(big6IL, big6KY, big6MI, big6OH, big6IN, big6NY)
big6BarGraphs <- big6CombinedGraphs %>%
  group_by(Group) %>% 
  summarise(groupYield = sum(groupYield)) %>%   
  ungroup() %>%
  mutate(
    avgYield = mean(groupYield),                
    yieldDifference = groupYield - avgYield    
  )
ggplot(big6BarGraphs, aes(x = Group, y = yieldDifference)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  labs(title = "Yield Difference by Group",
       x = "Group",
       y = "Yield Difference")

##Now by correlations
big6CorrGraphs <- as.data.frame(Gen_Cor_Matrix) %>%
  group_by(Group) %>%
  summarise(
    correlation = cor(yield, senOnset, use = "complete.obs")
  ) %>%
  ungroup()

ggplot(big6CorrGraphs, aes(x = Group, y = correlation)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  labs(
    title = "Correlation between Yield and Senescence Onset by Group",
    x = "Group",
    y = "Correlation"
  )

big6CorrGraphsSpikelet <- big6CombinedGraphs %>%
  group_by(Group) %>%
  summarise(
    correlation = cor(yield, spikeletCount, use = "complete.obs")
  ) %>%
  ungroup()

ggplot(big6CorrGraphsSpikelet, aes(x = Group, y = correlation)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  labs(
    title = "Correlation between Yield and Spikelet Count",
    x = "Group",
    y = "Correlation"
  )

big6CorrGraphsTTMR <- big6CombinedGraphs %>%
  group_by(Group) %>%
  summarise(
    correlation = cor(yield, normalizedTimeToMaxRate, use = "complete.obs")
  ) %>%
  ungroup()

ggplot(big6CorrGraphsTTMR, aes(x = Group, y = correlation)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  labs(
    title = "Correlation between Yield and TTmr",
    x = "Group",
    y = "Correlation"
  )

big6CorrGraphsAUC <- big6CombinedGraphs %>%
  group_by(Group) %>%
  summarise(
    correlation = cor(yield, areaUnderSenCurve, use = "complete.obs")
  ) %>%
  ungroup()

ggplot(big6CorrGraphsAUC, aes(x = Group, y = correlation)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  labs(
    title = "Correlation between Yield and AUC",
    x = "Group",
    y = "Correlation"
  )

big6CorrGraphsTTSO <- big6CombinedGraphs %>%
  group_by(Group) %>%
  summarise(
    correlation = cor(yield, headToSenOnset, use = "complete.obs")
  ) %>%
  ungroup()

ggplot(big6CorrGraphsTTSO, aes(x = Group, y = correlation)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  labs(
    title = "Correlation between Yield and TTso",
    x = "Group",
    y = "Correlation"
  )

big6CorrGraphsAwns <- big6CombinedGraphs %>%
  group_by(Group) %>%
  summarise(
    correlation = cor(yield, Awnedness, use = "complete.obs")
  ) %>%
  ungroup()

ggplot(big6CorrGraphsAwns, aes(x = Group, y = correlation)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  labs(
    title = "Correlation between Yield and Awns",
    x = "Group",
    y = "Correlation"
  )

big6CorrGraphsSpikeHarvest <- big6CombinedGraphs %>%
  group_by(Group) %>%
  summarise(
    correlation = cor(harvestGDD, spikeletCount, use = "complete.obs")
  ) %>%
  ungroup()

ggplot(big6CorrGraphsAwns, aes(x = Group, y = correlation)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  labs(
    title = "Correlation between HMD and Spikelet Count",
    x = "Group",
    y = "Correlation"
  )


##Yield among environments bar graphs


library(tidyverse)

analyze_location <- function(df, location_name) {
  # 1. Assign Groups
  processed_df <- df %>%
    mutate(Group = case_when(
      grepl("^IL|^07-19334$|^16-8048|^12-26004", germplasmName) ~ "IL",
      grepl("^OH", germplasmName) ~ "OH",
      grepl("^X", germplasmName)  ~ "X",
      grepl("^PU|21PU|22PU", germplasmName) ~ "PU",
      grepl("^NY", germplasmName) ~ "NY",
      grepl("^MI", germplasmName) ~ "MI",
      TRUE ~ "Control"
    ))
  
  # 2. Calculate Statistics
  bar_data <- processed_df %>%
    group_by(Group) %>%
    summarise(groupTotal = sum(yield, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(
      avgYield = mean(groupTotal),
      yieldDifference = groupTotal - avgYield
    )
  
  # 3. Create the Plot
  plot <- ggplot(bar_data, aes(x = Group, y = yieldDifference)) +
    geom_bar(stat = "identity", fill = "steelblue") +
    theme_minimal() +
    labs(
      title = paste("Yield Difference by Group -", location_name),
      x = "Group",
      y = "Yield Difference"
    )
  
  return(plot)
}
locations <- unique(big6Combined$source)

for (loc in locations) {
  # Filter data for the specific location
  location_data <- big6Combined %>% filter(source == loc)
  
  # Run our function
  p <- analyze_location(location_data, loc)
  
  # Display the plot
  print(p)
  
  # Optional: Save each plot as a PNG
  # ggsave(filename = paste0("yield_", loc, ".png"), plot = p)
}
##Yield correlations for IL
yield_il_df = big6CombinedLong[
  (big6CombinedLong['TrtEnv'] == 'yield') & 
    (big6CombinedLong['Group'] == 'IL')
]

ILyield <- big6CombinedLong %>%
  filter(Group == "IL", Trait == "yield")

# Step 2: Pivot the data to wide format
# Rows = Germplasm ID, Columns = Source, Values = Yield
ILyield_wide <- ILyield %>%
  pivot_wider(
    names_from = source,     # Each source (e.g., urbana) becomes a column
    values_from = Value,     # The yield values fill the cells
    id_cols = germplasmName    # Each row is a unique genotype
  )

# 2. Calculate the correlation matrix
# We use use = "pairwise.complete.obs" so that it handles missing data 
# (NAs) by comparing only the genotypes shared between two specific sources.

yield_corr_matrix <- cor(ILyield_wide %>% select(-germplasmName), 
                         use = "pairwise.complete.obs")

# 3. View the correlations for Urbana specifically
urbana_correlations <- yield_corr_matrix[, "Big6"]
print(sort(urbana_correlations, decreasing = TRUE))




##Test Code
senescence_traits <- names(big6All)[grep("^Flag", names(big6All), ignore.case = TRUE)]

# 2. Run the loop
for (trait in senescence_traits) {
  
  # Create the plot
  # We use .data[[trait]] to tell ggplot to look for the string stored in our variable
  p <- ggplot(big6All, aes(x = plotNumber, y = .data[[trait]])) +
    geom_point(color = "forestgreen", alpha = 0.6) +
    geom_line(alpha = 0.2) + # Optional: helps visualize trends across plot numbers
    theme_minimal() +
    labs(
      title = paste("Senescence Score:", trait),
      subtitle = "Visualizing trait distribution across plot numbers",
      x = "Plot Number",
      y = "Score"
    )
  
  # 3. You MUST use print() inside a loop to display the plot
  print(p)
  
  # Optional: Uncomment the line below to save each plot as a PNG automatically
  # ggsave(filename = paste0("plot_", trait, ".png"), plot = p, width = 8, height = 6)
}

##Looking at error among derived traits
##maxSenRate first, it looks normal and evenly distributed so that is good
big6AllDerivedMeans <- big6All %>%
  mutate(
    overall_mean = mean(maxSenRate, na.rm = TRUE),
    residual = maxSenRate - overall_mean
  )

# Plotting the residuals by Plot Number
ggplot(big6All, aes(x = plotNumber, y = residual)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") + # The "average" line
  geom_point() +
  geom_segment(aes(xend = plotNumber, yend = 0), alpha = 0.2) + # Draws lines to the mean
  theme_minimal() +
  labs(title = "Residuals: Distance of each plot from the global mean")

model <- lm(maxSenRate ~ germplasmName, data = big6All, na.action = na.exclude)

# 2. Add the residuals back to your dataframe
big6All$model_resid <- resid(model)

# 3. Plot these "Corrected" residuals
ggplot(big6All, aes(x = plotNumber, y = model_resid)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "blue") +
  geom_point(aes(color = abs(model_resid) > sd(model_resid)*2)) + # Highlights outliers
  scale_color_manual(values = c("black", "orange"), guide = "none") +
  theme_minimal() +
  labs(title = "Model Residuals (Adjusted for Variety)",
       subtitle = "Orange points are potential outliers (more than 2SD away)")

ggplot(big6All, aes(x = model_resid)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "white") +
  theme_minimal() +
  labs(title = "Distribution of Residuals", x = "Residual Value", y = "Count")

##Other Traits
traits <- c("headingSenDuration", "areaUnderSenCurve", "GDD_at_maxRate", 
            "normalizedTimeToMaxRate", "harvestGDD", "headToSenOnset")

# 2. Start the loop
for (trait in traits) {
  
  message(paste("Processing trait:", trait))
  
  # --- STEP A: Global Residuals ---
  # Use .data[[trait]] to handle the string variable name
  overall_mean <- mean(big6All[[trait]], na.rm = TRUE)
  big6All$temp_residual <- big6All[[trait]] - overall_mean
  
  p1 <- ggplot(big6All, aes(x = plotNumber, y = temp_residual)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    geom_point() +
    geom_segment(aes(xend = plotNumber, yend = 0), alpha = 0.2) +
    theme_minimal() +
    labs(title = paste(trait, "- Global Residuals"),
         subtitle = "Distance from experiment-wide mean",
         y = "Residual", x = "Plot Number")
  
  print(p1)
  
  # --- STEP B: Model-Based Residuals (Adjusted for Germplasm) ---
  # We create a dynamic formula: trait ~ germplasmName
  formula_str <- as.formula(paste(trait, "~ germplasmName"))
  model <- lm(formula_str, data = big6All, na.action = na.exclude)
  
  # Save residuals back to the dataframe temporarily
  big6All$temp_model_resid <- resid(model)
  current_sd <- sd(big6All$temp_model_resid, na.rm = TRUE)
  
  p2 <- ggplot(big6All, aes(x = plotNumber, y = temp_model_resid)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "blue") +
    geom_point(aes(color = abs(temp_model_resid) > (current_sd * 2))) +
    scale_color_manual(values = c("black", "orange"), guide = "none") +
    theme_minimal() +
    labs(title = paste(trait, "- Model Residuals"),
         subtitle = "Adjusted for germplasmName (Orange > 2SD)",
         y = "Residual", x = "Plot Number")
  
  print(p2)
  
  # --- STEP C: Distribution Histogram ---
  p3 <- ggplot(big6All, aes(x = temp_model_resid)) +
    geom_histogram(bins = 30, fill = "steelblue", color = "white") +
    theme_minimal() +
    labs(title = paste(trait, "- Distribution of Residuals"), 
         x = "Residual Value", y = "Count")
  
  print(p3)
  
  # Clean up temporary columns before next iteration
  big6All$temp_residual <- NULL
  big6All$temp_model_resid <- NULL
}

##Looking at variance within and between senescence curves
library(broom) # For the tidy() and glance() functions

# Extract parameters and model stats
model_stats <- logisticFits %>%
  filter(!map_lgl(model, is.null)) %>% # Keep only successful fits
  mutate(
    # Get parameters (K, r, t0)
    params = map(model, tidy),
    # Get model-wide stats (RSS, Sigma/Residual Error)
    glance_stats = map(model, glance)
  ) %>%
  unnest(glance_stats) %>%
  select(germplasmName, plotNumber, Group, sigma, params)

# Expand the parameters into separate columns for K, r, and t0
param_wide <- model_stats %>%
  unnest(params) %>%
  select(germplasmName, plotNumber, Group, sigma, term, estimate) %>%
  tidyr::pivot_wider(names_from = term, values_from = estimate)

# Plotting Within-Plot Error across the experiment
ggplot(param_wide, aes(x = plotNumber, y = sigma, color = Group)) +
  geom_point() +
  geom_smooth(method = "loess", se = FALSE) +
  geom_hline(yintercept = mean(param_wide$sigma), linetype = "dashed") +
  theme_minimal() +
  labs(title = "Within-Plot Variability (Residual Error)",
       subtitle = "High sigma = plot data doesn't fit the curve well",
       y = "Residual Standard Error (Sigma)")

# Look at the rate (r) between plots
ggplot(param_wide, aes(x = plotNumber, y = r, color = Group)) +
  geom_point() +
  geom_smooth(method = "loess", se = FALSE) +
  theme_minimal() +
  labs(title = "Between-Plot Variability: Senescence Rate (r)",
       y = "Max Rate (r)")

# Look at the inflection point (t0) between plots
ggplot(param_wide, aes(x = plotNumber, y = t0, color = Group)) +
  geom_point() +
  geom_smooth(method = "loess", se = FALSE) +
  theme_minimal() +
  labs(title = "Between-Plot Variability: Mid-point Timing (t0)",
       y = "GDD at 50% Senescence (t0)")

library(lme4)

# Does t0 (timing) vary more by Name or by Plot?
var_mod <- lmer(t0 ~ (1|germplasmName) + (1|Group), data = param_wide)
summary(var_mod)