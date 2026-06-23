saveRDS(big6All, "big6All.rds")
setwd("C:\\Users\\zacha\\Documents\\Masters\\Summer 25") 
saveRDS(big6AllLong, "big6AllLong.rds")
big6All <- readRDS('big6All.rds')
saveRDS(big6AllLong, "big6AllLong.rds")
big6AllLong <- readRDS("big6AllLong.rds")
saveRDS(big6CombinedLong, "big6CombinedLong.rds")
big6CombinedLong <- readRDS("big6CombinedLong.rds")
saveRDS(big6AllModGroupFA6,"big6AllModGroupFA6.rds")
big6AllModGroupFA6 <- readRDS("big6AllModGroupFA6.rds")
##Standardize the data first
my_traits <- c("grainArea", "grainLength", "grainMC", "spikeletFertility", 
               "testWeight", "ThousKW","grainWidth", "yield", "Lodging", "PM", "Height", "Awnedness", 
               "fiveDaysDryWeight", "matDryWeight", "tillerCnt", 
               "fiveDaysWetWeight", "matWetWeight", "spikeletCount", 
               "pMMC", "fiveDays", "areaUnderSenCurve", "gDDHeading", "headingSenDuration", 
               "FLS_at_maturity", "senOnset", 
               "maxSenRate", "normlaizedTimeToMaxRate", "harvestGDD", "GDD_40","headToSenOnset", "maxRateToTermination","GDD_at_maxRate","indvKW","onsetToMaxRate")
big6AllLong <- gather(data = big6All, 
                      key = "Trait", 
                      value = "measure", 
                      all_of(my_traits))
big6AllLong <- big6AllLong %>%
  group_by(Trait) %>% 
  mutate(measure_scaled = scale(measure)[,1]) %>%
  ungroup()
##Adding more Traits
big6All <- big6All %>%
  mutate(onsetToMaxRate = GDD_at_maxRate - senOnset,
         maxRateToTermination = senMetrics$GDD_FLS10 - GDD_at_maxRate)



## Prepare the variables for analysis
big6AllLong$Trait <- factor(big6AllLong$Trait)
big6AllLong$replicate <- factor(big6AllLong$replicate)
big6AllLong$plotNumber <- factor(big6AllLong$plotNumber)
big6AllLong$colNumber <- factor(big6AllLong$colNumber)
big6AllLong$rowNumber <- factor(big6AllLong$rowNumber)
big6AllLong$Group <- factor(big6AllLong$Group)
big6AllLong$germplasmName <- factor(big6AllLong$germplasmName)
big6AllLong$blockNumber <- factor(big6AllLong$blockNumber)
str(big6AllLong)
head(big6AllLong)

## order data for analysis
big6AllLong <- big6AllLong[order(big6AllLong$Trait, big6AllLong$plotNumber),]

## Examine data
names(big6All)
head(big6All)
tail(big6All)
summary(big6All)
str(big6All)

## Explore a numeric summary of each trait of interest
summary(big6All$grainArea)
summary(big6All$grainLength)
summary(big6All$grainMC)
summary(big6All$spikeletFertility)
summary(big6All$testWeight)
summary(big6All$ThousKW)
summary(big6All$indvKW)
summary(big6All$grainWidth)
summary(big6All$yield)
summary(big6All$Heading)
summary(big6All$Lodging)
summary(big6All$PM)
summary(big6All$Height)
summary(big6All$Awnedness)
summary(big6All$fiveDaysDryWeight)
summary(big6All$matDryWeight)
summary(big6All$tillerCnt)
summary(big6All$fiveDaysWetWeight)
summary(big6All$matWetWeight)
summary(big6All$spikeletCount)
summary(big6All$pMMC)
summary(big6All$fiveDays)
summary(big6All$fiveDaysDate)
summary(big6All$areaUnderSenCurve)
summary(big6All$gDDHeading)
summary(big6All$headingSenDuration)
summary(big6All$aucSenRate)
summary(big6All$FLS_at_maturity)
summary(big6All$senOnset)
summary(big6All$GDD_at_maxRate)
summary(big6All$maxSenRate)
summary(big6All$normlaizedTimeToMaxRate)
summary(big6All$harvestGDD)
summary(big6All$GDD_40)

##Traits of interest
## To make this conversion, we'll use the gather function from the tidyr package


##-------------------------------##
##       VISUALISE DATA
##-------------------------------##
## a key step before any multi-trait analysis is to visualise the data

##first, make a boxplot of the traits  at each time of assessment
ggplot(big6AllLong, aes(x = measure)) +
  geom_histogram(bins = 30, color = "black", fill = "grey70") +
  facet_wrap(~ Trait, scales = "free_x") +
  theme_bw() +
  xlab("Response variable") +
  ylab("Count")

##next, visualise the relationship between traits, by looking at the raw data
##revert to the wide format dataset for this
##Morhphological traits
pairs(~ grainWidth + grainArea + grainLength+grainWidth + ThousKW+ indvKW+ Awnedness, data = big6All)
##Senescence/Maturity Related traits
pairs(~ Heading + PM + pMMC + fiveDays + areaUnderSenCurve + gDDHeading + headingSenDuration + senOnset + GDD_at_maxRate, data = big6All)
##Yield Related Traits
pairs(~ spikeletFertility+ fiveDaysWetWeight+ matWetWeight+ tillerCnt + spikeletCount + pMMC, data = big6All)


##what about if just plot the raw means - does this show more of a relationship?
raw.means <- tapply(big6AllLong$measure, list(big6AllLong$germplasmName, big6AllLong$Trait), mean, na.rm = TRUE)
pairs(raw.means)


##-------------------------------##
##   INDIVIDUAL TRAIT ANALYSIS
##-------------------------------##

##When conducting a multi-trait analysis, it is common practice to first analyse each trait separately
##this provides an indication of what is happening at each trait, reveals potential outliers and enables you to get
##an understanding of potential treatment or structural effect

############
## Yiled
############
yieldFm <- asreml(fixed = measure ~ 1, #Fitting overall mean as you have no other fixed effects
                 random = ~ germplasmName + replicate + colNumber+ rowNumber, #Making selection decisions based on genotype
                 residual = ~ plotNumber, #Structural terms are rep col row as those were used in the exp design
                 data = big6AllLong,
                 subset = Trait == "yield")

yieldFm <- update(yieldFm)


##explore variance components and significance of fixed effects
summary(yieldFm)$varcomp
wald(yieldFm, ssType = "conditional", denDF = "algebraic")

##check residual assumptions
plot(yieldFm)

## plot standardised residuals
out.fm <- update(yieldFm, aom=TRUE)
plot(out.fm, res='stdCond')

## check to see if there are any outliers
## use out.fm above
outlier.df <- big6AllLong[big6AllLong$Trait == "yield", c('Trait','replicate', 'colNumber', 'rowNumber', 'germplasmName','measure')]
outlier.df$scres <- out.fm$aom$R[,2]
outliers <- outlier.df[!is.na(outlier.df$scres) & abs(outlier.df$scres) > 4,]
outliers


##Mulit-Trait Analysis


#############################################################################
#MODEL0: Baseline structure for multi-trait analysis
big6AllModBase <- asreml(measure_scaled ~ Trait,
                    random = ~ diag(Trait):germplasmName + at(Trait):replicate + #Heterogeneous genetic variance between traits
                      at(Trait):colNumber + at(Trait):rowNumber,
                    residual = ~ diag(Trait):plotNumber, #respecting heterogeneity between our traits
                    data = big6AllLong)

big6AllModBase <- update(big6AllModBase)

##explore variance components and significance of fixed effects
summary(big6AllModBase)$varcomp

wald(big6AllModBase, ssType = "conditional", denDF = "algebraic")

##check residual assumptions
plot(big6AllModBase)

## plot standardised residuals
out.fm <- update(big6AllModBase, aom=TRUE)
plot(out.fm, res='stdCond')

## check to see if there are any outliers
## use out.fm above
outlier.df <- cb22.long.df[, c('Trait','Replicate', 'Column', 'Row', 'Genotype','measure')]
outlier.df$scres <- out.fm$aom$R[,2]
outliers <- outlier.df[!is.na(outlier.df$scres) & abs(outlier.df$scres) > 4,]
outliers

#MODEL1: Include residual variance-covariance heterogeneity
##Focus on the modelling of heterogeneity of variance and covariance at the residual level FIRS
##Have to remove Heading, aucSenRate, and fiveDaysDate as they are too similar to other traits
big6AllMod1 <- asreml(measure_scaled ~ Trait,
                    random = ~ diag(Trait):germplasmName + at(Trait):replicate + 
                      at(Trait):colNumber + at(Trait):rowNumber,
                    residual = ~ dsum(~id(plotNumber) | Trait), #Always start at this level first, then go back and focus on treatment level
                    data = big6AllLong,
                    workspace = 1e9)


##Update model if it has not converged
big6AllMod1 <- update(big6AllMod1)

##explore variance components and significance of fixed effects
summary(big6AllMod1)$varcomp


wald(big6AllMod1, ssType = "conditional", denDF = "algebraic")


##check residual assumptions
plot(big6AllMod1)

## plot standardised residuals
out.fm <- update(big6AllMod1, aom=TRUE)
plot(out.fm, res='stdCond')

##Compare the models
lrt.asreml(big6AllModBase, big6AllMod1) ##keep looking

## Let's investigate the resulting residual variance matrix and covariance/correlation structure
## obtain the variance-covariance matrix
resid.vcov <- summary(big6AllMod1, vparameters=TRUE)$vparameters$`Trait:plotNumber`; resid.vcov
## convert from a variance-covariance to a correlation matrix
resid.cor <- cov2cor(resid.vcov$Trait); resid.cor
##visualise the outcome as a heatmap
diag(resid.cor) <- NA
atss <- seq(-1, 1, 0.1)
hh <- rev(rainbow(256, start = 0, end = 2/3))
nt <- length(unique(cb22.long.df$Trait))
levelplot(resid.cor[,rev(1:nt)],
          at=atss, col.regions=hh,
          ylab="Trait", xlab="Trait")



#MODEL2: Include genetic variance-covariance heterogeneity
##Only once the residual level modelling is finalised, consider the genetic level
##Pulling kinship from chapter 3 script
# Ensure G is a matrix and has proper names
G_mat <- as.matrix(G)

# Convergence Insurance: Force G to be positive definite
G_pd <- nearPD(G_mat, corr = FALSE)$mat
G_inv <- solve(G_pd) # asreml often performs better with the inverse
big6AllModFA4<- asreml(measure_scaled ~ Trait,
                    random = ~ fa(Trait,4):vm(germplasmName, G_pd) + at(Trait):replicate  + 
                      at(Trait):colNumber + at(Trait):rowNumber,
                    residual = ~ diag(Trait):plotNumber,
                    data = big6AllLong,
                    workspace = 1e9)

##Update model if it has not converged
i <- 1
while(!big6AllModFA4$converge & i <= 10) {
  cat("Update Cycle:", i, "\n")
  big6AllModFA<- update(big6AllModFA)
  i <- i + 1
}
saveRDS(big6AllModFA,"big6AllModFA.rds")
saveRDS(big6AllModFA2,"big6AllModFA2.rds")
saveRDS(big6AllModFA3,"big6AllModFA3.rds")
saveRDS(big6AllModFA4,"big6AllModFA4.rds")
saveRDS(big6AllModFA5,"big6AllModFA5.rds")
saveRDS(big6AllModFA6,"big6AllModFA6.rds")
saveRDS(big6AllModFA7,"big6AllModFA7.rds")
saveRDS(big6AllModFA8,"big6AllModFA8.rds")
saveRDS(big6AllModFA9,"big6AllModFA9.rds")
saveRDS(big6AllModFA10,"big6AllModFA10.rds")
saveRDS(big6AllModFA11,"big6AllModFA11.rds")
saveRDS(big6AllModFA12,"big6AllModFA12.rds")
big6AllModFA <-readRDS("big6AllModFA.rds")
big6AllModFA2 <-readRDS("big6AllModFA2.rds")
big6AllModFA3 <-readRDS("big6AllModFA3.rds")
big6AllModFA4 <-readRDS("big6AllModFA4.rds")
big6AllModFA5 <-readRDS("big6AllModFA5.rds")
big6AllModFA6 <-readRDS("big6AllModFA6.rds")
big6AllModFA7 <-readRDS("big6AllModFA7.rds")
big6AllModFA8 <-readRDS("big6AllModFA8.rds")
big6AllModFA9 <-readRDS("big6AllModFA9.rds")
big6AllModFA10 <-readRDS("big6AllModFA10.rds")
big6AllModFA11 <-readRDS("big6AllModFA11.rds")
big6AllModFA12 <-readRDS("big6AllModFA12.rds")
wald(big6AllModFA5, ssType = "conditional", denDF = "algebraic")


calculate_fa_variance(big6AllModFA,1)

##Determining the model to use 
library(dplyr)

calculate_fa_variance <- function(model, n_factors = 5) {
  
  # Extract the variance components table
  vc <- summary(model)$varcomp
  # Create a dynamic regex string based on the number of factors (e.g., "!fa[1-5]$")
  fa_regex <- paste0("!fa[1-", n_factors, "]$")
  # ==========================================
  # 1. OVERALL VARIANCE EXPLAINED
  # ==========================================
  # Isolate the loadings (Lambda) for the specified number of factors
  loadings <- vc[grep(fa_regex, rownames(vc)), "component"] 
  # Isolate the specific variances (Psi)
  specific_vars <- vc[grep("!var$", rownames(vc)), "component"]
  # Calculate Total Genetic Variance
  factor_variance <- sum(loadings^2, na.rm = TRUE)
  total_variance <- factor_variance + sum(specific_vars, na.rm = TRUE)
  # Calculate Percentage
  percent_explained <- (factor_variance / total_variance) * 100
  # Print the overall summary
  cat("\n======================================================\n")
  cat(sprintf("Your %d factors explain %.2f%% of the total genetic variance.\n", 
              n_factors, percent_explained))
  cat("======================================================\n\n")
  # ==========================================
  # 2. TRAIT-LEVEL VARIANCE EXPLAINED
  # ==========================================
  # Extract the Loadings and calculate Shared Variance (Communality) per trait
  loading_rows <- vc[grep(fa_regex, rownames(vc)), , drop = FALSE]
  
  loadings_df <- data.frame(
    Trait = gsub(".*!(.*)!fa.*", "\\1", rownames(loading_rows)),
    Loading = loading_rows$component
  )
  communality_df <- loadings_df %>%
    group_by(Trait) %>%
    summarize(Shared_Variance = sum(Loading^2, na.rm = TRUE), .groups = "drop")
  # Extract the Unique Variances (!var) per trait
  specific_rows <- vc[grep("!var$", rownames(vc)), , drop = FALSE]
  
  specific_df <- data.frame(
    Trait = gsub(".*!(.*)!var$", "\\1", rownames(specific_rows)),
    Specific_Variance = specific_rows$component
  )
  # Merge and calculate final percentages
  variance_explained_df <- left_join(communality_df, specific_df, by = "Trait") %>%
    mutate(
      Total_Genetic_Variance = Shared_Variance + Specific_Variance,
      Percent_Explained = (Shared_Variance / Total_Genetic_Variance) * 100
    ) %>%
    arrange(desc(Percent_Explained)) # Sort from highest to lowest
  # Return both pieces of data so they can be saved to variables
  return(list(
    Overall_Percent = percent_explained,
    Trait_Table = variance_explained_df
  ))
}


##check residual assumptions
plot(big6AllModFA5)

## plot standardised residuals
out.fm <- update(big6AllModFA5, aom=TRUE)
plot(out.fm, res='stdCond')
##explore variance components and significance of fixed effects
summary(big6AllModFA5)$varcomp

##Compare FA models
lrt.asreml(big6AllModFA11, big6AllModFA12) 


##Look at loadings
loadings <- big6AllModFA5$vparameters[grep("!fa", names(big6AllModFA5$vparameters))]

# Turn them into a matrix (31 traits x 7 factors)
loading_matrix <- matrix(loadings, nrow = 31, byrow = FALSE)
rownames(loading_matrix) <- levels(big6AllLong$Trait)
colnames(loading_matrix) <- paste0("FA", 1:5)

print(round(loading_matrix, 3))

##See what percentage of variance is exolained
# Extract the loadings for your current model (replace with your model name)
L <- matrix(big6AllModFA5$vparameters[grep("!fa", names(big6AllModFA5$vparameters))], 
            nrow = 31)

# Calculate the 'variance' contributed by each factor
factor_vars <- colSums(L^2)
total_var <- sum(factor_vars)
percent_explained <- (factor_vars / total_var) * 100

print(round(percent_explained, 2))


  ##Compare the models AIC and BIC to see which one is better. If both go down then the model is better
# Function to calculate AIC and BIC for ASReml models
calc_IC <- function(model){
  # Get the Log-Likelihood
  logL <- summary(model)$loglik
  
  # Count the number of variance parameters estimated
  # (We count the rows in varcomp)
  k <- length(model$vparameters)
  
  # Get sample size (residual degrees of freedom + fixed effects DF is a safe proxy for n)
  # Or simply use the number of rows in your data if simpler
  n <- summary(model)$nedf + length(model$coefficients$fixed)
  
  # Calculate metrics
  aic_val <- -2 * logL + 2 * k
  bic_val <- -2 * logL + k * log(n)
  
  return(c(LogLik = logL, Params = k, AIC = aic_val, BIC = bic_val))
}

# ---------------------------------------------------------
# COMPARE YOUR MODELS
# (Replace with your actual model object names)
# ---------------------------------------------------------

# Create a table comparing them
comparison <- rbind(

  FA5  = calc_IC(big6AllModGroupFA5),
  FA6  = calc_IC(big6AllModGroupFA6)
 # assuming you have this saved
)
comparison <- rbind(
  FA5  = calc_IC(big6AllModGroupFA5),
  FA6  = calc_IC(big6AllModGroupFA6)  # assuming you have this saved
)

# Print the table rounded to 2 decimal places
print(round(comparison, 2))

##See correlation matrix
library(corrplot)
# 1. Define the model object (Ensure this matches your saved FA9 model name)
final_model <- big6AllModFA5

# 2. Extract the estimated parameters
params <- final_model$vparameters

# 3. Separate Loadings (Lambda) and Specific Variances (Psi)
#    We look for parameters containing "!fa" (loadings) and "!var" (specific)
loadings_idx <- grep("!fa", names(params))
psi_idx      <- grep("!var", names(params))

# 4. Construct the Loading Matrix (Lambda)
#    - 31 traits x 5 factors
n_traits <- 31
n_factors <- 5
Lambda <- matrix(params[loadings_idx], nrow = n_traits, ncol = n_factors, byrow = FALSE)

# 5. Construct the Specific Variance Matrix (Psi)
#    - Diagonal matrix of the specific variances
Psi <- diag(params[psi_idx])

# 6. Calculate the Full Genetic Covariance Matrix (G)
#    Formula: G = Lambda * Lambda' + Psi
G_matrix <- (Lambda %*% t(Lambda)) + Psi

# 7. Convert Covariance to Correlation
#    - This scales everything between -1 and +1
Gen_Cor_Matrix <- cov2cor(G_matrix)

raw_names <- names(params)[psi_idx]

# 2. Strip out all the ASReml modeling syntax
clean_names <- raw_names
clean_names <- gsub("germplasmName", "", clean_names)     # Remove genotype factor name
clean_names <- gsub("trait", "", clean_names, ignore.case = TRUE) # Remove "trait" or "Trait"
clean_names <- gsub("!var", "", clean_names)              # Remove variance tag
clean_names <- gsub(":", "", clean_names)                 # Remove colons
clean_names <- gsub("^_|_$", "", clean_names)             # Remove leading/trailing underscores
clean_names <- gsub("fa(, 5)vm(, G_pd)!", "", clean_names, fixed = TRUE)

# 3. Strip out the database junk (removes ".COMP." followed by any numbers)
clean_names <- gsub("\\.COMP\\.[0-9]+", "", clean_names)

# 4. (Optional) Clean up trailing dots if they exist from the database names
clean_names <- gsub("\\.$", "", clean_names)

# 5. Finally, attach these clean, perfectly-sized names to your matrix!
rownames(Gen_Cor_Matrix) <- clean_names
colnames(Gen_Cor_Matrix) <- clean_names
# ---------------------------------------------------------
# VISUALIZE: The Heatmap
# ---------------------------------------------------------

# Set up a nice color palette (Red = Negative, Blue = Positive)
col_palette <- colorRampPalette(c("#4477AA","#77AADD", "#FFFFFF","#EE9988" ,"#BB4444" ))

# Plot
corrplot(Gen_Cor_Matrix, 
         method = "color",       # Use colored squares
         col = col_palette(200), # Apply color palette
         type = "upper",         # Show only upper triangle (cleaner)
         order = "hclust",       # Cluster similar traits together!
         addCoef.col = NULL,     # Turn this to "black" if you want numbers (messy for 31 traits)
         tl.col = "black",       # Text label color
         tl.srt = 90,            # Rotate text labels
         diag = FALSE,           # Hide the diagonal (which is always 1)
         title = "Genetic Correlation Matrix (Group Not included)",
         mar = c(0,0,2,0))       # Fix margins for title

##Pulling out significant interactionnos
full_matrix <- Gen_Cor_Matrix

# 2. FILTER: Remove traits that have NO strong correlations
#    (If a trait's strongest correlation is 0.1, we don't want it in the graph at all)
max_cor_per_trait <- apply(abs(full_matrix), 1, function(x) max(x[x < 1])) # Ignore diagonal 1s
relevant_traits <- max_cor_per_trait >= 0.4
filtered_matrix <- full_matrix[relevant_traits, relevant_traits]

# 3. CREATE A MASK (The "P-value" Trick)
#    We create a fake p-value matrix.
#    - If correlation is STRONG (>= 0.4), set p = 0 (Significant)
#    - If correlation is WEAK (< 0.4), set p = 1 (Insignificant)
mask_matrix <- map_mat <- filtered_matrix
mask_matrix[] <- 1  # Default to 1 (insignificant)
mask_matrix[abs(filtered_matrix) >= 0.4] <- 0 # Mark strong ones as 0 (significant)

# 4. PLOT
#    We pass the numeric 'filtered_matrix' so hclust works.
#    We pass 'mask_matrix' to p.mat so corrplot knows which squares to hide.
corrplot(filtered_matrix,
         method = "color",
         type = "upper",
         order = "hclust",        # Clustering works now because matrix has no NAs
         hclust.method = "ward.D2",
         
         # --- The Magic Filtering ---
         p.mat = mask_matrix,     # Tell it which squares are "significant"
         sig.level = 0.05,        # Threshold (0 is < 0.05, so strong ones show)
         insig = "blank",         # weak ones (1 > 0.05) become BLANK
         
         # --- Aesthetics ---
         diag = FALSE,            # Hide diagonal
         addgrid.col = "grey90",
         tl.col = "black",
         tl.srt = 45,
         tl.cex = 0.8,
         col = colorRampPalette(c("blue", "white", "red"))(200),
         title = "Strong Interactions Only (|r| > 0.4)",
         mar = c(0,0,2,0)
)

##Just yield
plot_data <- as.data.frame(Gen_Cor_Matrix) %>%
  rownames_to_column(var = "Trait") %>%
  select(Trait, Correlation = yield) %>%  # Select just Yield
  filter(Trait != "yield") %>%            # Remove self
  mutate(
    # Create a "Type" column for coloring
    Direction = ifelse(Correlation > 0, "Positive", "Negative"),
    # Sort the Traits by Correlation strength for the plot
    Trait = factor(Trait, levels = Trait[order(Correlation)])
  )

# 2. Plot
ggplot(plot_data, aes(x = Correlation, y = Trait, color = Direction)) +
  geom_segment(aes(x = 0, xend = Correlation, y = Trait, yend = Trait), color = "grey") +
  geom_point(size = 4) + # The "Lollipop" head
  scale_color_manual(values = c("Negative" = "Blue", "Positive" = "Red")) +
  geom_vline(xintercept = 0, linetype = "dashed") + # Zero line
  theme_minimal() +
  labs(title = "Yield Drivers Group not Fixed",
       x = "Correlation with Yield",
       y = "") +
  theme(legend.position = "bottom")
##Other traits of interest
# 1. DEFINE TARGETS
#    Make sure these match your column names exactly (including typos if any!)
#    I used the spelling from your provided code earlier ("normlaized...")
targets <- c("normlaizedTimeToMaxRate", "gDDHeading", "harvestGDD", "senOnset", "GDD_40")

# 2. EXTRACT DATA
#    Get all rows, but ONLY these 5 columns
target_matrix <- Gen_Cor_Matrix[, targets, drop = FALSE]

# 3. FILTER (The "Remove Weak" Step)
#    We only want to see rows (other traits) that actually correlate with these targets.
#    If a row has NO correlation > 0.4 with any of these 5, we delete it.
strong_rows <- apply(abs(target_matrix), 1, max) >= 0.4
filtered_matrix <- target_matrix[strong_rows, ]

# 4. SORTING (Optional but recommended)
#    It's nice to sort the rows based on the first target (e.g., gDDHeading)
#    so the graph looks organized (Positive -> Negative)
filtered_matrix <- filtered_matrix[order(filtered_matrix[, "gDDHeading"], decreasing = TRUE), ]

# 5. PLOT
corrplot(filtered_matrix,
         method = "color",        # Colored squares
         is.corr = FALSE,         # Tell R this isn't a square correlation matrix
         
         # --- Layout ---
         cl.pos = "r",            # Legend on right
         cl.ratio = 0.2,          # Legend width
         
         # --- Text ---
         tl.col = "black",        # Black text
         tl.srt = 45,             # Rotate column labels
         tl.cex = 0.8,            # Text size
         
         # --- Colors ---
         col = colorRampPalette(c("blue", "white", "red"))(200),
         
         # --- Title ---
         title = "Correlations with Phenology & Senescence Traits",
         mar = c(0,0,2,0)         # Margins for title
)

##Making BLUPS
# 1. Generate Predictions
#    Note: This might take a minute or two for 31 traits!
#    We use 'classify' to tell ASReml we want values for every Trait x Genotype combo
all_blups <- predict(big6AllModFA5, classify = "Trait:germplasmName", pworkspace = "4gb")

# 2. Extract the actual table of values
blup_data <- all_blups$pvals

# 3. Inspect the first few rows to ensure it worked
head(blup_data)

# 1. Keep only the columns we need: Trait, germplasmName, and predicted.value
clean_blups <- blup_data[, c("Trait", "germplasmName", "predicted.value")]

# 2. Pivot the data to Wide format
#    Rows = Genotypes
#    Columns = Traits
setDT(clean_blups)
wide_blups <- dcast(clean_blups, germplasmName ~ Trait, value.var = "predicted.value")

# 3. View the top of your ranking table
head(wide_blups)

# 4. Save to CSV for your report
write.csv(wide_blups, "Final_FA5_Genotype_Rankings.csv", row.names = FALSE)


##Calculate reliability
# 1. Get the Genetic Variance for each trait from your G-Matrix
#    (We calculated 'gen.vcov' in the previous step. 
#     If you lost it, checking the diagonal is the key.)
genetic_variances <- diag(G_matrix)

# 2. Get the Standard Errors (SE) from your predictions
#    The 'all_blups$pvals' table has a column called "std.error"
predictions <- all_blups$pvals

# 3. Calculate Reliability per Trait
#    We group by Trait, take the average PEV (SE^2), and compare to Gen Var
reliabilities <- predictions %>%
  group_by(Trait) %>%
  summarise(
    Avg_SE = mean(std.error, na.rm = TRUE),
    PEV = mean(std.error^2, na.rm = TRUE)
  ) %>%
  mutate(
    # Match the genetic variance to the correct trait name
    Gen_Var = genetic_variances[as.character(Trait)],
    
    # The Formula
    Reliability = 1 - (PEV / Gen_Var)
  )

# 4. View the results (Sorted by lowest reliability to highest)
#    Look for any traits < 0.20 - these are "danger" traits.
print(as.data.frame(reliabilities))

write.csv(reliabilities, "Trait_Reliabilities.csv", row.names = FALSE)

##Run PC on covariate matrix for plotting of traits
library(factoextra)
res.pca <- princomp(covmat = Gen_Cor_Matrix)

# 2. View the Scree Plot (How much variance is explained by PC1, PC2, etc?)
fviz_eig(res.pca, addlabels = TRUE, ylim = c(0, 50))
fviz_pca_var(res.pca,
             col.var = "contrib", # Color by how much they contribute to the PC
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE,        # Avoid text overlapping
             title = "PCA of Genetic Correlations (Trait Clusters)"
)

##Other option
# Calculate distance based on correlation
# (1 - correlation) converts correlation to a "distance"
dist_matrix <- as.dist(1 - Gen_Cor_Matrix)

# Run Hierarchical Clustering
hc <- hclust(dist_matrix, method = "ward.D2")

# Plot the Dendrogram
plot(hc, main = "Trait Clustering Dendrogram", xlab = "Trait", sub = "")
rect.hclust(hc, k = 4, border = "red")

##scater plot 
fviz_pca_var(res.pca,
             geom = c("point", "text"), # Show points and labels
             col.var = "contrib",       # Color points by importance
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE,              # Avoid text overlapping
             title = "Trait Clustering Scatterplot"
)

##Add in yield/maturity/heading from other trials in same year
neogaBig6 <- read.csv("C:\\Users\\zacha\\Documents\\Masters\\Chapter 3\\Big6_Neo_25_phenotypes.csv")
fraBig6 <- read.csv("C:\\Users\\zacha\\Documents\\Masters\\Chapter 3\\Big6_Fra_25_phenotypes.csv")
freBig6 <-read.csv("C:\\Users\\zacha\\Documents\\Masters\\Chapter 3\\Big6_Fre_25_phenotypes.csv")
ithBig6 <- read.csv("C:\\Users\\zacha\\Documents\\Masters\\Chapter 3\\Big6_Ith_25_phenotypes.csv")
lafBig6 <- read.csv("C:\\Users\\zacha\\Documents\\Masters\\Chapter 3\\Big6_Laf_25_phenotypes.csv")
msnBig6 <- read.csv("C:\\Users\\zacha\\Documents\\Masters\\Chapter 3\\Big6_Msn_25_phenotypes.csv")
prnBig6 <- read.csv("C:\\Users\\zacha\\Documents\\Masters\\Chapter 3\\Big6_Prn_25_phenotypes.csv")
wooBig6 <- read.csv("C:\\Users\\zacha\\Documents\\Masters\\Chapter 3\\Big6_Woo_25_phenotypes.csv")
##No yield data from ithaca
neogaBig6 <- neogaBig6 %>%
  rename(yield = Grain.yield...kg.ha.CO_321.0001218) %>%
  select(yield, studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber) %>%
  mutate(across(c(studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber), as.factor))

fraBig6 <- fraBig6 %>%
  rename(yield = Grain.yield...kg.ha.CO_321.0001218) %>%
  select(yield, studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber) %>%
  mutate(across(c(studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber), as.factor))

freBig6 <- freBig6 %>%
  rename(yield = Grain.yield...kg.ha.CO_321.0001218) %>%
  select(yield, studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber) %>%
  mutate(across(c(studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber), as.factor))

lafBig6 <- lafBig6 %>%
  rename(yield = Grain.yield...kg.ha.CO_321.0001218) %>%
  select(yield, studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber) %>%
  mutate(across(c(studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber), as.factor))

msnBig6 <- msnBig6 %>%
  rename(yield = Grain.yield...kg.ha.CO_321.0001218) %>%
  select(yield, studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber) %>%
  mutate(across(c(studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber), as.factor))

prnBig6 <- prnBig6 %>%
  rename(yield = Grain.yield...kg.ha.CO_321.0001218) %>%
  select(yield, studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber) %>%
  mutate(across(c(studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber), as.factor))

wooBig6 <- wooBig6 %>%
  rename(yield = Grain.yield...kg.ha.CO_321.0001218) %>%
  select(yield, studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber) %>%
  mutate(across(c(studyName, germplasmName, rowNumber, colNumber, blockNumber, replicate, plotNumber), as.factor))


big6Combined <- bind_rows(
  big6All %>% mutate(source = "Big6"),
  neogaBig6   %>% mutate(source = "Neoga"),
  fraBig6 %>% mutate(source = "Frankenmuth"),
  freBig6 %>% mutate(source = "Fremont"),
  lafBig6 %>% mutate(source = "Lafayette"),
  msnBig6 %>% mutate(source = "Mason"),
  prnBig6 %>% mutate(source = "Princeton"),
  wooBig6 %>% mutate(source = "Wooster")
)

big6CombinedLong <- big6Combined %>%
  mutate(
    Env = case_when(
      grepl("Urb", studyName) ~ "Urb",
      grepl("Neo", studyName) ~ "Neo",
      grepl("^Big6_Fre_25", studyName) ~ "Fre",
      grepl("Big6_Fra_25", studyName) ~ "Fra",
      grepl("Laf", studyName) ~ "Laf",
      grepl("Msn", studyName) ~ "Msn",
      grepl("Prn", studyName) ~ "Prn",
      grepl("Woo", studyName) ~ "Woo" ))%>%
  pivot_longer(cols = all_of(my_traits),
               names_to = "Trait",
               values_to = "Value") %>%
  group_by(Trait) %>% 
  mutate(valueScaled = scale(Value)[,1]) %>%
  ungroup()
big6CombinedLong <- big6CombinedLong%>%
  mutate(TrtEnv = paste(Trait, Env, sep = ""))%>%
  filter(!is.na(valueScaled))
  big6CombinedLong <- big6CombinedLong%>%
    arrange(TrtEnv)

G_mat <- as.matrix(G)

# Convergence Insurance: Force G to be positive definite
G_pd <- nearPD(G_mat, corr = FALSE)$mat
G_inv <- solve(G_pd) # asreml often performs better with the inverse

## Prepare the variables for analysis
big6AllLong$Trait <- factor(big6AllLong$Trait)
big6AllLong$replicate <- factor(big6AllLong$replicate)
big6AllLong$plotNumber <- factor(big6AllLong$plotNumber)
big6AllLong$colNumber <- factor(big6AllLong$colNumber)
big6AllLong$rowNumber <- factor(big6AllLong$rowNumber)
big6AllLong$germplasmName <- factor(big6AllLong$germplasmName)
big6AllLong$TrtEnv <- factor(big6AllLong$TrtEnv)

big6CombinedLong <- big6CombinedLong %>%
  droplevels() %>%
  arrange(TrtEnv)
big6AllModFA5Combined<- asreml(valueScaled ~ TrtEnv,
                       random = ~ fa(TrtEnv,5):vm(germplasmName, G_pd) + at(TrtEnv):replicate  + 
                         at(TrtEnv):colNumber + at(TrtEnv):rowNumber,
                       residual = ~ dsum(~units|TrtEnv),
                       data = big6CombinedLong,
                       workspace = 1e9)

##Update model if it has not converged
i <- 1
while(!big6AllModFA5Combined$converge & i <= 10) {
  cat("Update Cycle:", i, "\n")
  big6AllModFA5Combined<- update(big6AllModFA5Combined)
  i <- i + 1
}

wald(big6AllModFA5Combined)

saveRDS(big6AllModFA5Combined,"big6AllModFA5Combined.rds")
big6AllModFA5Combined <- readRDS("big6AllModFA5Combined.rds")
##See correlation matrix
library(corrplot)

final_modelCombined <- big6AllModFA5Combined

# 2. Extract the estimated parameters
params <- final_modelCombined$vparameters

# 3. Separate Loadings (Lambda) and Specific Variances (Psi)
#    We look for parameters containing "!fa" (loadings) and "!var" (specific)
loadings_idx <- grep("!fa", names(params))
psi_idx      <- grep("!var", names(params))

# 4. Construct the Loading Matrix (Lambda)
#    - 31 traits x 5 factors
n_traits <- 38
n_factors <- 5
Lambda <- matrix(params[loadings_idx], nrow = n_traits, ncol = n_factors, byrow = FALSE)

# 5. Construct the Specific Variance Matrix (Psi)
#    - Diagonal matrix of the specific variances
Psi <- diag(params[psi_idx])

# 6. Calculate the Full Genetic Covariance Matrix (G)
#    Formula: G = Lambda * Lambda' + Psi
G_matrix <- (Lambda %*% t(Lambda)) + Psi

# 7. Convert Covariance to Correlation
#    - This scales everything between -1 and +1
Gen_Cor_Matrix <- cov2cor(G_matrix)

# 8. Add Trait Names (Optional but recommended)
#    Replace 'levels(big6AllLong$Trait)' with your actual trait names if different
rownames(Gen_Cor_Matrix) <- levels(big6CombinedLong$TrtEnv)
colnames(Gen_Cor_Matrix) <- levels(big6CombinedLong$TrtEnv)

# ---------------------------------------------------------
# VISUALIZE: The Heatmap
# ---------------------------------------------------------

# Set up a nice color palette (Red = Negative, Blue = Positive)
col_palette <- colorRampPalette(c("#4477AA","#77AADD", "#FFFFFF","#EE9988" ,"#BB4444" ))

# Plot
corrplot(Gen_Cor_Matrix, 
         method = "color",       # Use colored squares
         col = col_palette(200), # Apply color palette
         type = "upper",         # Show only upper triangle (cleaner)
         order = "hclust",       # Cluster similar traits together!
         addCoef.col = NULL,     # Turn this to "black" if you want numbers (messy for 31 traits)
         tl.col = "black",       # Text label color
         tl.srt = 90,            # Rotate text labels
         diag = FALSE,           # Hide the diagonal (which is always 1)
         title = "Genetic Correlation Matrix with Other Sites",
         mar = c(0,0,2,0))       # Fix margins for title


##Look at Differences based on group
##This code will remove correlations due to program germplasm and what is left are the traits themselves
G_mat <- as.matrix(G)

# Convergence Insurance: Force G to be positive definite
G_pd <- nearPD(G_mat, corr = FALSE)$mat
G_inv <- solve(G_pd) # asreml often performs better with the inverse
big6AllLong$blockNumber <- factor(big6AllLong$blockNumber)
big6AllLong$Group <- factor(big6AllLong$Group)
big6AllLong <- big6AllLong %>%
  arrange(Trait, colNumber, rowNumber)
big6AllModGroupFA5<- asreml(measure_scaled ~ Trait+ Group + Trait:Group,
                       random = ~ fa(Trait,5):vm(germplasmName, G_pd) + at(Trait):replicate  + 
                         at(Trait):colNumber + at(Trait):rowNumber, ##Getting random effect for each trait at the plot level
                       residual = ~ dsum(~ar1(colNumber):ar1(rowNumber)|Trait), ##allows plot to share error variances by spatial stuff and for there to be error covariances
                       data = big6AllLong,
                       workspace = 1e9)

##Update model if it has not converged
i <- 1
while(!big6AllModGroupFA5$converge & i <= 10) {
  cat("Update Cycle:", i, "\n")
  big6AllModGroupFA5<- update(big6AllModGroupFA5)
  i <- i + 1}

big6AllMod_FA1 <- update(
  big6AllModGroupFA5, 
  residual = ~ fa(Trait, 1):ar1(colNumber):ar1(rowNumber)
)
##Playing around
big6AllLong <- big6AllLong %>% 
  arrange(Trait, colNumber, rowNumber)

# 2. Step up to Unstructured
big6AllMod_US <- update(
  big6AllModGroupFA5, 
  residual = ~ us(Trait):ar1(colNumber):ar1(rowNumber)
)


g <-calculate_fa_variance(big6AllModGroupFA4,4)
print(n=50,g$Trait_Table)
saveRDS(big6AllModGroupFA4,"big6AllModGroupFA4.rds")
big6AllModGroupFA4 <- readRDS("big6AllModGroupFA4.rds")

saveRDS(big6AllModGroupFA6,"big6AllModGroupFA6.rds")
big6AllModGroupFA6 <- readRDS("big6AllModGroupFA6.rds")

saveRDS(big6AllModGroupFA7,"big6AllModGroupFA7.rds")
big6AllModGroupFA7 <- readRDS("big6AllModGroupFA7.rds")


saveRDS(big6AllModGroupFA5,"big6AllModGroupFA5.rds")
big6AllModGroupFA5 <- readRDS("big6AllModGroupFA5.rds")
  # fixed = Trait + Group + Trait:Group
  wald(big6AllModGroupFA5)
  
  calculate_fa_variance <- function(model, n_factors = 5) {
    
    # Extract the variance components table
    vc <- summary(model)$varcomp
    # Create a dynamic regex string based on the number of factors (e.g., "!fa[1-5]$")
    fa_regex <- paste0("!fa[1-", n_factors, "]$")
    
    # Isolate the loading rows and specific variance rows
    loading_rows <- vc[grep(fa_regex, rownames(vc)), , drop = FALSE]
    specific_rows <- vc[grep("!var$", rownames(vc)), , drop = FALSE]
    
    # ==========================================
    # 1. OVERALL VARIANCE EXPLAINED
    # ==========================================
    # Calculate Total Genetic Variance
    factor_variance <- sum(loading_rows$component^2, na.rm = TRUE)
    total_variance <- factor_variance + sum(specific_rows$component, na.rm = TRUE)
    
    # Calculate Percentage
    percent_explained <- (factor_variance / total_variance) * 100
    
    # Print the overall summary
    cat("\n======================================================\n")
    cat(sprintf("Your %d factors explain %.2f%% of the total genetic variance.\n", 
                n_factors, percent_explained))
    cat("======================================================\n\n")
    
    # Create a master dataframe of loadings with both Trait and Factor columns
    loadings_df <- data.frame(
      Trait = gsub(".*!(.*)!fa.*", "\\1", rownames(loading_rows)),
      Factor = as.numeric(gsub(".*!fa([0-9]+)$", "\\1", rownames(loading_rows))), # Extract factor number
      Loading = loading_rows$component
    )
    
    # ==========================================
    # 2. FACTOR-LEVEL VARIANCE EXPLAINED (NEW)
    # ==========================================
    factor_df <- loadings_df %>%
      group_by(Factor) %>%
      summarize(Factor_Variance = sum(Loading^2, na.rm = TRUE), .groups = "drop") %>%
      mutate(Percent_of_Total = (Factor_Variance / total_variance) * 100) %>%
      arrange(Factor)
    
    cat("--- Variance Explained by Each Factor ---\n")
    print(factor_df)
    cat("\n")
    
    # ==========================================
    # 3. TRAIT-LEVEL VARIANCE EXPLAINED
    # ==========================================
    # Calculate Shared Variance (Communality) per trait
    communality_df <- loadings_df %>%
      group_by(Trait) %>%
      summarize(Shared_Variance = sum(Loading^2, na.rm = TRUE), .groups = "drop")
    
    # Extract the Unique Variances (!var) per trait
    specific_df <- data.frame(
      Trait = gsub(".*!(.*)!var$", "\\1", rownames(specific_rows)),
      Specific_Variance = specific_rows$component
    )
    
    # Merge and calculate final percentages
    variance_explained_df <- left_join(communality_df, specific_df, by = "Trait") %>%
      mutate(
        Total_Genetic_Variance = Shared_Variance + Specific_Variance,
        Percent_Explained = (Shared_Variance / Total_Genetic_Variance) * 100
      ) %>%
      arrange(desc(Percent_Explained)) # Sort from highest to lowest
    
    # Return all pieces of data so they can be saved to variables
    return(list(
      Overall_Percent = percent_explained,
      Factor_Table = factor_df,
      Trait_Table = variance_explained_df
    ))
  }
  
  library(corrplot)
  # 1. Define the model object (Ensure this matches your saved FA9 model name)
  final_modelGroup <- big6AllModGroupFA5
  
  # 2. Extract the estimated parameters
  params <- final_modelGroup$vparameters
  
  # 3. Separate Loadings (Lambda) and Specific Variances (Psi)
  #    We look for parameters containing "!fa" (loadings) and "!var" (specific)
  loadings_idx <- grep("!fa", names(params))
  psi_idx      <- grep("!var", names(params))
  
  # 4. Construct the Loading Matrix (Lambda)
  #    - 31 traits x 5 factors
  n_traits <- 31
  n_factors <- 5
  Lambda <- matrix(params[loadings_idx], nrow = n_traits, ncol = n_factors, byrow = FALSE)
  
  # 5. Construct the Specific Variance Matrix (Psi)
  #    - Diagonal matrix of the specific variances
  Psi <- diag(params[psi_idx])
  
  # 6. Calculate the Full Genetic Covariance Matrix (G)
  #    Formula: G = Lambda * Lambda' + Psi
  G_matrix <- (Lambda %*% t(Lambda)) + Psi
  
  # 7. Convert Covariance to Correlation
  #    - This scales everything between -1 and +1
  Gen_Cor_Matrix <- cov2cor(G_matrix)
  
  # 8. Add Trait Names (Optional but recommended)
  #    Replace 'levels(big6AllLong$Trait)' with your actual trait names if different
  rownames(Gen_Cor_Matrix) <- levels(big6AllLong$Trait)
  colnames(Gen_Cor_Matrix) <- levels(big6AllLong$Trait)
  
  # ---------------------------------------------------------
  # VISUALIZE: The Heatmap
  # ---------------------------------------------------------
  
  # Set up a nice color palette (Red = Negative, Blue = Positive)
  col_palette <- colorRampPalette(c("#4477AA","#77AADD", "#FFFFFF","#EE9988" ,"#BB4444" ))
  
  # Plot
corrplot(Gen_Cor_Matrix, 
           method = "color",       # Use colored squares
           col = col_palette(200), # Apply color palette
           type = "upper",         # Show only upper triangle (cleaner)
           order = "hclust",       # Cluster similar traits together!
           addCoef.col = NULL,     # Turn this to "black" if you want numbers (messy for 31 traits)
           tl.col = "black",       # Text label color
           tl.srt = 90,            # Rotate text labels
           diag = FALSE,           # Hide the diagonal (which is always 1)
           title = "Genetic Correlation Matrix Group as Fixed Effect",
           mar = c(0,0,2,0))       # Fix margins for title
  
  ##Look at how the groups change over traits
 # 1. Generate the predicted means from your ASReml model
plot_data <- as.data.frame(Gen_Cor_Matrix) %>%
  rownames_to_column(var = "Trait") %>%
  select(Trait, Correlation = yield) %>%  # Select just Yield
  filter(Trait != "yield") %>%            # Remove self
  mutate(
    # Create a "Type" column for coloring
    Direction = ifelse(Correlation > 0, "Positive", "Negative"),
    # Sort the Traits by Correlation strength for the plot
    Trait = factor(Trait, levels = Trait[order(Correlation)])
  )

# 2. Plot
ggplot(plot_data, aes(x = Correlation, y = Trait, color = Direction)) +
  geom_segment(aes(x = 0, xend = Correlation, y = Trait, yend = Trait), color = "grey") +
  geom_point(size = 4) + # The "Lollipop" head
  scale_color_manual(values = c("Negative" = "Blue", "Positive" = "Red")) +
  geom_vline(xintercept = 0, linetype = "dashed") + # Zero line
  theme_minimal() +
  labs(title = "Yield Drivers Group Fixed",
       x = "Correlation with Yield",
       y = "") +
  theme(legend.position = "bottom")
  ##Look at how the traits between groups compare to each other
  ##Like the among environments done above
  
  ##Add in Environment and TraitxEnvironment Column

  big6GroupLong <- big6AllLong%>%
    mutate(TrtGrp = paste(Trait, Group, sep = ""))%>%
    filter(!is.na(measure_scaled))
  big6GroupLong <- big6GroupLong%>%
    arrange(TrtGrp)
  
  G_mat <- as.matrix(G)
  
  # Convergence Insurance: Force G to be positive definite
  G_pd <- nearPD(G_mat, corr = FALSE)$mat
  G_inv <- solve(G_pd) # asreml often performs better with the inverse
  
  ## Prepare the variables for analysis
  big6GroupLong$Trait <- factor(big6GroupLong$Trait)
  big6GroupLong$replicate <- factor(big6GroupLong$replicate)
  big6GroupLong$plotNumber <- factor(big6GroupLong$plotNumber)
  big6GroupLong$colNumber <- factor(big6GroupLong$colNumber)
  big6GroupLong$rowNumber <- factor(big6GroupLong$rowNumber)
  big6GroupLong$germplasmName <- factor(big6GroupLong$germplasmName)
  big6GroupLong$TrtGrp <- factor(big6GroupLong$TrtGrp)
  
  big6GroupLong <- big6GroupLong %>%
    droplevels() %>%
    arrange(TrtGrp)
  big6AllModFA5GroupxGroup<- asreml(measure_scaled ~ TrtGrp,
                                 random = ~ fa(TrtGrp,5):vm(germplasmName, G_pd) + at(TrtGrp):replicate  + 
                                   at(TrtGrp):colNumber + at(TrtGrp):rowNumber,
                                 residual = ~ dsum(~units|TrtGrp),
                                 data = big6GroupLong,
                                 workspace = 1e9)
  
  i <- 1
  while(!big6AllModFA5GroupxGroup$converge & i <= 10) {
    cat("Update Cycle:", i, "\n")
    big6AllModFA5GroupxGroup<- update(big6AllModFA5GroupxGroup)
    i <- i + 1
  }
  saveRDS(big6AllModFA5GroupxGroup,"big6AllModFA5GroupxGroup.rds")
  big6AllModFA5GroupxGroup<- readRDS("big6AllModFA5GroupxGroup.rds")
  
  ##See correlation matrix
  library(corrplot)
  
  final_modelGroupxGroup <- big6AllModFA5GroupxGroup
  
  # 2. Extract the estimated parameters
  params <- final_modelGroupxGroup$vparameters
  
  # 3. Separate Loadings (Lambda) and Specific Variances (Psi)
  #    We look for parameters containing "!fa" (loadings) and "!var" (specific)
  loadings_idx <- grep("!fa", names(params))
  psi_idx      <- grep("!var", names(params))
  
  # 4. Construct the Loading Matrix (Lambda)
  #    - 31 traits x 5 factors
  n_traits <- 217
  n_factors <- 5
  Lambda <- matrix(params[loadings_idx], nrow = n_traits, ncol = n_factors, byrow = FALSE)
  
  # 5. Construct the Specific Variance Matrix (Psi)
  #    - Diagonal matrix of the specific variances
  Psi <- diag(params[psi_idx])
  
  # 6. Calculate the Full Genetic Covariance Matrix (G)
  #    Formula: G = Lambda * Lambda' + Psi
  G_matrix <- (Lambda %*% t(Lambda)) + Psi
  
  # 7. Convert Covariance to Correlation
  #    - This scales everything between -1 and +1
  Gen_Cor_MatrixGroupXGroup <- cov2cor(G_matrix)
  saveRDS(Gen_Cor_MatrixGroupXGroup,"Gen_Cor_MatrixGroupXGroup.rds")
  # 8. Add Trait Names (Optional but recommended)
  #    Replace 'levels(big6AllLong$Trait)' with your actual trait names if different
  rownames(Gen_Cor_Matrix) <- levels(big6GroupLong$TrtGrp)
  colnames(Gen_Cor_Matrix) <- levels(big6GroupLong$TrtGrp)
  
  # ---------------------------------------------------------
  # VISUALIZE: The Heatmap
  # ---------------------------------------------------------
  
  # Set up a nice color palette (Red = Negative, Blue = Positive)
  col_palette <- colorRampPalette(c("#4477AA","#77AADD", "#FFFFFF","#EE9988" ,"#BB4444" ))
  
  Filtered_Matrix <- Gen_Cor_Matrix
  
  # 2. Set any correlation BETWEEN -0.4 and 0.4 to zero
  Filtered_Matrix[abs(Filtered_Matrix) < 0.4] <- 0
  
  # 3. Now plot the Filtered_Matrix instead
  corrplot(Filtered_Matrix, 
           method = "color", 
           type = "upper",
           col = col_palette(200),
           # Add these two lines to make the "zeros" actually disappear
           bg = "white",
           na.label = " ",
           # Keep your other settings
           order = "hclust",
           tl.col = "black",
           tl.cex = 0.4,       # With 217 traits, you need VERY small text
           tl.srt = 90,
           diag = FALSE,
           title = "Significant Genetic Correlations (|r| > 0.4)",
           mar = c(0,0,2,0))
  
  ##Get heritabilities from these models
  ##Using the one with Group fixed effects
  ##Since they are intertwined with factors have to tease them out
  ## heritability = Var(g)/Var(g)+Var(r)
  # 1. Re-Identify the Loadings (Lambda) and Specific Variances (Psi)
  # Using the exact patterns from your printed output
  loadings_idx <- grep("!fa[1-5]$", names(params))
  psi_idx      <- grep("!var$", names(params))
  
  # Construct Loading Matrix (31 traits x 5 factors)
  n_traits <- 31
  n_factors <- 5
  Lambda <- matrix(params[loadings_idx], nrow = n_traits, ncol = n_factors, byrow = FALSE)
  
  # 2. Extract Residual Variances (VR)
  # Based on your printout, these contain "plotNumber!Trait_"
  res_idx <- grep("plotNumber!Trait_", names(params))
  VR_all <- params[res_idx]
  
  # 3. Build the Heritability Table
  # We extract the trait names from the psi_idx names to ensure they match the order
  trait_names_clean <- gsub(".*G_pd\\)!(.*)!var", "\\1", names(params)[psi_idx])
  
  heritability_df <- data.frame(
    Trait = trait_names_clean,
    VG = rowSums(Lambda^2) + params[psi_idx], # Common + Specific Variance
    VR = VR_all
  )
  
  # 4. Final Calculation
  heritability_df$h2 <- heritability_df$VG / (heritability_df$VG + heritability_df$VR)
  
  # Sort and View
  heritability_df <- heritability_df[order(-heritability_df$h2), ]
  print(heritability_df)
  
  ##Lollipop plots
  library(ggplot2)
  library(tidyr)
  library(dplyr)
  
  # 1. Convert Lambda to a data frame and add trait names
  lambda_df <- as.data.frame(Lambda)
  colnames(lambda_df) <- c("Fac1", "Fac2", "Fac3", "Fac4", "Fac5")
  lambda_df$Trait <- trait_names_clean
  
  # 2. Reshape to long format for ggplot
  lambda_long <- lambda_df %>%
    pivot_longer(cols = starts_with("Fac"), 
                 names_to = "Factor", 
                 values_to = "Loading")
  
  # Filter for just Factor 1 and sort by loading strength
  fac1_data <- lambda_long %>% 
    filter(Factor == "Fac1") %>%
    arrange(Loading) %>%
    mutate(Trait = factor(Trait, levels = Trait)) # Keeps the order
  
  ggplot(fac1_data, aes(x = Trait, y = Loading)) +
    geom_segment(aes(x = Trait, xend = Trait, y = 0, yend = Loading), color = "grey") +
    geom_point(aes(color = Loading), size = 4) +
    scale_color_gradient2(low = "red", mid = "gold", high = "darkgreen", midpoint = 0) +
    coord_flip() + # Makes it easier to read trait names
    theme_minimal() +
    labs(title = "Genetic Factor Loadings: Factor 1",
         subtitle = "Within-Program Genetic Drivers (Fixed: Group)",
         x = "Trait",
         y = "Genetic Loading (-1 to 1)")
  
  ggplot(lambda_long, aes(x = Trait, y = Loading)) +
    geom_segment(aes(x = Trait, xend = Trait, y = 0, yend = Loading), color = "lightgrey") +
    geom_point(size = 2, color = "steelblue") +
    facet_wrap(~Factor, ncol = 5) + 
    coord_flip() +
    theme_bw() +
    theme(axis.text.y = element_text(size = 7)) +
    labs(title = "Comparison of Genetic Loadings across 5 Factors",
         x = "Trait",
         y = "Loading Strength")
  
  ##Ordered plot
  # Sort traits by Factor 1 loading for a cleaner look
  trait_order <- lambda_df %>% arrange(Fac1) %>% pull(Trait)
  
  lambda_long$Trait <- factor(lambda_long$Trait, levels = trait_order)
  
  ggplot(lambda_long, aes(x = Trait, y = Loading, fill = Loading > 0)) +
    geom_segment(aes(x = Trait, xend = Trait, y = 0, yend = Loading), color = "grey70") +
    geom_point(shape = 21, size = 3, color = "black") +
    scale_fill_manual(values = c("TRUE" = "#2ca25f", "FALSE" = "#de2d26"), guide = "none") +
    facet_wrap(~Factor, ncol = 5) + 
    coord_flip() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.5) +
    theme_bw() +
    theme(strip.background = element_rect(fill = "white"),
          axis.text.y = element_text(size = 8)) +
    labs(title = "Genetic Factor Loadings across 31 Wheat Traits",
         subtitle = "FA5 Model: Within-Program Genetic Correlations",
         x = "", y = "Genetic Loading")
  
  # Find the top traits for each factor
  top_traits <- lambda_long %>%
    group_by(Factor) %>%
    slice_max(order_by = abs(Loading), n = 5) %>%
    arrange(Factor, desc(abs(Loading)))
  
  print(top_traits)
  
  
  
  
  
  ##Varainces explained
  # Extract the variance components
  vc <- summary(big6AllModGroupFA4)$varcomp
  
  # Print it to the console
  print(vc)
  # 1. Isolate the loadings (Lambda) for your 5 factors
  # Replace 'fa' with whatever your FA term is called in the varcomp row names
  loadings <- vc[grep("!fa[1-5]", rownames(vc)), "component"] 
  
  # 2. Isolate the specific variances (Psi)
  specific_vars <- vc[grep("var", rownames(vc)), "component"]
  
  # 3. Calculate the Variance Explained by Factors
  # In FA models, the variance explained by the factors is the sum of squared loadings
  factor_variance <- sum(loadings^2)
  
  # 4. Calculate the Total Genetic Variance
  total_variance <- factor_variance + sum(specific_vars)
  
  # 5. Calculate the Percentage
  percent_explained <- (factor_variance / total_variance) * 100
  
percent_explained
total_variance

narrowSense <- comparison_df %>%
  select(Trait, `Narrow Sense`)%>%
  arrange(desc(`Narrow Sense`))
narrowSense


##Looking at jsut yield model across Env
big6CombinedLongYield <- big6CombinedLong %>%
  filter(Trait == "yield")

big6AllModFA5CombinedYield<- asreml(valueScaled ~ TrtEnv + Group + TrtEnv:Group,
                                   random = ~ fa(TrtEnv,5):vm(germplasmName, G_pd) + at(TrtEnv):replicate  + 
                                     at(TrtEnv):colNumber + at(TrtEnv):rowNumber,
                                   residual = ~ dsum(~units|TrtEnv),
                                   data = big6CombinedLongYield,
                                   workspace = 1e9)
i <- 1
while(!big6AllModFA5CombinedYield$converge & i <= 10) {
  cat("Update Cycle:", i, "\n")
  big6AllModFA5CombinedYield<- update(big6AllModFA5CombinedYield)
  i <- i + 1
}





# ==============================================================================
# PART 1: GLOBAL PERCENTAGE OF VARIANCE EXPLAINED BY ALL FACTORS
# ==============================================================================

# Extract the variance components
vc <- summary(big6AllModFA4CombinedYield)$varcomp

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
vc <- summary(big6AllModFA2CombinedYield)$varcomp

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
vc <- summary(big6AllModFA5CombinedYield)$varcomp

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
vc <- summary(big6AllModFA2CombinedYield)$varcomp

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
big6AllLong <- big6AllLong[order(big6AllLong$Trait, big6AllLong$colNumber, big6AllLong$rowNumber),]
##Updating model to get error correlations
big6AllModGroupFA6<- asreml(measure_scaled ~ Trait+ Group + Trait:Group,
                            random = ~ fa(Trait,6):vm(germplasmName, G_pd) + at(Trait):replicate  + 
                              at(Trait):colNumber + at(Trait):rowNumber, ##Getting random effect for each trait at the plot level
                            residual = ~corh(Trait):ar1(colNumber):ar1(rowNumber), ##allows plot to share error variances by spatial stuff 
                            #and for there to be a single error covariance across all pairs of trais. i.e. each trait correlation is .5 or something
                            data = big6AllLong,
                            workspace = 1e9)

##Update model if it has not converged
i <- 1
while(!big6AllModGroupFA5$converge & i <= 10) {
  cat("Update Cycle:", i, "\n")
  big6AllModGroupFA5<- update(big6AllModGroupFA5)
  i <- i + 1}

# 1. Pull the variance components table from your converged model
vc <- summary(big6AllModGroupFA5)$varcomp

# 2. Filter the table to only look at the Residual FA components
# Note: In ASReml 4, the names usually contain "Factor" or "var"
fa_components <- vc[grep("Factor|var", rownames(vc)), ]

# 3. View the raw values
print(fa_components)

big6AllLong <- big6AllLong[order(big6AllLong$Trait, big6AllLong$plotNumber),]

big6AllModGroupFA5FA1<- asreml(measure_scaled ~ Trait+ Group + Trait:Group,
                            random = ~ fa(Trait,5):vm(germplasmName, G_pd) + at(Trait):replicate  + 
                              at(Trait):colNumber + at(Trait):rowNumber, ##Getting random effect for each trait at the plot level
                            residual = , ##allows plot to share error variances by spatial stuff and for there to be error covariances
                            data = big6AllLong,
                            workspace = 1e9)
lrt(big6AllModGroupFA5,big6AllModGroupFA6)



##More testing to try to get spatial results 
for(trait in 1:length(my_traits)){
  
  cat("\n======================================================\n")
  cat("Currently Processing Trait:", my_traits[trait], "| Number", trait, "of", length(my_traits), "\n")
  cat("======================================================\n")
  
  trait_data <- subset(big6AllLong, Trait == my_traits[trait])

if(!is.na(var(trait_data$measure_scaled, na.rm=TRUE))){
    #fit random models
    
    #try different spatial models
    resids<- c('~ar1(colNumber):ar1(rowNumber)', '~ar2(colNumber):ar2(rowNumber)')
    reliabilities<- c()
    for(k in 1:length(resids)){
      asreml.options(ai.sing=TRUE, aom=FALSE)
      amod1<- try(asreml(fixed = measure_scaled ~ 1,
                         random= ~germplasmName+replicate +colNumber +rowNumber,
                         residual= as.formula(resids[k]),
                         data=trait_data, na.action = na.method(y='include', x='include')), silent=TRUE)
      if(class(amod1)!="try-error"){
        
        i <- 1
        while(!amod1$converge & i <= 10) {
          cat("Update Cycle:", i, "\n")
          amod1<- update(amod1)
          i <- i + 1}
        blups<- predict(amod1, classify='germplasmName', ignore=c('(Intercept)'))$pvals
        pev<- blups[,'std.error']^2
        Vg<- summary(amod1)$varcomp['germplasmName','component']
        rel<- 1-(pev/Vg) 
        reliabilities<- append(reliabilities, mean(rel))
      }else{
        reliabilities<- append(reliabilities, 0)
      }
    }
    #fit fixed model with best spatial model
    asreml.options(ai.sing=TRUE, aom=TRUE)
    amod2<- asreml(fixed = measure_scaled ~ germplasmName,
                   random= ~ replicate +colNumber +rowNumber, 
                   residual= as.formula(resids[which.max(reliabilities)]),
                   data=trait_data, na.action = na.method(y='include', x='include'))
    i <- 1
    while(!amod2$converge & i <= 10) {
      cat("Update Cycle:", i, "\n")
      amod2<- update(amod2)
      i <- i + 1}
    blues0<- predict(amod2, classify='germplasmName', pworkspace=64e7)
    blues<- data.frame(blues0$pvals, trait=my_traits[trait])
    blues$rel<- max(reliabilities)
    plot(amod2$aom$R[,2], 
         main=paste('Residuals', my_traits[trait], sep="\n"), 
         ylab='Standard deviations', cex.main=0.75, cex.lab=0.75)
    dev.off()
    
    if(trait==1){
      bluesAll<- blues
    }else{
      bluesAll<- rbind(bluesAll, blues)
    }
  }
}


##Move onto second stage model - FA
# 1. Ensure your grouping variables are factors
bluesAll$germplasmName <- as.factor(bluesAll$germplasmName)

bluesClean <- subset(bluesAll, germplasmName %in% rownames(G_pd))
bluesClean <- bluesClean %>% 
  complete(germplasmName, trait)


bluesClean$wt[is.na(bluesClean$wt)] <- 1

bluesClean <- bluesClean[order(bluesClean$germplasmName, bluesClean$trait), ]
# 2. Fit the Stage-Two FA model using the BLUEs
big6AllModStage2FA5 <- asreml(
  fixed = predicted.value ~ trait, 
  random = ~ fa(trait, 5):vm(germplasmName, G_pd), 
  residual = ~ germplasmName:us(trait), 
  weights = wt,
  family = asr_gaussian(dispersion = 1),
  data = bluesClean, 
  na.action = na.method(y = "include", x = "include"), 
  workspace = 1e9
)