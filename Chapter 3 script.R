##Bring in SNP Data
##File is too large so I have to go in chunks
# read header until the line that begins with "#CHROM"
library(rrBLUP)
library(vcfR)
vcf_file <- "C:\\Users\\zacha\\Documents\\Masters\\Chapter 3\\IL_Big6_Urb_25.vcf\\IL_Big6_Urb_25.vcf"
pheno <- big6All ## from chapter 2 ##big6All is for urbana, big6Combined is for adding in other fields
con <- file(vcf_file, "r")
startCol <- which(names(pheno) == "Flag.leaf.senescence.score...0.9.percentage.scale.day.181.COMP.0001478") + 1
traitCols <- names(pheno)[startCol:length(names(pheno))]
pheno <- pheno %>%
  dplyr::select(traitCols, "germplasmName")
# Read until we reach the #CHROM line
repeat {
  line <- readLines(con, n = 1)
  if (length(line) == 0) stop("VCF file empty.")
  
  if (!startsWith(line, "##")) {
    # This is the header line containing sample names
    header <- strsplit(line, "\t")[[1]]
    sample_names <- header[10:length(header)]
    break
  }
}

num_samples <- length(sample_names)
expected_cols <- 9 + num_samples     # CHROM..FORMAT + sample columns

chunk_size <- 5000
sum_pq <- 0
G <- matrix(0, nrow = num_samples, ncol = num_samples)
marker_count <- 0
geno_list <- list()
map_list <- list()
repeat {
  
  raw_chunk <- readLines(con, n = chunk_size)
  if (length(raw_chunk) == 0) break  # end of file
  
  # parse lines into data table
  dt <- fread(text = raw_chunk, sep = "\t", header = FALSE, fill = TRUE)
  
  # Keep only rows with EXACT number of VCF columns
  dt <- dt[ncol(dt) == expected_cols]
  
  if (nrow(dt) == 0) next   # skip empty / malformed chunks
  
  # Extract genotype columns (10..end)
  gt <- as.matrix(dt[, 10:ncol(dt)])
  
  # Convert to 0/1/2
  gt_num <- apply(gt, 2, function(x){
    ifelse(grepl("^0/0", x), 0,
           ifelse(grepl("^0/1|^1/0", x), 1,
                  ifelse(grepl("^1/1", x), 2, NA)))
  })
  col_means <- colMeans(gt_num, na.rm = TRUE)
  
  for (j in seq_len(ncol(gt_num))) {
    mask <- is.na(gt_num[, j])
    if (all(mask)) { 
      # If ENTIRE column is NA in this chunk → impute 1
      # (heterozygous = safest default)
      gt_num[, j] <- 1
    } else {
      gt_num[mask, j] <- col_means[j]
    }
  }
  M <- gt_num
  
  # SAFETY FIX (Step 3): Remove rows where ALL samples are NA
  M <- M[rowSums(!is.na(M)) > 0, , drop = FALSE]
  
  # SAFETY FIX (Step 3): Remove monomorphic markers
  if (nrow(M) > 0) {
    M <- M[apply(M, 1, function(v) var(v, na.rm = TRUE) > 0), , drop = FALSE]
  }
  
  # If nothing left, skip chunk
  if (nrow(M) == 0) next
  
  # 1. Compute allele freq for each MARKER (rows)
  # rowMeans is used because rows = SNPs
  p <- rowMeans(M, na.rm = TRUE) / 2
  
  # Handle markers that might be all NA in this chunk
  p[is.na(p)] <- 0.5
  
  # 2. Accumulate the VanRaden denominator
  sum_pq <- sum_pq + sum(2 * p * (1 - p))
  
  # 3. Center markers: M - E[M]
  # We use MARGIN = 1 because we are subtracting the frequency from the rows
  M_centered <- sweep(M, 1, 2 * p)
  
  # 4. Add to GRM accumulator
  # Since M is (Markers x Samples), crossprod(M) computes M'M (Samples x Samples)
  G <- G + crossprod(M_centered)
  # --- END OF NEW LOGIC ---
  geno_list[[length(geno_list) + 1]] <- t(M)
  
  map_list[[length(map_list) + 1]] <- data.frame(
    marker = paste0(dt$V1[1:nrow(M)], "_", dt$V2[1:nrow(M)]),
    chr = dt$V1[1:nrow(M)],
    pos = dt$V2[1:nrow(M)]
  )
  marker_count <- marker_count + nrow(M_centered)
  cat("Processed:", marker_count, "SNPs\n")
}

# --- AFTER THE LOOP CLOSES ---


# Divide the accumulated G by the accumulated sum of variances

Geno <- do.call(cbind, geno_list)
rownames(Geno) <- sample_names

map <- do.call(rbind, map_list)
colnames(Geno) <- map$marker
G <- G / sum_pq
close(con)
cat("Final GRM computed using", marker_count, "markers.\n")
rownames(G) <- colnames(G) <- sample_names
eig <- eigen(G)

# PCA scores = eigenvectors × sqrt(eigenvalues)
PCs <- eig$vectors %*% diag(sqrt(eig$values))

# Put into dataframe for plotting
pca_df <- data.frame(
  Sample = sample_names,
  PC1 = PCs[, 1],
  PC2 = PCs[, 2]
)
sampleGroupsVCF <- pca_df %>%
  mutate(
    
    Group = case_when(
      grepl("^IL|^07-19334$", Sample) ~ "IL",
      grepl("^OH", Sample) ~ "OH",
      grepl("^X", Sample)  ~ "X",
      grepl("^PU|21PU|22PU", Sample) ~ "PU",
      grepl("^NY", Sample) ~ "NY",
      grepl("^MI", Sample) ~ "MI",
      grepl("NOR$", Sample) ~ "NOR",
      grepl("^BLANK", Sample) ~ "Blank",
      grepl("^DH",Sample) ~ "DH",
      grepl("^Erie | ^Harus|^Medina|^Pio|^TOW|^Hill|^B7|^25R76", Sample) ~ "Control",
      grepl("^KYG",Sample)~"KYG",
      grepl("^YR",Sample)~"YR",
      TRUE ~ "Control"
    )
  )
ggplot(sampleGroupsVCF, aes(x = PC1, y = PC2, color = Group, label = Sample)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.3, size = 3) +
  stat_ellipse(type = "norm", geom = "path", linewidth = 1) +
  theme_minimal() +
  labs(
    x = "PC1",
    y = "PC2",
    title = "PCA of VCF"
  ) +
  scale_color_manual(values = c(
    "IL" = "#1f77b4",
    "OH" = "#ff7f0e",
    "X"  = "#2ca02c",
    "PU" = "#d62728",
    "NY" = "#9467bd",
    "MI" = "#8c564b",
    "NOR" = "#17becf",
    "Blank" = "black",
    "DH" = "tan",
    "Control" = "brown",
    "KYG" = "gold",
    "YR" = "pink",
    "Other" = "#7f7f7f"
  ))


##GWAS
common <- Reduce(intersect, list(
  rownames(Geno),
  rownames(G),
  pheno$germplasmName,
  pca_df$Sample
))

length(common)


Geno  <- Geno[common, ]
K <- G[common, common]
pheno <- pheno[match(common, pheno$germplasmName), ]
pca_df <- pca_df[match(common, pca_df$Sample), ]
pheno$Group <- sampleGroupsVCF$Group[match(pheno$germplasmName, sampleGroupsVCF$Sample)]
pheno$Group <- factor(pheno$Group)

n <- nrow(Geno)


# Identity Z mapping individuals -> random genetic effects
Z_id <- diag(n)
rownames(Z_id) <- rownames(Geno)
colnames(Z_id) <- rownames(Geno)

gwas <- data.frame(
  marker = colnames(Geno),
  beta = NA_real_,
  se = NA_real_,
  pval = NA_real_
)

X_base <- model.matrix(
  ~ PC1 + PC2 ,
  data = data.frame(
    PC1 = pca_df$PC1,
    PC2 = pca_df$PC2
  )
)

# Response
y <- as.numeric(pheno$senOnset)

# Filter markers by MAF (if not already done)
maf <- colMeans(Geno, na.rm = TRUE) / 2
keep <- maf > 0.05 & maf < 0.95
Geno <- Geno[, keep]
map  <- map[keep, ]

# Recompute sizes after filtering
n <- nrow(Geno)
p <- ncol(Geno)

# Identity Z mapping individuals -> polygenic random effect (so m = n)
Z_id <- diag(n)
rownames(Z_id) <- rownames(Geno)
colnames(Z_id) <- rownames(Geno)

# Ensure K rows/cols correspond to Geno rows (if not, reorder)
if (!all(rownames(K) == rownames(Geno))) {
  K <- K[rownames(Geno), rownames(Geno)]
}

# Prepare GWAS result table
gwas <- data.frame(
  marker = colnames(Geno),
  beta   = NA_real_,
  se     = NA_real_,
  pval   = NA_real_,
  stringsAsFactors = FALSE
)

# Loop over markers, add each marker as a fixed effect (last column in X2)

for (i in seq_len(p)) {
  marker_vec <- as.numeric(Geno[, i])
  
  # Combine base fixed effects with the marker
  X2 <- cbind(X_base, marker = marker_vec)
  
  # Fit mixed model: marker as fixed effect, polygenic random effect with K
  fit <- mixed.solve(
    y = y,
    X = X2,
    Z = Z_id,
    K = K,
    SE = TRUE
  )
  
  # Extract fixed-effect estimate for marker (last element of fit$beta)
  idx_marker <- ncol(X2)
  if (!is.null(fit$beta)) {
    gwas$beta[i] <- as.numeric(fit$beta[idx_marker])
  } else {
    gwas$beta[i] <- NA_real_
  }
  
  # Extract SE for fixed-effect: prefer varBeta if present
  se_val <- NA_real_
  if (!is.null(fit$varBeta)) {
    vb_diag <- diag(fit$varBeta)
    if (length(vb_diag) >= idx_marker) {
      se_val <- sqrt(vb_diag[idx_marker])
    }
  } else if (!is.null(fit$beta.SE)) {
    # fallback naming if present
    if (length(fit$beta.SE) >= idx_marker) {
      se_val <- fit$beta.SE[idx_marker]
    }
  } else if (!is.null(fit$u.SE) && !is.null(fit$u) && length(fit$u.SE) == length(fit$u)) {
    # Not likely useful for fixed effects, but keeping a defensive fallback (not expected)
    se_val <- NA_real_
  }
  gwas$se[i] <- se_val
  
  # Wald p-value
  if (!is.na(gwas$beta[i]) && !is.na(gwas$se[i]) && gwas$se[i] > 0) {
    gwas$pval[i] <- 2 * pnorm(abs(gwas$beta[i] / gwas$se[i]), lower.tail = FALSE)
  } else {
    gwas$pval[i] <- NA_real_
  }
  
  if (i %% 1000 == 0) {
    cat("Scanned", i, "markers\n")
  }
}

# Protect against exact zero p-values before -log10
gwas$pval[!is.finite(gwas$pval)] <- NA_real_
gwas$pval[gwas$pval == 0] <- .Machine$double.xmin

# Join with map and add -log10(p)
gwas <- gwas %>%
  left_join(map, by = c("marker")) %>%
  mutate(logp = -log10(pval))

##Using Permutation method to get QQ and Manhattan Plots
set.seed(123)
n_perm <- 1000  
perm_max_logp <- numeric(n_perm)

# Pre-calculate the Null Model to get residuals (speeds up permutations)
null_fit <- mixed.solve(y = y, X = X_base, Z = Z_id, K = K)
resids <- y - as.matrix(X_base) %*% null_fit$beta

cat("Starting Robust Permutations...\n")

for (p_idx in 1:n_perm) {
  cat(paste0("Permutation ", p_idx, "... "))
  
  # Shuffle the residuals instead of the raw Y
  y_perm <- sample(resids)
  
  # To save time, we scan a subset of 1000 random markers 
  # This is a standard trick to get a threshold faster
  subset_indices <- sample(seq_len(p), min(p, 1000))
  current_best_p <- 1
  
  for (i in subset_indices) {
    marker_vec <- as.numeric(Geno[, i])
    
    # Use a simple linear correlation test for the permutation step
    # This is mathematically equivalent to testing the marker in a GWAS
    # but much more stable for shuffled data.
    m <- lm(y_perm ~ X_base + marker_vec)
    pval <- summary(m)$coefficients["marker_vec", 4]
    
    if (!is.na(pval) && pval < current_best_p) {
      current_best_p <- pval
    }
  }
  
  perm_max_logp[p_idx] <- -log10(current_best_p)
  cat("Max -log10(p): ", round(perm_max_logp[p_idx], 3), "\n")
}

# Calculate 95th percentile
perm_threshold <- quantile(perm_max_logp, 0.95, na.rm = TRUE)
cat("\nFinal Fixed Permutation Threshold:", perm_threshold, "\n")

# --- PLOTTING ---

# Manhattan Plot with Permutation Line
senOnsetMPlot <- ggplot(gwas, aes(pos, logp)) +
  geom_point(size = 0.6, alpha = 0.5) +
  facet_wrap(~ chr, scales = "free_x", nrow = 1) +
  theme_minimal() +
  geom_hline(yintercept = perm_threshold, color = "darkgreen", linetype = "dashed", size = 1) +
  geom_hline(yintercept = 5, color = "lightblue", linetype = "dashed",size=1)+
  labs(
    title = "Manhattan Plot: SenOnset (Permutation Threshold)",
    subtitle = paste("Green line = Permutation Threshold (", round(perm_threshold, 2), ")"),
    x = "Position", y = "-log10(p)"
  )
senOnsetMPlot
# QQ Plot with Permutation Line
gwas <- gwas %>%
  filter(!is.na(logp)) 
observed <- sort(gwas$logp, decreasing = FALSE)

# B. Expected: The theoretical line (Sorted Small -> Large)
n <- length(observed)
expected <- sort(-log10(ppoints(n)), decreasing = FALSE)
gwasQQ <- data.frame(observed = observed, expected = expected)
# 2. GENERATE THE PLOT
spikeletCountQQPlotPerm <- ggplot(gwasQQ, aes(x = expected, y = observed)) +
  geom_point(alpha = 0.5, size = 1) +
  geom_abline(intercept = 0, slope = 1, color = "red", linewidth = 1) +
  labs( 
    title = "QQ Plot (Corrected)",
    x = "Expected -log10(p)",
    y = "Observed -log10(p)"
  ) +
  theme_minimal()

##Save the meaningful ones
saveRDS(grainMCMPlotPerm, "grainMCMPlotPerm.rds")
saveRDS(grainMCQQPlotPerm, "grainMCQQPlotPerm.rds")
saveRDS(spikeletCountQQPlotPerm,"spikeletCountQQPlotPerm.rds")
saveRDS(spikeleteCountMPlotPerm,"spikeleteCountMPlotPerm.rds")
grainMCMPlotPerm <- readRDS("grainMCMPlotPerm.rds")
spikeleteCountMPlotPerm <- readRDS("spikeleteCountMPlotPerm.rds")
spikeleteCountMPlotPerm



# 1. Calculate Phenotypic Variance (Vy)
Vy <- var(y, na.rm = TRUE)

# 2. Calculate the Allele Frequency for the filtered markers
p_freq <- colMeans(Geno, na.rm = TRUE) / 2

# Convert to Minor Allele Frequency (MAF)
maf_vector <- ifelse(p_freq > 0.5, 1 - p_freq, p_freq)

# Create a dataframe to ENSURE perfect alignment by marker name
maf_df <- data.frame(
  marker = colnames(Geno),
  MAF = maf_vector,
  stringsAsFactors = FALSE
)

# 3. Add MAF and Variance Explained to your GWAS dataframe
gwas <- gwas %>%
  # Use left_join instead of mutating a raw vector to prevent misalignment
  left_join(maf_df, by = "marker") %>% 
  mutate(
    # Apply the formula
    R2 = (2 * MAF * (1 - MAF) * (beta^2)) / Vy,
    # Convert to a clean percentage
    Percent_Var_Explained = R2 * 100
  )

# 4. View your top significant hits and their variance explained
top_hits <- gwas %>%
  filter(logp >= perm_threshold) %>%   # Filter by your permutation threshold
  arrange(desc(logp)) %>%              # Sort best to worst
  select(marker, chr, pos, logp, MAF, beta, Percent_Var_Explained)

# Print the top hits to the console
print(top_hits)


##Test Code
# 1. Define your traits
my_traits <- c("GDD_at_maxRate", 
               "maxSenRate", "normlaizedTimeToMaxRate", "harvestGDD", "GDD_40","headToSenOnset")
# 2. Create a list to save the top hits for EVERY trait
all_top_hits <- list()
# 1. Make sure pheno rows match the matrix rows exactly
# Assuming the ID column in pheno is 'germplasmName' and matches rownames of K
pheno <- pheno[pheno$germplasmName %in% rownames(K), ]

# 2. Match the order exactly (Crucial!)
pheno <- pheno[match(rownames(K), pheno$germplasmName), ]

# 3. Double check the dimensions
if(nrow(pheno) != nrow(K)) {
  stop("Phenotype rows and Matrix dimensions still do not match!")
}
# 3. Start the Master Loop
for (trait in my_traits) {
  
  cat("\n======================================================\n")
  cat("STARTING GWAS FOR TRAIT:", trait, "\n")
  cat("======================================================\n")
  
  # --- STEP A: DYNAMIC Y & DIMENSION SYNCING ---
  
  # Extract the trait and find which samples actually have data (not NA)
  y_raw <- as.numeric(pheno[[trait]])
  valid_idx <- !is.na(y_raw)
  
  # Subset y to remove NAs
  y <- y_raw[valid_idx]
  
  # Subset all matrices to perfectly match the non-NA samples for THIS trait
  X_trait <- X_base[valid_idx, , drop = FALSE]
  Z_trait <- Z_id[valid_idx, valid_idx, drop = FALSE]
  K_trait <- K[valid_idx, valid_idx, drop = FALSE]
  Geno_trait <- Geno[valid_idx, , drop = FALSE]
  
  # Recompute sizes for this specific trait's loop
  n <- nrow(Geno_trait)
  p <- ncol(Geno_trait)
  
  cat("Running mixed model with", n, "samples (removed", sum(!valid_idx), "NAs)\n")
  
  # Prepare GWAS result table
  gwas <- data.frame(
    marker = colnames(Geno_trait),
    beta   = NA_real_,
    se     = NA_real_,
    pval   = NA_real_,
    stringsAsFactors = FALSE
  )
  
  # --- STEP B: THE GWAS LOOP ---
  for (i in seq_len(p)) {
    marker_vec <- as.numeric(Geno_trait[, i])
    X2 <- cbind(X_trait, marker = marker_vec)
    
    fit <- mixed.solve(y = y, X = X2, Z = Z_trait, K = K_trait, SE = TRUE)
    
    idx_marker <- ncol(X2)
    if (!is.null(fit$beta)) gwas$beta[i] <- as.numeric(fit$beta[idx_marker])
    
    se_val <- NA_real_
    if (!is.null(fit$varBeta)) {
      vb_diag <- diag(fit$varBeta)
      if (length(vb_diag) >= idx_marker) se_val <- sqrt(vb_diag[idx_marker])
    } else if (!is.null(fit$beta.SE)) {
      if (length(fit$beta.SE) >= idx_marker) se_val <- fit$beta.SE[idx_marker]
    }
    gwas$se[i] <- se_val
    
    if (!is.na(gwas$beta[i]) && !is.na(gwas$se[i]) && gwas$se[i] > 0) {
      gwas$pval[i] <- 2 * pnorm(abs(gwas$beta[i] / gwas$se[i]), lower.tail = FALSE)
    }
    
    if (i %% 1000 == 0) cat("Scanned", i, "markers\n")
  }
  
  gwas$pval[!is.finite(gwas$pval)] <- NA_real_
  gwas$pval[gwas$pval == 0] <- .Machine$double.xmin
  
  gwas <- gwas %>%
    left_join(map, by = "marker") %>%
    mutate(logp = -log10(pval))
  
  # --- STEP C: PERMUTATIONS ---
  set.seed(123)
  n_perm <- 1000  
  perm_max_logp <- numeric(n_perm)
  
  null_fit <- mixed.solve(y = y, X = X_trait, Z = Z_trait, K = K_trait)
  resids <- y - as.matrix(X_trait) %*% null_fit$beta
  
  cat("Starting Permutations for", trait, "...\n")
  for (p_idx in 1:n_perm) {
    y_perm <- sample(resids)
    subset_indices <- sample(seq_len(p), min(p, 1000))
    current_best_p <- 1
    
    for (i in subset_indices) {
      marker_vec <- as.numeric(Geno_trait[, i])
      m <- lm(y_perm ~ X_trait + marker_vec)
      pval <- summary(m)$coefficients["marker_vec", 4]
      if (!is.na(pval) && pval < current_best_p) current_best_p <- pval
    }
    perm_max_logp[p_idx] <- -log10(current_best_p)
  }
  
  perm_threshold <- quantile(perm_max_logp, 0.95, na.rm = TRUE)
  cat("Permutation Threshold for", trait, ":", perm_threshold, "\n")
  
  # --- STEP D: R SQUARED MATH ---
  Vy <- var(y, na.rm = TRUE)
  p_freq <- colMeans(Geno_trait, na.rm = TRUE) / 2
  maf_vector <- ifelse(p_freq > 0.5, 1 - p_freq, p_freq)
  
  maf_df <- data.frame(marker = colnames(Geno_trait), MAF = maf_vector, stringsAsFactors = FALSE)
  
  gwas <- gwas %>%
    select(-any_of(c("MAF", "MAF.x", "MAF.y", "R2", "Percent_Var_Explained"))) %>%
    left_join(maf_df, by = "marker") %>% 
    mutate(
      R2 = (2 * MAF * (1 - MAF) * (beta^2)) / Vy,
      Percent_Var_Explained = R2 * 100
    )
  
  # Store top hits in our master list
  top_hits <- gwas %>%
    filter(logp >= perm_threshold) %>%
    arrange(desc(logp)) %>%
    select(marker, chr, pos, logp, MAF, beta, Percent_Var_Explained)
  
  all_top_hits[[trait]] <- top_hits
  
  # --- STEP E: PLOTTING & DYNAMIC SAVING ---
  
  # Manhattan
  mplot <- ggplot(gwas, aes(pos, logp)) +
    geom_point(size = 0.6, alpha = 0.5) +
    facet_wrap(~ chr, scales = "free_x", nrow = 1) +
    theme_minimal() +
    geom_hline(yintercept = perm_threshold, color = "darkgreen", linetype = "dashed", size = 1) +
    geom_hline(yintercept = 5, color = "lightblue", linetype = "dashed", size=1) +
    labs(
      title = paste("Manhattan Plot:", trait),
      subtitle = paste("Green line = Perm Threshold (", round(perm_threshold, 2), ")"),
      x = "Position", y = "-log10(p)"
    )
  
  # QQ
  gwas_qq <- gwas %>% filter(!is.na(logp)) 
  observed <- sort(gwas_qq$logp, decreasing = FALSE)
  expected <- sort(-log10(ppoints(length(observed))), decreasing = FALSE)
  gwasQQ_df <- data.frame(observed = observed, expected = expected)
  
  qplot <- ggplot(gwasQQ_df, aes(x = expected, y = observed)) +
    geom_point(alpha = 0.5, size = 1) +
    geom_abline(intercept = 0, slope = 1, color = "red", linewidth = 1) +
    labs(title = paste("QQ Plot:", trait), x = "Expected -log10(p)", y = "Observed -log10(p)") +
    theme_minimal()
  
  # Save plots dynamically using the trait name (e.g., "senOnset_MPlot.rds")
  saveRDS(mplot, file = paste0(trait, "_MPlotPerm.rds"))
  saveRDS(qplot, file = paste0(trait, "_QQPlotPerm.rds"))
  
  cat("Finished trait:", trait, "!\n")
}


my_traits <- c("onsetToMaxRate","maxRateToTermination")
##SigHits
##GrainArea,grainLength, grainMC, grainWidth, thousKW, lodging,Awnedness, fivedaysdrywieght, fivedays wet weight (one dif from 5 daysdryWeight)
## maxRateToTermination,GDDHeading

plot1 <- readRDS("grainArea_MPlotPerm.rds")
plot2<- readRDS("grainLength_MPlotPerm.rds")
plot3 <- readRDS("grainMC_MPlotPerm.rds")
plot4 <- readRDS("spikeletFertility_MPlotPerm.rds")
plot5 <- readRDS("testWeight_MPlotPerm.rds")
plot6 <- readRDS("ThousKW_MPlotPerm.rds")
plot7 <- readRDS("indvKW_MPlotPerm.rds")
plot8 <- readRDS("grainWidth_MPlotPerm.rds")
plot9 <- readRDS("yield_MPlotPerm.rds")
plot10 <- readRDS("Lodging_MPlotPerm.rds")
plot11<- readRDS("PM_MPlotPerm.rds")
plot12 <- readRDS("Height_MPlotPerm.rds")
plot13 <- readRDS("Awnedness_MPlotPerm.rds")
plot14 <- readRDS("fiveDaysDryWeight_MPlotPerm.rds")
plot15 <- readRDS("matDryWeight_MPlotPerm.rds")
plot16 <- readRDS("tillerCnt_MPlotPerm.rds")
plot17 <- readRDS("fiveDaysWetWeight_MPlotPerm.rds")
plot18 <- readRDS("matWetWeight_MPlotPerm.rds")
plot19 <- readRDS("spikeletCount_MPlotPerm.rds")
plot20 <- readRDS("pMMC_MPlotPerm.rds")
plot21 <- readRDS("fiveDays_MPlotPerm.rds")
plot22 <- readRDS("areaUnderSenCurve_MPlotPerm.rds")
plot23 <- readRDS("gDDHeading_MPlotPerm.rds")
plot24 <- readRDS("headingSenDuration_MPlotPerm.rds")
plot25 <- readRDS("FLS_at_maturity_MPlotPerm.rds")
plot26 <- readRDS("senOnset_MPlotPerm.rds")
plot27 <- readRDS("GDD_at_maxRate_MPlotPerm.rds")
plot28 <- readRDS("maxSenRate_MPlotPerm.rds")
plot29 <- readRDS("normlaizedTimeToMaxRate_MPlotPerm.rds")
plot30 <- readRDS("harvestGDD_MPlotPerm.rds")
plot31 <- readRDS("GDD_40_MPlotPerm.rds")
plot32 <- readRDS("headToSenOnset_MPlotPerm.rds")
plot33 <- readRDS("onsetToMaxRate_MPlotPerm.rds")
plot34 <- readRDS("maxRateToTermination_MPlotPerm.rds")
gwasHits <- saveRDS(all_top_hits, "gwasHits.rds") 
gwasHits <-readRDS("gwasHits.rds")
gwasHits



##Find the markers nearby significant hits to pin them down
top_snps <- all_top_hits[["senOnset"]]

# Let's say you want to look at the very top hit (the first row)
top_chr <- top_snps$chr[1]
top_pos <- top_snps$pos[1]

# 2. Define a window (e.g., 250,000 base pairs on either side)
window <- 5000000

# 3. Filter the main GWAS table for markers in that specific region
neighbors <- gwas %>%
  filter(chr == top_chr, 
         pos >= (top_pos - window), 
         pos <= (top_pos + window)) %>%
  arrange(pos)

# View the results
neighbors
gwasHits$Awnedness
