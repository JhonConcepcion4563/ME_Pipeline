#############################################################################
#      ME_pipeline.R -- Multi-environment Pipeline for Any Trait Dataset     #
#############################################################################
# This script provides a full pipeline for:
#   - Cleaning and processing trait data
#   - Performing AMMI and GGE biplot analyses
#   - Exporting result tables and diagnostic plots
#   - Clustering environments into mega-environments (MEs) and analyzing
#     genotype adaptation by ME
# The code is generalized: update the file and column names as needed.
#############################################################################

## ========== 0. GLOBAL OPTIONS & PACKAGE SETUP ==============
main_output_dir <- "analysis_outputs"
if(!dir.exists(main_output_dir)) dir.create(main_output_dir, recursive=TRUE)

required_packages <- c(
  "dplyr", "tidyr", "ggplot2", "factoextra", "metan", "GGEBiplots",
  "tibble", "writexl", "lme4", "emmeans", "openxlsx", "readxl",
  "purrr", "cluster", "ggrepel"
)
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages, repos = "https://cloud.r-project.org")
lapply(required_packages, require, character.only = TRUE)

## ========== 1. CONFIGURATION ==========
# Set your working directory and CSV path here:
# Example: setwd("path/to/your/project/folder")
# csv_filename <- "Trait_Compiled.csv"
# Columns expected: Genotype, Site, Site_Year, TraitValue
csv_filename <- "Trait_Compiled.csv" # <-- UPDATE to your file

# Uncomment and set your own working directory if needed
# setwd("/your/analysis/folder")

## ========== 2. LOAD & PROCESS DATA ==============
data <- read.csv(csv_filename)
# Remove genotypes as needed; update the filter if necessary
# Example: filter(!grepl("AP", Genotype)) -- if you have a specific pattern to remove
# data <- data %>% filter(!grepl("AP", Genotype))
data <- data %>%
  mutate(
    ENV = as.factor(if ("Site_Year" %in% names(data)) data$Site_Year else data$Site),
    GENOTYPE = as.factor(data$Genotype),
    TRAIT = as.numeric(data[[grep("Trait|Value|TraitValue|Measurement", names(data), value=TRUE)[1]]])
  )

## ========== 3. CREATE WIDE MATRIX ==========
wide_data <- data %>%
  group_by(GENOTYPE, ENV) %>%
  summarise(mean_trait = mean(TRAIT, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = ENV, values_from = mean_trait) %>%
  column_to_rownames("GENOTYPE")
wide_data <- wide_data[rowSums(is.na(wide_data)) <= round(ncol(wide_data)*0.5), ]   # Adjustable NA threshold

# Impute NAs with row means
wide_data[] <- t(apply(wide_data, 1, function(x) {
  if(all(is.na(x))) return(rep(NA, length(x)))
  x[is.na(x)] <- mean(x, na.rm=TRUE)
  return(x)
}))
wide_data <- wide_data[complete.cases(wide_data), ]

## ========== 4. RANK MATRIX ==========
geno_env_grid <- expand.grid(
  GENOTYPE = unique(data$GENOTYPE),
  ENV = unique(data$ENV),
  stringsAsFactors = FALSE
)
complete_data <- left_join(geno_env_grid, data, by = c("GENOTYPE", "ENV"))
ranked_data <- complete_data %>%
  group_by(ENV) %>%
  mutate(TRAIT_rank = ifelse(!is.na(TRAIT), dense_rank(TRAIT), NA)) %>%
  ungroup()
rank_matrix <- ranked_data %>%
  select(GENOTYPE, ENV, TRAIT_rank) %>%
  tidyr::pivot_wider(names_from=ENV, values_from=TRAIT_rank) %>%
  column_to_rownames("GENOTYPE") %>%
  as.data.frame()
rank_matrix[] <- lapply(rank_matrix, function(x) suppressWarnings(as.numeric(as.character(x))))
rank_matrix <- rank_matrix[rownames(rank_matrix) %in% rownames(wide_data), ]
missing_genotypes <- setdiff(rownames(wide_data), rownames(rank_matrix))
if(length(missing_genotypes)>0) {
  missing_mat <- matrix(NA, nrow=length(missing_genotypes), ncol=ncol(rank_matrix))
  rownames(missing_mat) <- missing_genotypes
  colnames(missing_mat) <- colnames(rank_matrix)
  rank_matrix <- rbind(rank_matrix, missing_mat)
}
rank_matrix <- rank_matrix[rownames(wide_data), ]
rank_matrix_cleaned <- rank_matrix
rank_matrix_cleaned[] <- t(apply(rank_matrix_cleaned, 1, function(x) {
  if(all(is.na(x))) return(rep(NA, length(x)))
  x[is.na(x)] <- mean(x, na.rm=TRUE)
  return(x)
}))
rank_matrix_cleaned <- rank_matrix_cleaned[complete.cases(rank_matrix_cleaned), ]
wide_data <- wide_data[rownames(wide_data) %in% rownames(rank_matrix_cleaned), ]

## ========== 5. AMMI ANALYSIS ==========
interaction_matrix <- scale(rank_matrix_cleaned, center=TRUE, scale=FALSE)
pca_result <- prcomp(interaction_matrix, center=FALSE)

png(file.path(main_output_dir, "Rank_AMMI_Biplot.png"), width=800, height=800, res=120)
biplot(pca_result, main = "Rank-based AMMI Biplot")
dev.off()

fviz_pca_biplot(pca_result, repel = TRUE, title = "Rank-based AMMI Biplot",
                col.ind = "darkred", col.var = "steelblue", labelsize=4)
ggsave(file.path(main_output_dir,"Rank_AMMI_Biplot_GG.png"),width=9, height=9, dpi=300)

genotype_scores <- as.data.frame(pca_result$x)
genotype_scores$Genotype <- rownames(genotype_scores)
genotype_scores$Stability <- sqrt(genotype_scores$PC1^2 + genotype_scores$PC2^2)
genotype_scores <- genotype_scores[order(genotype_scores$Stability), ]
environment_loadings <- as.data.frame(pca_result$rotation)
environment_loadings$Environment <- rownames(environment_loadings)
write_xlsx(list(
  Genotype_Scores = genotype_scores,
  Environment_Loadings = environment_loadings
), file.path(main_output_dir,"AMMI_Scores.xlsx"))

## ========== 6. GGE BIPLOT ==========
gge_model <- GGEModel(wide_data)
genotype_coords <- gge_model$coordgen %>% as.data.frame() %>% mutate(Genotype = rownames(wide_data))
environment_coords <- gge_model$coordenv %>% as.data.frame() %>% mutate(Environment = colnames(wide_data))
eig_vals <- apply(gge_model$coordgen,2,var)
pc_perc_manual <- eig_vals/sum(eig_vals)*100
pc_variance <- data.frame(
  PC = paste0("PC",seq_along(pc_perc_manual)),
  Percent_Variance_Explained = pc_perc_manual
)
gge_xlsx_path <- file.path(main_output_dir, "GGE_Model_Results.xlsx")
write_xlsx(list(
  GGE_Input_Data = as.data.frame(wide_data),
  Genotype_Coordinates = genotype_coords,
  Environment_Coordinates = environment_coords,
  PC_Variance = pc_variance
), gge_xlsx_path)

gen <- as.data.frame(gge_model$coordgen)[,1:2]
env <- as.data.frame(gge_model$coordenv)[,1:2]
colnames(gen)<-c("PC1","PC2")
colnames(env)<-c("PC1","PC2")
env_unit <- env/sqrt(rowSums(env^2))
aea <- colMeans(env_unit,na.rm=TRUE)
aea <- aea/sqrt(sum(aea^2))
G <- as.matrix(gen)
aec_abscissa <- as.vector(G %*% aea)
proj_on_aea  <- (G %*% aea) %*% t(aea)
perp_to_aea  <- G - proj_on_aea
aec_ordinate <- sqrt(rowSums(perp_to_aea^2))
gge_stability <- tibble(
  Genotype = rownames(wide_data),
  GGE_AEC_MeanPerf = aec_abscissa,
  GGE_AEC_Stability = aec_ordinate
) %>%
  mutate(Stability_Rank = rank(GGE_AEC_Stability, ties.method="min")) %>%
  arrange(GGE_AEC_Stability)

if(file.exists(gge_xlsx_path)){
  wb<-openxlsx::loadWorkbook(gge_xlsx_path)
  if("GGE_AEC_Scores" %in% names(wb)) openxlsx::removeWorksheet(wb,"GGE_AEC_Scores")
  openxlsx::addWorksheet(wb,"GGE_AEC_Scores")
  openxlsx::writeData(wb,"GGE_AEC_Scores",gge_stability)
  openxlsx::saveWorkbook(wb,gge_xlsx_path,overwrite=TRUE)
}
plot_gge <- GGEPlot(gge_model,type=1)
plot_env <- GGEPlot(gge_model,type=4)
plot_www <- GGEPlot(gge_model,type=6)
plot_ms  <- GGEPlot(gge_model,type=9)
ggsave(file.path(main_output_dir,"GGE_plot_GGE.png"),plot_gge,width=10,height=10,dpi=300)
ggsave(file.path(main_output_dir,"GGE_plot_Env_Rel.png"),plot_env,width=10,height=10,dpi=300)
ggsave(file.path(main_output_dir,"GGE_plot_Which_Won_Where.png"),plot_www,width=10,height=10,dpi=300)
ggsave(file.path(main_output_dir,"GGE_plot_Mean_Stability.png"),plot_ms,width=10,height=10,dpi=300)

plot <- ggplot(data, aes(x = ENV, y = TRAIT, fill = ENV)) +
  geom_boxplot(outlier.color="black") +
  labs(title="Trait by Environment",
       x="Environment", y="Trait Value") +
  theme_classic() +
  theme(
    plot.title = element_text(size=15, face="bold", hjust=0.5),
    axis.title.x=element_text(size=15, face="bold"),
    axis.title.y=element_text(size=15, face="bold"),
    axis.text.x=element_text(size=10, angle=0, vjust=0.5),
    axis.text.y=element_text(size=10),
    legend.position="none"
  )
ggsave(file.path(main_output_dir,"Trait_Stability_Environments.png"),plot,width=10,height=6,dpi=300)

## ========== 7. MEGA-ENVIRONMENT ANALYSIS PIPELINE ==========
message("=== Running Mega-Environment analysis on GGE results ===")
choose_k_silhouette <- function(env_pc, k_max = NULL) {
  x <- as.matrix(env_pc[, c("PC1", "PC2")])
  n_env <- nrow(x)
  if (is.null(k_max)) k_max <- max(2, n_env-1)
  k_max <- max(2, min(k_max, n_env-1))
  ks <- 2:k_max
  sil_means <- numeric(length(ks))
  for (i in seq_along(ks)) {
    k <- ks[i]
    km <- kmeans(x, centers = k, nstart = 50)
    sil <- silhouette(km$cluster, dist(x))
    sil_means[i] <- mean(sil[,3])
  }
  best_k <- ks[which.max(sil_means)]
  list(best_k=best_k, ks=ks, sil_means=sil_means)
}

me_out_dir <- file.path(main_output_dir, "Trait_ME_outputs_autoK")
if(!dir.exists(me_out_dir)) dir.create(me_out_dir, recursive=TRUE)

gge_input   <- read_excel(gge_xlsx_path, sheet = "GGE_Input_Data")
geno_coords <- read_excel(gge_xlsx_path, sheet = "Genotype_Coordinates")
env_coords  <- read_excel(gge_xlsx_path, sheet = "Environment_Coordinates")
pc_var      <- read_excel(gge_xlsx_path, sheet = "PC_Variance")
aec_scores  <- read_excel(gge_xlsx_path, sheet = "GGE_AEC_Scores")

if(nrow(gge_input)!=nrow(geno_coords)) stop("Row count mismatch in GGE result files.")
gge_input <- gge_input %>% mutate(Genotype = geno_coords$Genotype) %>% relocate(Genotype)
gge_long <- gge_input %>%
  pivot_longer(cols=-Genotype, names_to="Environment", values_to="Y")

env_pc <- env_coords %>% transmute(Environment=as.character(Environment), PC1=V1, PC2=V3)
n_env <- nrow(env_pc)
if(n_env<3){
  env_me <- env_pc %>% mutate(ME="ME1")
} else {
  set.seed(123)
  k_choice <- choose_k_silhouette(env_pc, k_max=n_env)
  k_me_auto <- k_choice$best_k
  max_sil <- max(k_choice$sil_means, na.rm=TRUE)
  if(max_sil<0.05){
    env_me <- env_pc %>% mutate(ME="ME1")
    sil_df <- tibble(k=k_choice$ks, sil=k_choice$sil_means)
    write.csv(sil_df, file.path(me_out_dir,"ME_k_silhouette_scores.csv"), row.names=FALSE)
  } else {
    km_auto <- kmeans(env_pc[,c("PC1","PC2")], centers=k_me_auto, nstart=50)
    env_me <- env_pc %>% mutate(ME = paste0("ME", km_auto$cluster))
    sil_df <- tibble(k=k_choice$ks, sil=k_choice$sil_means)
    write.csv(sil_df, file.path(me_out_dir,"ME_k_silhouette_scores.csv"), row.names=FALSE)
  }
}
write.csv(env_me, file.path(me_out_dir, "Environment_ME_assignments.csv"), row.names=FALSE)

p_env_me <- ggplot(env_me, aes(x=PC1, y=PC2, color=ME, label=Environment)) +
  geom_point(size=4) + geom_text(nudge_y = 0.15, show.legend=FALSE) +
  coord_equal() + theme_classic() +
  labs(title="Environment Clusters (Mega-Environments; automatic k)", x="PC1 (GGE)", y="PC2 (GGE)")
ggsave(file.path(me_out_dir, "Environment_ME_clusters.png"), p_env_me, width=6, height=5, dpi=300)

gge_long_me <- gge_long %>% mutate(Environment=as.character(Environment)) %>% left_join(env_me, by="Environment")

geno_me_means <- gge_long_me %>%
  group_by(Genotype, ME) %>%
  summarise(meanY = mean(Y, na.rm=TRUE), sdY=sd(Y, na.rm=TRUE), .groups="drop")
geno_me_rank <- geno_me_means %>%
  group_by(ME) %>%
  arrange(desc(meanY), .by_group=TRUE) %>%
  mutate(rank_ME_mean = row_number()) %>%
  ungroup()
write.csv(geno_me_rank, file.path(me_out_dir, "Genotype_ME_mean_performance.csv"), row.names=FALSE)

geno_pc <- geno_coords %>% transmute(Genotype=Genotype, PC1=V1, PC2=V3)
me_centers <- env_me %>%
  group_by(ME) %>%
  summarise(ME_PC1 = mean(PC1), ME_PC2 = mean(PC2), .groups="drop")
adapt_scores <- tidyr::crossing(geno_pc, me_centers) %>%
  mutate(me_norm = sqrt(ME_PC1^2 + ME_PC2^2),
         adapt_score = (PC1*ME_PC1 + PC2*ME_PC2)/me_norm) %>%
  select(Genotype, ME, adapt_score)
adapt_rank <- adapt_scores %>%
  group_by(ME) %>%
  arrange(desc(adapt_score), .by_group=TRUE) %>%
  mutate(rank_ME_adapt = row_number()) %>%
  ungroup()
write.csv(adapt_rank, file.path(me_out_dir, "Genotype_ME_adaptation_scores.csv"), row.names=FALSE)

aec_keep <- aec_scores %>%
  select(Genotype, GGE_AEC_MeanPerf, GGE_AEC_Stability, Stability_Rank)
full_ME_table <- geno_me_rank %>%
  full_join(adapt_rank, by=c("Genotype","ME")) %>%
  left_join(aec_keep, by="Genotype")
write.csv(full_ME_table, file.path(me_out_dir, "Genotype_ME_full_table.csv"), row.names=FALSE)

aec_plot_data <- aec_keep %>%
  mutate(MeanRank = dense_rank(desc(GGE_AEC_MeanPerf)),
         StabilityRank = dense_rank(GGE_AEC_Stability),
         SumRank = MeanRank + StabilityRank)
top_lab_overall <- aec_plot_data %>% arrange(SumRank) %>% slice_head(n=20)
p_mean_stab_overall <- ggplot(aec_plot_data,
                              aes(x = GGE_AEC_Stability,
                                  y = GGE_AEC_MeanPerf)) +
  geom_point(alpha = 0.4) +
  geom_point(data = top_lab_overall, color="red", alpha=0.8) +
  geom_text_repel(data = top_lab_overall, aes(label=Genotype), size=3, max.overlaps = Inf) +
  theme_classic() +
  labs(title="Overall Mean vs Stability",
       x="AEC Stability (lower = more stable)", y="AEC Mean Performance")
ggsave(file.path(me_out_dir, "Mean_vs_Stability_overall_AEC.png"),
       p_mean_stab_overall, width=7, height=6, dpi=300)

me_ms_data <- full_ME_table %>%
  filter(!is.na(ME)) %>%
  group_by(ME) %>%
  mutate(MeanRank_ME = dense_rank(desc(meanY)), SumRank_ME = MeanRank_ME + Stability_Rank) %>%
  ungroup()
top_lab_me <- me_ms_data %>%
  group_by(ME) %>%
  arrange(SumRank_ME, .by_group=TRUE) %>%
  slice_head(n=10) %>%
  ungroup()
p_mean_stab_ME <- ggplot(me_ms_data,
                         aes(x = GGE_AEC_Stability, y = meanY)) +
  geom_point(alpha = 0.35) +
  geom_point(data = top_lab_me, color="red", alpha=0.8) +
  geom_text_repel(data = top_lab_me, aes(label = Genotype), size=2.8, max.overlaps=Inf) +
  facet_wrap(~ ME, scales = "free_y") + theme_classic() +
  labs(title = "Mean Performance within ME vs Overall Stability",
       x = "AEC Stability (lower = more stable)", y = "Mean Trait Value within ME" )
ggsave(file.path(me_out_dir, "Mean_vs_Stability_by_ME.png"),
       p_mean_stab_ME, width=10, height=7, dpi=300)

top10_by_adapt <- full_ME_table %>% group_by(ME) %>% arrange(rank_ME_adapt, .by_group=TRUE) %>% slice_head(n=10) %>% ungroup()
top10_by_mean  <- full_ME_table %>% group_by(ME) %>% arrange(rank_ME_mean, .by_group=TRUE) %>% slice_head(n=10) %>% ungroup()
write.csv(top10_by_adapt, file.path(me_out_dir, "Top10_genotypes_by_adaptation_per_ME.csv"), row.names=FALSE)
write.csv(top10_by_mean, file.path(me_out_dir,  "Top10_genotypes_by_mean_per_ME.csv"), row.names=FALSE)

message("Analysis complete! All outputs in: ", normalizePath(main_output_dir))