# MGUS Microbiome Immunological Escape Analysis
# Main Analysis Script

# Load required packages
required_packages <- c("phyloseq", "tidyverse", "vegan", "ggplot2", "corrplot", "ggrepel")
for(pkg in required_packages) {
  if(!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

# Main analysis function
run_mgus_analysis <- function() {
  cat("Starting MGUS Microbiome Immunological Escape Analysis...\n")
  
  # Load data
  cat("1. Loading data...\n")
  otu_table <- read.csv("data/otu_table_realistic.csv", row.names = 1)
  metadata <- read.csv("data/sample_metadata_realistic.csv", row.names = 1)
  taxonomy <- read.csv("data/taxonomy_realistic.csv", row.names = 1)
  
  # Create phyloseq object
  OTU <- otu_table(as.matrix(otu_table), taxa_are_rows = TRUE)
  TAX <- tax_table(as.matrix(taxonomy))
  SAM <- sample_data(metadata)
  physeq <- phyloseq(OTU, TAX, SAM)
  
  cat("   Samples:", nsamples(physeq), "Taxa:", ntaxa(physeq), "\n")
  
  # Preprocess data
  cat("2. Preprocessing data...\n")
  physeq_filt <- filter_taxa(physeq, function(x) sum(x > 5) > (0.2 * length(x)), TRUE)
  
  # Immunological escape analysis
  cat("3. Analyzing immunological escape...\n")
  physeq_rel <- transform_sample_counts(physeq_filt, function(x) x / sum(x))
  
  abund_matrix <- as.data.frame(t(otu_table(physeq_rel)))
  colnames(abund_matrix) <- tax_table(physeq_rel)[, "Genus"]
  host_data <- data.frame(sample_data(physeq_rel))
  
  mgus_samples <- host_data[host_data$MGUS_Status == "MGUS", ]
  healthy_samples <- host_data[host_data$MGUS_Status == "Healthy", ]
  
  mgus_abund <- abund_matrix[rownames(mgus_samples), ]
  healthy_abund <- abund_matrix[rownames(healthy_samples), ]
  
  mgus_corr <- cor(mgus_abund, mgus_samples$Antibody_Concentration, 
                   method = "spearman", use = "complete.obs")
  healthy_corr <- cor(healthy_abund, healthy_samples$Antibody_Concentration, 
                     method = "spearman", use = "complete.obs")
  
  escape_results <- data.frame(
    Genus = rownames(mgus_corr),
    MGUS_Correlation = mgus_corr[,1],
    Healthy_Correlation = healthy_corr[,1]
  )
  
  escape_results$Difference <- escape_results$MGUS_Correlation - escape_results$Healthy_Correlation
  escape_results$Escape_Magnitude <- abs(escape_results$Difference)
  escape_results$Escape_Direction <- ifelse(escape_results$Difference > 0, 
                                           "Enhanced in MGUS", "Reduced in MGUS")
  
  escape_results <- escape_results[order(escape_results$Escape_Magnitude, decreasing = TRUE), ]
  
  # Save results
  cat("4. Saving results...\n")
  write.csv(escape_results, "results/tables/escape_results.csv", row.names = FALSE)
  
  # Create visualizations
  cat("5. Creating visualizations...\n")
  
  # Top escape candidates plot
  top_candidates <- escape_results %>% head(15)
  p1 <- ggplot(top_candidates, 
               aes(x = reorder(Genus, Escape_Magnitude), y = Escape_Magnitude, 
                   fill = Escape_Direction)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_manual(values = c("Enhanced in MGUS" = "red3", "Reduced in MGUS" = "blue3")) +
    labs(title = "MGUS Immunological Escape Magnitude",
         x = "Bacterial Genus", y = "Escape Magnitude") +
    theme_bw()
  
  ggsave("results/figures/escape_magnitude.png", p1, width = 10, height = 8)
  
  # High-confidence candidates
  high_conf <- escape_results %>% filter(Escape_Magnitude > 0.7)
  if(nrow(high_conf) > 0) {
    p2 <- ggplot(high_conf, 
                 aes(x = Healthy_Correlation, y = MGUS_Correlation, 
                     color = Escape_Direction, label = Genus)) +
      geom_point(size = 4) +
      geom_text_repel(size = 3) +
      geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
      scale_color_manual(values = c("Enhanced in MGUS" = "red3", "Reduced in MGUS" = "blue3")) +
      labs(title = "Antibody Correlation Shifts in MGUS",
           x = "Healthy Correlation", y = "MGUS Correlation") +
      theme_bw()
    
    ggsave("results/figures/correlation_shifts.png", p2, width = 10, height = 8)
  }
  
  cat("✅ Analysis complete!\\n")
  cat("📊 High-confidence escape candidates:", nrow(high_conf), "\\n")
  
  return(escape_results)
}

# Run analysis
if (sys.nframe() == 0) {
  results <- run_mgus_analysis()
  print(head(results, 10))
}
