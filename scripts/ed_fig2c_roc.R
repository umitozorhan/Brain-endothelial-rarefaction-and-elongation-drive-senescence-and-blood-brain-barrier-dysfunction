# ED2c, step 1 of 2: ROC of RNA change against proteomics significance. Environment: tanycyte. Logbook 20260928.
# Writes results/ED2c_roc_curve.csv and ED2c_roc_auc.csv; step 2 (the panel) is ed_fig2c_plot.R in scVelocity.
source("R/setup.R"); library(readr); library(pROC)
prot <- read_tsv(in_data("EC_Fl_vs_beKO_DE_genes_proteomics_unfiltered_181224_volcanoplot.tsv")) %>%
  separate_rows(Genes, sep = ";") %>% mutate(gene = trimws(Genes))
rna <- read_tsv(in_data("beKO_vs_Fl_DESeq2_Wald_de_genes_unfiltered.tsv")) %>% rename(gene = 1)
d <- inner_join(prot, rna, by = "gene") %>%
  filter(!is.na(p_val_adj), !is.na(avg_logFC), !is.na(`log2 (KO/WT)`)) %>%
  mutate(rna_magnitude_score = abs(avg_logFC) * -log10(pmax(p_val_adj, .Machine$double.xmin)),
         Prot_Sig = ifelse(!is.na(Significant) & Significant == "+", 1, 0))
r <- roc(d$Prot_Sig, d$rna_magnitude_score, quiet = TRUE)
cat("ROC AUC:", round(as.numeric(auc(r)), 3), "\n")  # Manuscript value: 0.662
# The panel is drawn by ed_fig2c_plot.R (environment scVelocity): Cairo, and so Arial, does not load in tanycyte.
write.csv(data.frame(FPR = 1 - r$specificities, TPR = r$sensitivities), out("ED2c_roc_curve.csv"), row.names = FALSE)
write.csv(data.frame(AUC = as.numeric(auc(r)), n_genes = nrow(d), n_prot_significant = sum(d$Prot_Sig)),
          out("ED2c_roc_auc.csv"), row.names = FALSE)
