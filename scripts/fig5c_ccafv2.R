# Fig. 5c table: ccAFv2 on all ECs (threshold 0.4, include_g0 = FALSE). Environment: tanycyte.
# All groups are calculated; the figure uses control-diet NemobeKO values only.
# The plot was made in GraphPad from this table. Logbook 20260605.
source("R/setup.R"); library(ccAFv2)
options(future.globals.maxSize = 16 * 1024^3)
ec <- load_ec()
DefaultAssay(ec) <- "RNA"
obj <- PredictCellCycle(ec, threshold = 0.4, include_g0 = FALSE, do_sctransform = TRUE, assay = "SCT",
                        species = "mouse", gene_id = "symbol", spatial = FALSE)
tab <- as.data.frame(table(Annotation = obj$Annotation, ccAFv2 = obj$ccAFv2, new.ident = obj$new.ident)) %>%
  group_by(new.ident, Annotation) %>%
  mutate(Total_In_Cluster = sum(Freq),
         Percentage = if_else(Total_In_Cluster > 0, Freq / Total_In_Cluster * 100, 0)) %>% ungroup()
write.csv(tab, out("Fig5c_ccafv2_percentages_all_groups.csv"), row.names = FALSE)
fig_mice <- unique(obj$new.ident[obj$treatment == "Con" & obj$condition == "NemobeKO"])
write.csv(filter(tab, new.ident %in% fig_mice), out("Fig5c_ccafv2_percentages_ConNemobeKO.csv"), row.names = FALSE)
