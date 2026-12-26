suppressPackageStartupMessages({
  library(curatedMetagenomicData)
  library(SummarizedExperiment)
  library(tidyverse)
})

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# 1. Fetch ZellerG_2014 cohort (taxonomy + MetaCyc pathways)
tax_se <- curatedMetagenomicData("ZellerG_2014.relative_abundance", dryrun = FALSE)[[1]]
pwy_se <- curatedMetagenomicData("ZellerG_2014.pathway_abundance", dryrun = FALSE)[[1]]

# 2. Extract and filter metadata (keep only control and CRC)
meta <- as.data.frame(colData(tax_se)) %>%
  rownames_to_column("sample_id") %>%
  filter(study_condition %in% c("control", "CRC")) %>%
  select(sample_id, study_condition, age, gender, BMI)

common_samples <- intersect(meta$sample_id, colnames(pwy_se))
meta <- meta %>% filter(sample_id %in% common_samples)

# 3. Extract matrices and remove unmapped/unintegrated rows from pathways
tax_mat <- as.data.frame(assay(tax_se)[, common_samples])
pwy_mat <- as.data.frame(assay(pwy_se)[, common_samples]) %>%
  rownames_to_column("pathway") %>%
  filter(!str_detect(pathway, "UNMAPPED|UNINTEGRATED|\\|")) %>%
  column_to_rownames("pathway")

# 4. Save clean tables
write.csv(meta, "data/processed/metadata.csv", row.names = FALSE)
write.csv(rownames_to_column(tax_mat, "feature"), "data/processed/taxonomy.csv", row.names = FALSE)
write.csv(rownames_to_column(pwy_mat, "feature"), "data/processed/pathways.csv", row.names = FALSE)

message("Saved ", nrow(meta), " samples (", nrow(tax_mat), " taxa, ", nrow(pwy_mat), " pathways).")