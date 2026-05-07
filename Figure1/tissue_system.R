tissue <- c(
  "Adrenal Gland", "AGM", "Bladder", "Bone", "Bone marrow", "Brain", "Breast",
  "Calvaria", "Epidermis", "Esophagus", "Eye", "Fat", "Gonad female", "Gonad male",
  "Gut", "Head", "Head and neck", "Head upperTrunk", "Heart", "Kidney", "Limb",
  "Limb viscera", "Liver", "Long bone", "Lung", "Lymph node", "Mammary", "Muscle",
  "Nasopharynx", "Oral", "Ovarian", "Pancreas", "Pregnancy-associated tissues",
  "Prostate", "Salivary gland", "Skin", "Spleen", "Stomach", "Testis", "Thymus",
  "Thyroid", "Tongue", "Trachea", "Trunk", "Uterus", "Vasculature", "Viscera",
  "Viscera lowerTrunk"
)

system_class <- list(
  `Nervous system` = c("Brain"),
  `Circulatory system` = c("Heart", "Vasculature", "Bone marrow"),
  `Respiratory system` = c("Lung", "Trachea", "Nasopharynx"),
  `Digestive system` = c("Liver", "Gut", "Stomach", "Esophagus", "Pancreas"),
  `Urinary system` = c("Kidney", "Bladder"),
  `Immune system` = c("Thymus", "Spleen", "Lymph node"),
  `Integumentary system` = c("Skin", "Epidermis"),
  `Endocrine system` = c("Adrenal Gland", "Thyroid"),
  `Reproductive system` = c("Ovarian", "Uterus", "Testis", "Gonad male", "Gonad female", "Prostate", "Mammary","Breast", "Pregnancy-associated tissues"),
  `Musculoskeletal system` = c("Muscle", "Bone", "Long bone", "Calvaria", "Limb", "Limb viscera"),
  `Oral/Head-Neck` = c("Oral", "Salivary gland", "Tongue", "Head", "Head and neck", "Head upperTrunk", "Eye"),
  `Other/Trunk/Viscera` = c("Trunk", "Viscera", "Viscera lowerTrunk", "AGM", "Fat")
)

library(dplyr)

tissue_df <- data.frame(tissue = tissue, stringsAsFactors = FALSE) %>%
  rowwise() %>%
  mutate(system = names(Filter(function(sys_list) tissue %in% sys_list, system_class))[1]) %>%
  ungroup()

tissue_df$system[is.na(tissue_df$system)] <- "Unclassified"

# import csv
write.csv(tissue_df, "tissue_system_classification.csv", row.names = FALSE)

