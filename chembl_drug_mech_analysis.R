#Read data from CheEMBL
library(readr)
Drug_mechanism <- read_csv("E:/EMBL_DTC_2026/Drug_mechanism.csv")
View(Drug_mechanism)

dim(Drug_mechanism)
Drug_mechanism <- read_delim(
  "E:/EMBL_DTC_2026/Drug_mechanism.csv",
  delim= ";",
  col_names = TRUE,
  trim_ws=(TRUE)
)
View(Drug_mechanism)
head(Drug_mechanism)


#A
#Build a clean table with one row per (parent molecule, target) pair
drugs_per_target <- Drug_mechanism %>%
  filter(!is.na(`Parent Molecule ChEMBL ID...1`),
         !is.na(`Target ChEMBL ID`)) %>%
  distinct(`Parent Molecule ChEMBL ID...1`,
           `Target ChEMBL ID`,
           `Target Name`) %>%
  #Count how many distinct parent molecules hit each target
  count(`Target ChEMBL ID`, `Target Name`, name = "n_drugs") %>%
  arrange(desc(n_drugs))

#Select Top 10 drugs 
head(drugs_per_target, 10)

#Plot top 20 targets by number of drugs
top_targets <- drugs_per_target %>%
  slice_max(n_drugs, n = 20)

ggplot(top_targets,
       aes(x = reorder(`Target Name`, n_drugs), y = n_drugs)) +
  geom_col(fill = "purple") +
  coord_flip() +
  xlab("Target") +
  ylab("Number of parent drugs") +
  theme_minimal()

#B Filter towrds T-cell related targets
library(stringr)

tcell_keywords <- c("CD3", "CD4", "CD8", "CD28",
                    "CTLA", "PD-1", "PD1", "PD-L1", "PDL1",
                    "INTERLEUKIN", "IL-2", "IL2", "IL-7", "IL7")

mech_tcell <- Drug_mechanism %>%
  filter(!is.na(`Target Name`)) %>%
  filter(
    str_detect(toupper(`Target Name`),
               paste(tcell_keywords, collapse = "|"))
  )

# Quick check of unique targets
unique(mech_tcell$`Target Name`)
dim(mech_tcell)


#C-  Distribution of action types for (roughly) T‑cell‑related targets
#filter only acc to action type and target type
mech_tcell_clean <- mech_tcell %>%
  filter(!is.na(`Action Type`),
         !is.na(`Target Type`)) %>%
  mutate(
    action_type = toupper(`Action Type`),
    target_type = `Target Type`
  )
#count the number
mech_tcell_counts <- mech_tcell_clean %>%
  count(target_type, action_type, name = "n")

#plot Target type against the proportion of mehcanism based on type of action
ggplot(mech_tcell_counts,
       aes(x = target_type, y = n, fill = action_type)) +
  geom_col(position = "fill") +
  ylab("Proportion of mechanisms") +
  xlab("Target type (T‑cell related)") +
  labs(fill = "Action type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))