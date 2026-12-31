library(Seurat); library(dplyr); library(stringr); library(tidyr); library(ggplot2); library(openxlsx)

group_raw_order <- c("HC","KD","JIA","SLE","Uncategorized","Protein_homeostasis","TBK1_IRF3",
                     "Cytoskeleton_and_small_GTPase","Negative_regulation_of_IFN-I","Inborn_errors_of_cell_death",
                     "Immune_metabolic","Inflammasome_IL-1β","Arachidonic acid metabolism",
                     "Endolysosomal_nucleic_acid_sensing","Ca2+_flux-PLC","Osteoclast function","NFKB pathway")
subcol <- c("Mono0","DC0","pDC","LDG","Basophil","B0","Plasma0","NnCD4T0","Naive CD4 T","Naive CD8 T","NnCD8T0","UTC0","NK0")

gene_list <- list(
  "NFKB pathway" = c("TNFAIP3", "IRAK2", "NOD2", "RELA","IL1R1","TLR1"),
  "Uncategorized" = c("ADA2", "ELF4", "CSF3R", "STAT4"),
  "Osteoclast function" = c("ACP5", "OGFRL1"),
  "Ca2+_flux-PLC" = c("PLCG2", "PLCG1"),
  "Endolysosomal_nucleic_acid_sensing" = c("UNC93B1", "TLR8", "TLR7","PLD4", "TRAF3"),
  "Arachidonic acid metabolism" = c("TBXAS1"),
  "Inflammasome_IL-1β" = c("NLRC4", "NLRP3", "PSTPIP1", "CDC42", "LPIN2"),
  "Immune_metabolic" = c("LACC1", "SLC7A7"),
  "PP" = c("polygenic"),
  "HC" = c("wide-type"),
  "Inborn_errors_of_cell_death" = c("RIPK1", "TNFRSF1A", "OTULIN", "RNF31"),
  "Negative_regulation_of_IFN-I" = c("ISG15", "USP18", "SOCS1"),
  "Cytoskeleton_and_small_GTPase" = c("GNAI2", "KRAS"),
  "TBK1_IRF3" = c("STING", "TREX1", "IFIH1", "COPA"),
  "Protein_homeostasis" = c("UBA1", "PSMD12"))

disease_colors <- c(
  "HC" = "gray85",
  "KD" = "#1976D2", "JIA" = "#7F7FD5", "SLE" = "#998EC3",
  "Uncategorized" = "#B07AA1",
  "Protein_homeostasis" = "#DC9497",
  "TBK1_IRF3" = "#9D7660",
  "Cytoskeleton_and_small_GTPase" = "#BAB0AC",
  "Negative_regulation_of_IFN-I" = "#76B7B2",
  "Inborn_errors_of_cell_death" = "#F28E2B",
  "Immune_metabolic" = "#EDC948",
  "Inflammasome_IL-1β" = "#8A9FD1",
  "Arachidonic acid metabolism" = "#61BADA",
  "Endolysosomal_nucleic_acid_sensing" = "#D37295",
  "Ca2+_flux-PLC" = "#A0CBE8",
  "Osteoclast function" = "#FABFD2",
  "NFKB pathway" = "#FFBE7D")

in_rds   <- "E:/AID cohort/code/result/PBMC1.rds"
out_rds  <- "E:/AID cohort/code/CellAnnotation/Level2_condition_stack_input.rds"
out_xlsx <- "E:/AID cohort/code/CellAnnotation/Level2_condition_stack_prop.xlsx"
pbmc1 <- readRDS(in_rds)

gene_map <- stack(gene_list)
colnames(gene_map) <- c("gene", "condition0")
pbmc1$condition0 <- gene_map$condition0[match(pbmc1$gene, gene_map$gene)]
pbmc1@meta.data <- pbmc1@meta.data %>% mutate(
  condition = case_when(
    str_detect(samples, "SLE") ~ "SLE",
    str_detect(samples, "JIA") ~ "JIA",
    str_detect(samples, "KD") ~ "KD",
    str_detect(samples, "HC") ~ "HC",
    TRUE ~ condition0))
print(table(pbmc1$condition, useNA = "ifany"))

df <- data.frame(Level2 = as.character(pbmc1$Level2), Group = as.character(pbmc1$condition), stringsAsFactors = FALSE)
n_drop <- sum(is.na(df$Level2) | is.na(df$Group) | !df$Group %in% group_raw_order)
df <- df[!is.na(df$Level2) & !is.na(df$Group) & df$Group %in% group_raw_order, ]

lv2 <- unique(df$Level2)
ord <- unlist(lapply(subcol, function(p) sort(lv2[startsWith(lv2, p)])))
ord <- c(ord, sort(setdiff(lv2, ord)))
lin <- vapply(ord, function(x) { hit <- subcol[startsWith(x, subcol)]; if (length(hit)) hit[1] else x }, character(1))

tab <- as.data.frame(table(df$Level2, df$Group), stringsAsFactors = FALSE)
colnames(tab) <- c("Level2", "Group", "n")
tab$prop <- ave(tab$n, tab$Level2, FUN = function(x) x / sum(x))
tab$Level2 <- factor(tab$Level2, levels = ord)
tab$Group <- factor(tab$Group, levels = group_raw_order)
tab <- tab[order(tab$Level2, tab$Group), ]

stack_input <- list(tab = tab, ord = ord, lin = lin, n_drop = n_drop, group_order = group_raw_order)
saveRDS(stack_input, out_rds)
print(dim(tab)); print(n_drop)
print(range(tapply(tab$prop, tab$Level2, sum)))

wide <- tab %>% select(Level2, Group, prop) %>% pivot_wider(names_from = Group, values_from = prop)
wide <- wide[match(ord, as.character(wide$Level2)), c("Level2", group_raw_order)]
wide <- data.frame(Level2 = as.character(wide$Level2), wide[, group_raw_order], check.names = FALSE)

wb <- createWorkbook()
addWorksheet(wb, "prop_wide")
writeData(wb, "prop_wide", wide)
addWorksheet(wb, "prop_long")
writeData(wb, "prop_long", data.frame(Level2 = as.character(tab$Level2), Group = as.character(tab$Group),
                                      n = tab$n, prop = tab$prop))
addWorksheet(wb, "order")
writeData(wb, "order", data.frame(Level2 = ord, lineage = lin))
saveWorkbook(wb, out_xlsx, overwrite = TRUE)

######Level 2 stacked composition across conditions
#' Stacked bars of Level 2 subclusters (x, ordered by lineage then cluster number) showing the fraction
#' of each subcluster's cells contributed by each of the 17 groups, so every bar sums to 1.
#' Axis labels keep the prefix before the first underscore, levels without one stay full.
#' @param prep list(tab, ord, lin, n_drop, group_order); value "prop" or "count"; colors named fill vector
#' @return list($plot, $table, $order, $n_drop)
 
plot_level2_condition_stack <- function(prep, value = c("prop", "count"), line_color = "#4472C4",
                                        reverse_stack = TRUE, colors = disease_colors) {
  value <- match.arg(value)
  tab <- prep$tab; ord <- prep$ord; lin <- prep$lin
  bnd <- which(lin[-1] != lin[-length(lin)]) + 0.5
  miss <- setdiff(prep$group_order, names(colors))
  if (length(miss)) stop("missing colors for: ", paste(miss, collapse = ", "))
  
  lab_map <- setNames(ifelse(grepl("_", ord, fixed = TRUE), sub("_.*$", "", ord), ord), ord)
  print(sum(duplicated(lab_map)))
  
  p <- ggplot(tab, aes(Level2, .data[[value]], fill = Group)) +
    geom_col(width = 0.85, position = position_stack(reverse = reverse_stack)) +
    geom_vline(xintercept = bnd, linetype = "dashed", linewidth = 0.3, colour = line_color) +
    scale_fill_manual(values = colors) +
    scale_x_discrete(labels = lab_map) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = NULL, y = if (value == "prop") "Proportion of cells" else "Number of cells") +
    theme_classic(base_size = 10) +
    theme(legend.title = element_blank(),
          legend.key.size = unit(0.22, "cm"),
          legend.key.width = unit(0.28, "cm"),
          legend.key.height = unit(0.22, "cm"),
          legend.text = element_text(size = 6.5),
          legend.spacing.y = unit(0.02, "cm"),
          legend.margin = margin(0, 0, 0, 0),
          axis.text = element_text(colour = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
          axis.ticks.x = element_blank())
  list(plot = p, table = tab, order = data.frame(Level2 = ord, lineage = lin, label = lab_map), n_drop = prep$n_drop)
}

res_stack <- plot_level2_condition_stack(stack_input)
res_stack$plot

