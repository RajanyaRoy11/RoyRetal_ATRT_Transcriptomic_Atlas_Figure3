read_excel_allsheets <- function(filename, tibble = FALSE, specific_col = NULL, skip = 0) {
  library(readxl)
  sheets <- readxl::excel_sheets(filename)
  if (is.null(specific_col)) {
    x <- lapply(sheets, function(X) readxl::read_excel(filename, sheet = X, skip = skip))
  } else {
    x <- lapply(sheets, function(X) readxl::read_excel(filename, sheet = X, skip = skip)[[specific_col]])
  }
  if(!tibble) x <- lapply(x, as.data.frame)
  names(x) <- sheets
  return(x)
}

save_degs_sheetwise = function(degs, filename, path, order_by_log2fc = T){
  library(openxlsx)
  wb = createWorkbook()
  for (i in unique(degs$cluster)){
    sheet_name = paste0("C", i)
    addWorksheet(wb, sheet_name)
    cluster_markers = degs[degs$cluster == i,]
    if (order_by_log2fc) cluster_markers = cluster_markers[order(cluster_markers$avg_log2FC, decreasing = T), ]
    writeData(wb, sheet_name, cluster_markers, startCol = 1, rowNames = TRUE, colNames = TRUE)
  }
  saveWorkbook(wb, paste0(path, filename), overwrite = TRUE)
}

load_degs_sheetwise = function(filepath){
  library(openxlsx)
  wb = createWorkbook()
  for (i in unique(degs$cluster)){
    sheet_name = paste0("C", i)
    addWorksheet(wb, sheet_name)
    df = degs[degs$cluster == i,]
    writeData(wb, sheet_name, df, startCol = 1, rowNames = TRUE, colNames = TRUE)
  }
  saveWorkbook(wb, paste0(path, filename, ".xlsx"), overwrite = TRUE)
}

remove_point_in_str = function(str){
  return(gsub("[.]", "", str))
}

coerce_list_to_df_fill = function(x){ # use to coerce a list of vectors of different lengths
  max_length = length(x[[which.max(lengths(x))]])
  return(data.frame(lapply(x, function(y) c(y,rep(NA,max_length-length(y))))))
}

gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}

# changes the "ORF" in all gene symbols specifying open reading frames (ORFs) to lower case
orfs_low = function(gene_symbols){
  for (i in 1:length(gene_symbols)){
    if (grepl("^C.*ORF", gene_symbols[i])) {
      gene_symbols[i] = gsub("ORF", "orf", gene_symbols[i])
    }
  }
  return(gene_symbols)
}

copy_and_rename_files <- function(input_dir, output_dir) {
  library(fs)
  if (!dir_exists(output_dir)) {
    dir_create(output_dir)
  }
  subfolders <- dir_ls(input_dir, type = "directory")
  for (subfolder in subfolders) {
    infercnv_file <- file.path(subfolder, "infercnv.png")
    if (file_exists(infercnv_file)) {
      subfolder_name <- basename(subfolder)
      new_file_name <- paste0("infercnv_", subfolder_name, ".png")
      new_file_path <- file.path(output_dir, new_file_name)
      file_copy(infercnv_file, new_file_path)
      cat("Copied and renamed:", infercnv_file, "to", new_file_path, "\n")
    } else {
      cat("File not found:", infercnv_file, "\n")
    }
  }
}

# calculates a matrix of p-values for a given matrix of variables to be correlated
get_p_value_matrix <- function(mtx) {
  n = ncol(mtx)
  p_mat <- matrix(NA, n, n)
  colnames(p_mat) <- colnames(mtx); rownames(p_mat) <- colnames(mtx)
  for (i in 1:n) {
    for (j in 1:n) {
      if (i != j) {
        test <- cor.test(mtx[, i], mtx[, j])
        p_mat[i, j] <- test$p.value
      } else {
        p_mat[i, j] <- 0 # p values of diagonal
      }
    }
  }
  return(p_mat)
}


# -------------- functions for bulk data visualisation ----------------
normalize01 <- function(x){(x-min(x))/(max(x)-min(x))}

# function to calculate signature score (from Marta's analysis)
calculate_sign_score <- function(data.sign){
  mean.score.per.sample <- colMeans(data.sign) # calculate mean score per each sample on the normalized gene
  norm.score.per.sample <- normalize01(mean.score.per.sample) # normalize mean score between 0 and 1
  return(norm.score.per.sample)
}

correlate_age_vs_signature_expression_bulk = function(bulk_data, anno, sig_genes, sig_name = "_", by_subtype = NULL) {
  gene_subset_raw_bulk = na.omit(raw_bulk_data[sig_genes, ])
  if (nrow(gene_subset_raw_bulk) < length(sig_genes)) cat("Gene symbols not found: ", setdiff(sig_genes, rownames(gene_subset_raw_bulk)), "\n")
  scores_subset = calculate_sign_score(gene_subset_raw_bulk)
  scores_subset_anno = cbind(score = scores_subset, t(gene_subset_raw_bulk), anno)
  title = if (length(sig_genes) == 1) {paste(sig_genes, "expression")} else paste0("'", sig_name, "' signature expression")
  x_lab = "Age at resection"; y_lab = "Normalized mean score"
  library(ggpmisc)
  p1 = ggplot(scores_subset_anno, aes(x=age_at_diagnosis, y=score)) + geom_point(aes(color = molecular_subgroup)) + stat_poly_line(color = "grey35") + # line fit for all subtypes together
    stat_poly_eq(use_label(c("p", "R2")), label.x = "right") + theme_minimal() + labs(title = title, x = x_lab, y = y_lab) +
    theme(legend.title = element_blank(), text = element_text(size=10), panel.border = element_rect(fill=NA), 
          legend.spacing.y = unit(0.3, 'cm'), plot.title = element_text(vjust = 3, margin = margin(15)))
  p2 = ggplot(scores_subset_anno, aes(x=age_at_diagnosis, y=score, color = molecular_subgroup)) + geom_point() + stat_poly_line() + # line fit for each subtype
    stat_poly_eq(use_label(c("p", "R2")), label.x = "right") + theme_minimal() + labs(title = title, x = x_lab, y = y_lab) +
    theme(legend.title = element_blank(), text = element_text(size=10), panel.border = element_rect(fill=NA), 
          legend.spacing.y = unit(0.3, 'cm'), plot.title = element_text(vjust = 3, margin = margin(15)))
  p = if (is.null(by_subtype)) {p1} else if (by_subtype == "both") {p1 + p2} else p2
  return (p)
}

# to investigate subtypes vs. signature expression intensity
boxplot_subtypes_vs_signature_expression_bulk = function(bulk_data, anno, sig_genes, sig_name) {
  gene_subset_raw_bulk = na.omit(raw_bulk_data[sig_genes, ])
  if (nrow(gene_subset_raw_bulk) < length(sig_genes)) cat("Gene symbols not found: ", setdiff(sig_genes, rownames(gene_subset_raw_bulk)), "\n")
  scores_subset = calculate_sign_score(gene_subset_raw_bulk)
  scores_subset_anno = cbind(score = scores_subset, t(gene_subset_raw_bulk), anno)
  pairs_list <- expand.grid(unique(scores_subset_anno$molecular_subgroup), unique(scores_subset_anno$molecular_subgroup)); pairs_list = unique(t(apply(pairs_list[pairs_list[,1] != pairs_list[,2],], 1, sort)))
  pairs_list = lapply(seq_len(nrow(pairs_list)), function(i) unlist(list(pairs_list[i,])))
  return(ggplot(scores_subset_anno, aes(x = molecular_subgroup, y = score)) + geom_boxplot(aes(fill=molecular_subgroup)) + theme_minimal() + guides(fill = guide_legend(byrow=TRUE, ncol=1)) +
           theme(axis.text.x = element_blank(), legend.title = element_blank(), text = element_text(size=12), 
                 panel.border = element_rect(fill=NA), legend.spacing.y = unit(0.8, 'cm'), plot.title = element_text(vjust = 3, margin = margin(15))) + 
           labs(title = paste0("'", sig_name, "' signature expression"), y = "Normalized mean score", x = "") + 
           stat_compare_means(comparisons = pairs_list))
}
















