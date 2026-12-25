# ============================================================
# Bulk Transcriptome Analysis Pipeline for Cancer
# Author: Anonymous
# Date: 2026
# ============================================================
rm(list = ls())
options(stringsAsFactors = FALSE)
options(BioC_mirror = "https://mirrors.ustc.edu.cn/bioc/")
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))

# -------------------------- PARAMETER AREA (MODIFY ME) --------------------------
project_name  <- "CancerBulkRNA"
data_source   <- "TCGA" # TCGA or GEO
tcga_project  <- "TCGA-LIHC"
geo_accession <- "GSEXXXX"

# Analysis cutoffs
logFC_cut     <- 1
p_cut         <- 0.05
logFC_cut2    <- 2
p_cut2        <- 0.01

# Survival
surv_time_col <- "time"
surv_status_col <- "status"
lasso_nfolds  <- 5

# WGCNA
wgcna_minModuleSize <- 50
wgcna_mergeThres    <- 0.1

# Output folder
out_dir <- file.path(getwd(), "output")
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
# --------------------------------------------------------------------------------

# -------------------------- Load Packages --------------------------
load_pkgs <- function(pkgs){
  for(p in pkgs){
    if(!require(p, quietly = TRUE, character.only = TRUE)){
      stop(sprintf("Package %s not installed", p))
    }
  }
}
pkgs_cran <- c("tidyverse","pheatmap","ggpubr","ggthemes","ggsci","ggrepel",
               "survival","survminer","glmnet","ROCR","pROC","timeROC",
               "corrplot","VennDiagram","FactoMineR","factoextra","e1071",
               "preprocessCore","data.table")
pkgs_bio  <- c("TCGAbiolinks","SummarizedExperiment","limma","clusterProfiler",
               "org.Hs.eg.db","GSVA","ConsensusClusterPlus","WGCNA","maftools","GEOquery")
load_pkgs(pkgs_cran)
load_pkgs(pkgs_bio)

# ============================================================
# SECTION 1: TCGA Data Download & Preprocessing (STAR-counts)
# ============================================================
run_tcga_download <- FALSE
if(run_tcga_download & data_source == "TCGA"){
  query <- GDCquery(
    project = tcga_project,
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts"
  )
  GDCdownload(query, files.per.chunk = 50)
  se <- GDCprepare(query, save = TRUE, save.filename = file.path(out_dir, paste0(project_name,"_raw.rdata")))
  
  # Separate mRNA / lncRNA
  rowinfo <- rowData(se)
  se_mrna <- se[rowinfo$gene_type == "protein_coding", ]
  se_lnc  <- se[rowinfo$gene_type == "lncRNA", ]
  
  # mRNA matrix
  expr_counts_mrna <- assay(se_mrna, "unstranded")
  expr_fpkm_mrna   <- assay(se_mrna, "fpkm_unstrand")
  symbol_mrna      <- rowData(se_mrna)$gene_name
  
  # Remove duplicate gene symbol, keep max mean expression
  dedup_gene <- function(mat, sym){
    df <- as.data.frame(mat) %>%
      mutate(symbol = sym, mean_exp = rowMeans(., na.rm=TRUE)) %>%
      arrange(desc(mean_exp)) %>%
      distinct(symbol, .keep_all = TRUE) %>%
      select(-mean_exp) %>%
      column_to_rownames("symbol")
    return(df)
  }
  mat_counts_mrna <- dedup_gene(expr_counts_mrna, symbol_mrna)
  mat_fpkm_mrna   <- dedup_gene(expr_fpkm_mrna, symbol_mrna)
  
  # log2 transform function
  log2_norm <- function(mat){
    qx <- quantile(mat, c(0,0.25,0.5,0.75,0.99,1), na.rm=TRUE)
    flag <- (qx[5]>100) || (qx[6]-qx[1]>50 && qx[2]>0) || (qx[2]>0 & qx[2]<1 & qx[4]>1 & qx[4]<2)
    if(flag){
      mat[mat <= 0] <- NA
      mat <- log2(mat)
      cat("log2 transformed\n")
    }else{
      cat("No log2 needed\n")
    }
    mat <- na.omit(mat)
    return(mat)
  }
  mat_counts_mrna_log <- log2_norm(mat_counts_mrna)
  mat_fpkm_mrna_log   <- log2_norm(mat_fpkm_mrna)
  
  write.table(mat_counts_mrna_log, file.path(out_dir,"TCGA_mRNA_counts_log.txt"), sep="\t", row.names=TRUE, col.names=NA, quote=F)
  write.table(mat_fpkm_mrna_log,   file.path(out_dir,"TCGA_mRNA_fpkm_log.txt"), sep="\t", row.names=TRUE, col.names=NA, quote=F)
  
  # Clinical
  clin_raw <- GDCquery_clinic(tcga_project)
  write.table(clin_raw, file.path(out_dir,"TCGA_clinical_raw.txt"), sep="\t", row.names=TRUE, col.names=NA, quote=F)
}

# ============================================================
# SECTION 2: GEO Data Import & Preprocessing
# ============================================================
run_geo_import <- FALSE
if(run_geo_import & data_source == "GEO"){
  gset <- getGEO(geo_accession, destdir = out_dir, AnnotGPL = F, getGPL = F)
  gset <- gset[[1]]
  mat_raw <- exprs(gset)
  pd_raw  <- pData(gset)
  
  # Group: USER MUST MODIFY the pattern matching
  pd_raw$group <- ifelse(str_detect(pd_raw$title, "tumor"), "tumor", "normal")
  pd_raw$group <- factor(pd_raw$group, levels = c("normal","tumor"))
  
  # Normalization
  mat_norm <- normalizeBetweenArrays(mat_raw)
  mat_log  <- log2_norm(mat_norm)
  
  write.table(mat_log, file.path(out_dir, paste0(geo_accession,"_expr_log.txt")), sep="\t", row.names=T, col.names=NA, quote=F)
  write.table(pd_raw,  file.path(out_dir, paste0(geo_accession,"_pd.txt")), sep="\t", row.names=T, col.names=NA, quote=F)
}

# ============================================================
# SECTION 3: Merge TCGA + GEO & ComBat batch correction
# ============================================================
run_combat_merge <- FALSE
if(run_combat_merge){
  library(sva)
  # User prepare two matrices with same rownames(gene symbol)
  mat_tcga <- read.delim(file.path(out_dir,"TCGA_mRNA_fpkm_log.txt"), row.names=1, check.names=F)
  mat_geo  <- read.delim(file.path(out_dir,"GSEXXXX_expr_log.txt"), row.names=1, check.names=F)
  
  common_gene <- intersect(rownames(mat_tcga), rownames(mat_geo))
  mat_tcga <- mat_tcga[common_gene, , drop=F]
  mat_geo  <- mat_geo[common_gene, , drop=F]
  
  mat_comb0 <- cbind(mat_tcga, mat_geo)
  batch_info <- data.frame(
    sample = colnames(mat_comb0),
    batch  = c(rep("TCGA",ncol(mat_tcga)), rep("GEO",ncol(mat_geo)))
  )
  mod <- model.matrix(~1, data = batch_info)
  mat_combat <- ComBat(dat = mat_comb0, batch = batch_info$batch, mod = mod, par.prior = TRUE)
  
  write.table(mat_combat, file.path(out_dir,"merged_combat_expr.txt"), sep="\t", row.names=T, col.names=NA, quote=F)
  
  # PCA before / after combat
  pca_plot_fun <- function(mat, batchdf, titletext){
    pca_dat <- as.data.frame(t(mat))
    pca <- PCA(pca_dat, graph=F)
    p <- fviz_pca_ind(pca, geom.ind="point", col.ind=batchdf$batch, addEllipses=T, legend.title="Batch") + ggtitle(titletext)
    return(p)
  }
  p1 <- pca_plot_fun(mat_comb0, batch_info, "Before ComBat")
  p2 <- pca_plot_fun(mat_combat, batch_info, "After ComBat")
  ggsave(file.path(out_dir,"pca_batch.pdf"), gridExtra::grid.arrange(p1,p2,nrow=1), width=12, height=5)
}

# ============================================================
# SECTION 4: Differential Expression (limma)
# ============================================================
run_deg <- FALSE
if(run_deg){
  mat <- read.delim(file.path(out_dir,"merged_combat_expr.txt"), row.names=1, check.names=F)
  clin <- read.delim(file.path(out_dir,"sample_group.txt"), row.names=1, check.names=F)
  # Ensure sample order match
  mat <- mat[, intersect(colnames(mat), rownames(clin))]
  clin <- clin[colnames(mat), ]
  stopifnot(identical(colnames(mat), rownames(clin)))
  
  group <- factor(clin$group, levels = c("normal","tumor"))
  design <- model.matrix(~ group)
  fit <- lmFit(mat, design)
  fit <- eBayes(fit)
  deg <- topTable(fit, coef=2, number=Inf)
  
  # Label up / down / stable
  deg <- deg %>% rownames_to_column("gene")
  deg <- deg %>% mutate(
    change = case_when(
      P.Value < p_cut & logFC > logFC_cut ~ "up",
      P.Value < p_cut & logFC < -logFC_cut ~ "down",
      TRUE ~ "stable"
    ),
    logP = -log10(P.Value)
  )
  
  write.table(deg, file.path(out_dir,"deg_result.txt"), sep="\t", row.names=F, col.names=NA, quote=F)
  
  # Volcano plot
  p_vol <- ggplot(deg, aes(x=logFC, y=logP, color=change)) +
    geom_point(alpha=0.6, size=1.5) +
    geom_vline(xintercept = c(-logFC_cut, logFC_cut), lty=2) +
    geom_hline(yintercept = -log10(p_cut), lty=2) +
    scale_color_manual(values = c("down"="#377eb8","stable"="gray60","up"="#e41a1c")) +
    theme_bw() + theme(panel.grid = element_blank())
  ggsave(file.path(out_dir,"volcano.pdf"), p_vol, width=6, height=5)
  
  # Heatmap for DEG
  deg_sig <- deg %>% filter(change != "stable") %>% pull(gene)
  mat_sig <- mat[deg_sig, ]
  anno_col <- data.frame(group = group)
  rownames(anno_col) <- colnames(mat_sig)
  pheatmap(mat_sig, scale="row", annotation_col = anno_col, show_rownames=F, show_colnames=F,
           color = colorRampPalette(c("navy","white","red"))(50),
           filename = file.path(out_dir,"deg_heatmap.pdf"))
}

# ============================================================
# SECTION 5: Enrichment: GO / KEGG / GSEA
# ============================================================
run_enrich <- FALSE
if(run_enrich){
  deg <- read.delim(file.path(out_dir,"deg_result.txt"), sep="\t")
  deg_sig <- deg %>% filter(P.Value < p_cut)
  id_map <- bitr(deg_sig$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  deg_sig <- inner_join(deg_sig, id_map, by=c("gene"="SYMBOL"))
  
  # GO
  ego <- enrichGO(gene = deg_sig$ENTREZID, OrgDb = org.Hs.eg.db, ont="all",
                  pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.05, readable=T)
  write.table(ego@result, file.path(out_dir,"go_enrich.txt"), sep="\t", row.names=F, quote=F)
  ggsave(file.path(out_dir,"go_bar.pdf"), barplot(ego, showCategory=6, split="ONTOLOGY"))
  
  # KEGG
  kk <- enrichKEGG(gene=deg_sig$ENTREZID, organism="hsa", pvalueCutoff=0.05, qvalueCutoff=0.05)
  write.table(kk@result, file.path(out_dir,"kegg_enrich.txt"), sep="\t", row.names=F, quote=F)
  ggsave(file.path(out_dir,"kegg_bar.pdf"), barplot(kk, showCategory=15))
  
  # GSEA: user prepare GMT
  gmt <- read.gmt("msigdb_h.all.v7.5.1.entrez.gmt")
  geneList <- deg$logFC
  names(geneList) <- id_map$ENTREZID[match(deg$gene, id_map$SYMBOL)]
  geneList <- sort(geneList, decreasing = TRUE)
  gsea_res <- GSEA(geneList, TERM2GENE = gmt, pvalueCutoff=0.05, minGSSize=20, maxGSSize=1000, eps=0)
  write.table(gsea_res@result, file.path(out_dir,"gsea_result.txt"), sep="\t", row.names=F, quote=F)
  ggsave(file.path(out_dir,"gsea_dot.pdf"), dotplot(gsea_res, showCategory=10, split=".sign"))
}

# ============================================================
# SECTION 6: Survival: Univariate Cox, KM, LASSO-Cox
# ============================================================
run_survival <- FALSE
if(run_survival){
  surv_dat <- read.delim(file.path(out_dir,"survival_expr_clin.txt"), sep="\t", row.names=1)
  # Univariate Cox
  gene_cols <- setdiff(colnames(surv_dat), c(surv_time_col, surv_status_col))
  uni_formulas <- lapply(gene_cols, function(g) as.formula(sprintf("Surv(%s, %s) ~ %s", surv_time_col, surv_status_col, g)))
  uni_cox_list <- lapply(uni_formulas, function(f) coxph(f, data = surv_dat))
  uni_res <- map_dfr(uni_cox_list, function(m){
    s <- summary(m)
    tibble(
      gene = as.character(m$formula)[3],
      HR = s$coef[2],
      HR_low = s$conf.int[,"lower .95"],
      HR_high = s$conf.int[,"upper .95"],
      pval = s$wald["pvalue"]
    )
  })
  write.table(uni_res, file.path(out_dir,"univariate_cox.txt"), sep="\t", row.names=F, quote=F)
  
  # LASSO Cox
  xmat <- as.matrix(surv_dat[, gene_cols])
  ysurv <- Surv(surv_dat[[surv_time_col]], surv_dat[[surv_status_col]])
  set.seed(133)
  fit_lasso <- glmnet(xmat, ysurv, family="cox", alpha=1, maxit=1000)
  cvfit <- cv.glmnet(xmat, ysurv, family="cox", nfolds=lasso_nfolds, type.measure="deviance")
  lambda_opt <- cvfit$lambda.min
  coef_lasso <- coef(fit_lasso, s = lambda_opt)
  idx_nonzero <- which(coef_lasso != 0)
  lasso_genes <- rownames(coef_lasso)[idx_nonzero]
  lasso_coef <- coef_lasso[idx_nonzero]
  lasso_coef_df <- data.frame(gene=lasso_genes, coef=lasso_coef)
  write.table(lasso_coef_df, file.path(out_dir,"lasso_coef.txt"), sep="\t", row.names=F, quote=F)
  
  # RiskScore
  risk_mat <- surv_dat[, lasso_genes, drop=F]
  riskScore <- apply(risk_mat, 1, function(v) sum(v * lasso_coef))
  surv_dat$riskScore <- riskScore
  surv_dat$riskGroup <- ifelse(riskScore > median(riskScore), "High","Low")
  
  # KM for risk group
  fit_km <- survfit(Surv(time, status) ~ riskGroup, data=surv_dat)
  p_km <- ggsurvplot(fit_km, data=surv_dat, pval=T, palette="jco", conf.int=T, legend.labs=c("Low","High"))
  ggsave(file.path(out_dir,"lasso_km.pdf"), p_km$plot, width=5, height=4)
  
  # Time-dependent ROC
  library(timeROC)
  roc_obj <- timeROC(T=surv_dat[[surv_time_col]], delta=surv_dat[[surv_status_col]], marker=surv_dat$riskScore,
                     cause=1, weighting="aalen", times=c(12,36,60))
  pdf(file.path(out_dir,"timeROC.pdf"))
  plot(roc_obj, time=12, col="red", lwd=2)
  plot(roc_obj, time=36, col="blue", add=TRUE, lwd=2)
  plot(roc_obj, time=60, col="darkgreen", add=TRUE, lwd=2)
  legend("bottomright",
         paste0(c("12m","36m","60m")," AUC: ", round(roc_obj$AUC,3)),
         col=c("red","blue","darkgreen"), lty=1, lwd=2)
  dev.off()
  write.table(surv_dat, file.path(out_dir,"lasso_risk_result.txt"), sep="\t", row.names=T, col.names=NA, quote=F)
}

# ============================================================
# SECTION 7: Immune Infiltration (ssGSEA, ESTIMATE, CIBERSORT skeleton)
# ============================================================
run_immune <- FALSE
if(run_immune){
  mat <- read.delim(file.path(out_dir,"expr_matrix.txt"), row.names=1, check.names=F)
  mat <- as.matrix(mat)
  # ssGSEA: user provide signature list
  sig_list <- readRDS("immune_signature_list.rds")
  gsvapar <- gsvaParam(mat, sig_list, maxDiff = TRUE)
  ssgesa_score <- gsva(gsvapar)
  write.table(ssgesa_score, file.path(out_dir,"ssgsea_score.txt"), sep="\t", row.names=T, col.names=NA, quote=F)
  
  # ESTIMATE: user prepare GCT file following estimate official guide
  # CIBERSORT: source("CIBERSORT.R") + LM22.txt, not included here
}

# ============================================================
# SECTION 8: Consensus Clustering (ConsensusClusterPlus)
# ============================================================
run_consensus_cluster <- FALSE
if(run_consensus_cluster){
  mat <- read.delim(file.path(out_dir,"cluster_gene_expr.txt"), row.names=1, check.names=F)
  mat <- as.matrix(mat)
  mat <- sweep(mat, 1, apply(mat,1,median,na.rm=T))
  set.seed(1)
  res_ccp <- ConsensusClusterPlus(
    mat, maxK=9, reps=50, pItem=0.8, pFeature=1,
    title = file.path(out_dir,"ccp_out"), clusterAlg="hc", distance="pearson", seed=1, plot="pdf"
  )
  cluster_label <- res_ccp[[2]]$consensusClass
  cluster_df <- data.frame(sample=names(cluster_label), cluster=cluster_label)
  write.table(cluster_df, file.path(out_dir,"consensus_cluster_label.txt"), sep="\t", row.names=F, quote=F)
}

# ============================================================
# SECTION 9: WGCNA
# ============================================================
run_wgcna <- FALSE
if(run_wgcna){
  mat <- read.delim(file.path(out_dir,"wgcna_expr.txt"), row.names=1, check.names=F)
  datExpr0 <- t(mat) %>% as.data.frame()
  gsg <- goodSamplesGenes(datExpr0, verbose=0)
  if(!gsg$allOK){
    datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes]
  }
  # soft threshold
  powers <- 1:20
  sft <- pickSoftThreshold(datExpr0, powerVector = powers, verbose=0)
  softPower <- sft$powerEstimate
  adj <- adjacency(datExpr0, power = softPower)
  TOM <- TOMsimilarity(adj)
  dissTOM <- 1-TOM
  geneTree <- hclust(as.dist(dissTOM), method="average")
  dynamicMods <- cutreeDynamic(dendro = geneTree, distM = dissTOM, deepSplit=2, pamRespectsDendro=F, minModuleSize = wgcna_minModuleSize)
  dynamicColors <- labels2colors(dynamicMods)
  # merge similar module
  MEList <- moduleEigengenes(datExpr0, colors=dynamicColors)
  MEs <- MEList$eigengenes
  MEDiss <- 1-cor(MEs)
  METree <- hclust(as.dist(MEDiss), method="average")
  merge <- mergeCloseModules(datExpr0, dynamicColors, cutHeight = wgcna_mergeThres, verbose=0)
  mergedColors <- merge$colors
  mergedMEs <- merge$newMEs
  moduleColors <- mergedColors
  # module-trait correlation, user prepare datTraits
  datTraits <- read.delim(file.path(out_dir,"wgcna_trait.txt"), row.names=1)
  stopifnot(identical(rownames(datTraits), rownames(datExpr0)))
  MEs <- orderMEs(mergedMEs)
  modTraitCor <- cor(MEs, datTraits, use="p")
  modTraitP <- corPvalueStudent(modTraitCor, nSamples = nrow(datExpr0))
  write.table(modTraitCor, file.path(out_dir,"wgcna_module_trait_cor.txt"), sep="\t", quote=F)
  write.table(modTraitP,  file.path(out_dir,"wgcna_module_trait_p.txt"), sep="\t", quote=F)
}

# ============================================================
# SECTION 10: ID Conversion Utility
# ============================================================
id_convert <- function(gene_vec, from="SYMBOL", to="ENTREZID", db=org.Hs.eg.db){
  bt <- bitr(gene_vec, fromType=from, toType=to, OrgDb=db)
  return(bt)
}
# usage: id_convert(c("TP53","MYC"), from="SYMBOL", to="ENTREZID")
