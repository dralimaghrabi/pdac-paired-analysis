# PDAC paired analysis: GSE15471 (discovery), GSE28735 (validation)
library(GEOquery); library(limma); library(SummarizedExperiment)
library(hgu133plus2.db); library(hugene10sttranscriptcluster.db)
library(clusterProfiler); library(org.Hs.eg.db)

# Discovery: GSE15471
gse <- getGEO("GSE15471", GSEMatrix = TRUE)[[1]]
expr <- assay(gse); pd <- as.data.frame(colData(gse))
keep <- !grepl("_rep", pd$title)
expr2 <- expr[, keep]; pd2 <- pd[keep, ]
tissue <- factor(ifelse(substr(pd2$title,1,1)=="N","Normal","Tumor"), levels=c("Normal","Tumor"))
patient <- factor(pd2$patient.ch1)
design <- model.matrix(~ patient + tissue)
fit <- eBayes(lmFit(expr2, design))
deg <- topTable(fit, coef="tissueTumor", number=Inf, adjust.method="BH")
deg$SYMBOL <- mapIds(hgu133plus2.db, keys=rownames(deg), column="SYMBOL", keytype="PROBEID", multiVals="first")
deg <- deg[!is.na(deg$SYMBOL),]; deg <- deg[order(deg$P.Value),]
deg_gene <- deg[!duplicated(deg$SYMBOL),]
sig <- subset(deg_gene, adj.P.Val < 0.05 & abs(logFC) > 1)

# Enrichment
universe <- deg_gene$SYMBOL
go_up <- enrichGO(sig$SYMBOL[sig$logFC>0], OrgDb=org.Hs.eg.db, keyType="SYMBOL", ont="BP", universe=universe, pAdjustMethod="BH", qvalueCutoff=0.05)
go_down <- enrichGO(sig$SYMBOL[sig$logFC<0], OrgDb=org.Hs.eg.db, keyType="SYMBOL", ont="BP", universe=universe, pAdjustMethod="BH", qvalueCutoff=0.05)

# Validation: GSE28735
gse2 <- getGEO("GSE28735", GSEMatrix = TRUE)[[1]]
expr_v <- assay(gse2); pd_v <- as.data.frame(colData(gse2))
tissue_v <- factor(ifelse(grepl("nontumor", pd_v$title),"Normal","Tumor"), levels=c("Normal","Tumor"))
patient_v <- factor(sub(".*patient sample ", "", pd_v$title))
design_v <- model.matrix(~ patient_v + tissue_v)
fit_v <- eBayes(lmFit(expr_v, design_v))
deg_v <- topTable(fit_v, coef="tissue_vTumor", number=Inf, adjust.method="BH")
deg_v$SYMBOL <- mapIds(hugene10sttranscriptcluster.db, keys=rownames(deg_v), column="SYMBOL", keytype="PROBEID", multiVals="first")
deg_v <- deg_v[!is.na(deg_v$SYMBOL),]; deg_v <- deg_v[order(deg_v$P.Value),]
deg_v_gene <- deg_v[!duplicated(deg_v$SYMBOL),]
sig_v <- subset(deg_v_gene, adj.P.Val < 0.05 & abs(logFC) > 1)

# Comparison
m <- merge(sig[,c("SYMBOL","logFC")], sig_v[,c("SYMBOL","logFC")], by="SYMBOL", suffixes=c("_disc","_val"))
mean(sign(m$logFC_disc) == sign(m$logFC_val))
cor(m$logFC_disc, m$logFC_val)

# Exploratory survival analysis (GSE28735)
library(survival)
tumor_idx <- which(tissue_v == "Tumor")
surv_df <- data.frame(time = as.numeric(pd_v$survival_month.ch1[tumor_idx]), status = as.numeric(pd_v$cancer_death.ch1[tumor_idx]))
surv_df <- surv_df[complete.cases(surv_df), ]
top_genes <- head(sig$SYMBOL, 10)
tumor_expr <- expr_v[, tumor_idx]
rownames(tumor_expr) <- deg_v_gene$SYMBOL[match(rownames(tumor_expr), rownames(deg_v_gene))]
keep_s <- complete.cases(as.numeric(pd_v$survival_month.ch1[tumor_idx]), as.numeric(pd_v$cancer_death.ch1[tumor_idx]))
res <- data.frame()
for (g in top_genes) {
  if (!g %in% rownames(tumor_expr)) next
  v <- as.numeric(tumor_expr[g, keep_s])
  grp <- ifelse(v > median(v), "High", "Low")
  fit <- survdiff(Surv(surv_df$time, surv_df$status) ~ grp)
  res <- rbind(res, data.frame(gene = g, p = 1 - pchisq(fit$chisq, 1)))
}
res$p_adj <- p.adjust(res$p, method = "BH")
