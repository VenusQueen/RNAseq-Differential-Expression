# Portable supplementary analysis; not the original assignment script.
# Rscript R/run_deseq2.R samples.tsv results
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2) stop("Supply sample manifest and output directory")
source("R/design.R")
suppressPackageStartupMessages(library(DESeq2))
meta <- validate_design(read.delim(args[1],stringsAsFactors=FALSE))
m <- count_matrix(meta)
stopifnot(identical(colnames(m),rownames(meta)))
dds <- DESeqDataSetFromMatrix(countData=m,colData=meta,design=~genotype+exposure+genotype:exposure)
dds <- DESeq(dds)
coef_name <- "genotypemutant.exposurePA14"
if(!coef_name %in% resultsNames(dds)) stop(paste("Missing interaction coefficient:",paste(resultsNames(dds),collapse=", ")))
res <- results(dds,name=coef_name,alpha=.05)
out <- args[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
tab <- data.frame(gene=rownames(res),as.data.frame(res))
tab <- tab[order(tab$padj,na.last=TRUE),]
write.table(tab,file.path(out,"interaction.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(subset(tab,!is.na(padj)&padj<.05),file.path(out,"significant.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(metric=c("genes","adjusted_p_available","significant"),value=c(nrow(tab),sum(!is.na(tab$padj)),sum(tab$padj<.05,na.rm=TRUE))),file.path(out,"summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
png(file.path(out,"interaction_MA.png"),width=1200,height=900,res=150)
plotMA(res,alpha=.05)
dev.off()
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
