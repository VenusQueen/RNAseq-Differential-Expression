# Supplementary input validation and STAR reverse-stranded count import.
validate_design <- function(meta) {
  stopifnot(all(c("sample","genotype","exposure") %in% names(meta)),
            nrow(meta)>0, !anyNA(meta[,c("sample","genotype","exposure")]),
            all(nzchar(meta$sample)), !anyDuplicated(meta$sample),
            all(meta$genotype %in% c("N2","mutant")),
            all(meta$exposure %in% c("OP50","PA14")))
  meta$genotype <- factor(meta$genotype,levels=c("N2","mutant"))
  meta$exposure <- factor(meta$exposure,levels=c("OP50","PA14"))
  stopifnot(all(table(meta$genotype,meta$exposure)>=2))
  rownames(meta) <- meta$sample
  meta
}
read_star <- function(path) {
  a <- read.delim(path,header=FALSE,colClasses=c("character","numeric","numeric","numeric"))
  stopifnot(ncol(a)==4, all(c("N_unmapped","N_multimapping","N_noFeature","N_ambiguous") %in% a[[1]]))
  a <- a[!a[[1]] %in% c("N_unmapped","N_multimapping","N_noFeature","N_ambiguous"),]
  stopifnot(nrow(a)>0,!anyDuplicated(a[[1]]),all(is.finite(a[[4]])),all(a[[4]]>=0),all(a[[4]]==floor(a[[4]])))
  setNames(a[[4]],a[[1]])
}
count_matrix <- function(meta) {
  stopifnot("counts_file" %in% names(meta),all(file.exists(meta$counts_file)))
  x <- lapply(meta$counts_file,read_star)
  ids <- names(x[[1]])
  stopifnot(all(vapply(x,function(v)setequal(names(v),ids),logical(1))))
  m <- do.call(cbind,lapply(x,function(v)v[ids]))
  colnames(m) <- meta$sample
  m
}
