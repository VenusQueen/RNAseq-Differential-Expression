# One-sided GO overrepresentation using tested, annotated universe.
# Input term_map: data.frame(term, gene), tested and significant: gene ID vectors.
overrepresentation <- function(term_map,tested,significant,min_size=10,max_size=500) {
  stopifnot(all(c("term","gene") %in% names(term_map)),min_size>=1,max_size>=min_size)
  term_map <- unique(term_map[complete.cases(term_map[,c("term","gene")]),c("term","gene")])
  universe <- intersect(unique(tested),term_map$gene)
  hits <- intersect(unique(significant),universe)
  N <- length(universe); n <- length(hits)
  stopifnot(N>0,n>0)
  sets <- split(term_map$gene,term_map$term)
  rows <- lapply(names(sets),function(term) {
    members <- intersect(sets[[term]],universe); K <- length(members)
    if(K<min_size||K>max_size)return(NULL)
    k <- length(intersect(members,hits)); expected <- n*K/N
    data.frame(term=term,background_size=K,observed=k,expected=expected,
               enrichment=k/expected,pvalue=phyper(k-1,K,N-K,n,lower.tail=FALSE))
  })
  rows <- Filter(Negate(is.null),rows)
  if(!length(rows))stop("No eligible terms")
  result <- do.call(rbind,rows)
  result$padj <- p.adjust(result$pvalue,method="BH")
  result[order(result$padj,result$pvalue),]
}
