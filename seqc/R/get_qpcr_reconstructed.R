# REPRODUCTION: reconstructed replacement for the missing R/get_qpcr.R.
# Not the authors' code. Input: GEO GSE56457 supplementary file
# GSE56457_SEQC_qPCR_GEOSub.txt.gz (PrimePCR Cq values, sample A).
#   qpcra_processed.rds : assays whose 'targeted' field names exactly one
#                         transcript; columns MIQE_location, target_id, Cq.
#   gene_pcr.rds        : one row per ensembl_gene; value = -mean(Cq) over the
#                         gene's assays (sign so that larger = more expressed,
#                         as gene_pcr_analysis.R correlates value with tpm).
f <- '../data/GSE56457_SEQC_qPCR_GEOSub.txt.gz'
if (!file.exists(f)) {
  download.file('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE56nnn/GSE56457/suppl/GSE56457_SEQC_qPCR_GEOSub.txt.gz', f)
}
q <- read.delim(f, stringsAsFactors = FALSE, quote = '"')
n_tx <- lengths(regmatches(q$targeted, gregexpr('ENST[0-9]+', q$targeted)))
n_tx[is.na(q$targeted)] <- 0
iso <- q[n_tx == 1, c('MIQE_location', 'targeted', 'SEQC_RTPCR_A')]
names(iso) <- c('MIQE_location', 'target_id', 'value')
saveRDS(iso, '../data/qpcra_processed.rds')
gene <- aggregate(SEQC_RTPCR_A ~ ensembl_gene, data = q, FUN = mean)
gene <- data.frame(ens_gene = gene$ensembl_gene, value = -gene$SEQC_RTPCR_A,
  stringsAsFactors = FALSE)
saveRDS(gene, '../data/gene_pcr.rds')
cat('isoform assays:', nrow(iso), ' genes:', nrow(gene), '\n')
