#library(dplyr)

get_sl_gene_list <- function(sl_pairs) {
  sl_list <- sort(unique(as.vector(rbind(sl_pairs$gene1, sl_pairs$gene2))))
  return(sl_list)
}

get_orths <- function(sl_list, col_id, orths) {
  orth_genes <- orths %>%
    filter_(col_id %in% sl_list) %>%
    select(Gene.stable.ID) %>%
    distinct()
  return(orth_genes)
}

#data_dir = '/home/g/gb/gb293/phd/data/slorth'

orths <- read.table(sprintf('%s/orthologs/human_orths.txt', data_dir), header = TRUE, fill = TRUE, sep='\t', stringsAsFactors = F)
orths <- orths %>%
  select(Gene.name, Gene.stable.ID, Saccharomyces.cerevisiae.gene.stable.ID, Caenorhabditis.elegans.gene.stable.ID, Fruitfly.gene.stable.ID)

organism_name <- 'human'
human_sl_pairs <- read.table(sprintf('%s/sl_files/processed/%s_%s.csv', data_dir, organism_name, gi_tag), header=TRUE, sep=',', stringsAsFactors = F)
human_sl_list <- get_sl_gene_list(human_sl_pairs)
str(human_sl_list)

organism_name <- 'yeast'
yeast_sl_pairs <- read.table(sprintf('%s/sl_files/processed/%s_%s.csv', data_dir, organism_name, gi_tag), header=TRUE, sep=',', stringsAsFactors = F)
yeast_sl_list <- get_sl_gene_list(yeast_sl_pairs)
yeast_orth_genes <- orths %>%
  filter(Saccharomyces.cerevisiae.gene.stable.ID %in% yeast_sl_list) %>%
  select(Gene.stable.ID) %>%
  distinct()
yeast_orth_genes <- as.vector(yeast_orth_genes$Gene.stable.ID)
str(yeast_orth_genes)

organism_name <- 'worm'
worm_sl_pairs <- read.table(sprintf('%s/sl_files/processed/%s_%s.csv', data_dir, organism_name, gi_tag), header=TRUE, sep=',', stringsAsFactors = F)
worm_sl_list <- get_sl_gene_list(worm_sl_pairs)
worm_orth_genes <- orths %>%
  filter(Caenorhabditis.elegans.gene.stable.ID %in% worm_sl_list) %>%
  select(Gene.stable.ID) %>%
  distinct()
worm_orth_genes <- as.vector(worm_orth_genes$Gene.stable.ID)
str(worm_orth_genes)

organism_name <- 'fly'
fly_sl_pairs <- read.table(sprintf('%s/sl_files/processed/%s_%s.csv', data_dir, organism_name, gi_tag), header=TRUE, sep=',', stringsAsFactors = F)
fly_sl_list <- get_sl_gene_list(fly_sl_pairs)
fly_orth_genes <- orths %>%
  filter(Fruitfly.gene.stable.ID %in% fly_sl_list) %>%
  select(Gene.stable.ID) %>%
  distinct()
fly_orth_genes <- as.vector(fly_orth_genes$Gene.stable.ID)
str(fly_orth_genes)



sl_gene_list <- c(human_sl_list, yeast_orth_genes, worm_orth_genes, fly_orth_genes)
sl_gene_list <- unique(sl_gene_list)
str(sl_gene_list)
sl_df <- data.frame('gene'=sl_gene_list)


head(sl_df)

write.table(sl_df, sprintf('%s/gene_lists/raw/%s_orths.csv', data_dir, gi_tag), sep=',', col.names = T, row.names = F, quote = F)

