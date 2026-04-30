#library(dplyr)

#data_dir = '/home/g/gb/gb293/phd/data/slorth'

orths <- read.table(sprintf('%s/orthologs/human_orths.txt', data_dir), header = TRUE, fill = TRUE, sep='\t')
# # Load full orthologs and id mapping file
human_map <- orths %>% select(c(Gene.stable.ID, Gene.name, Protein.stable.ID))
yeast_map <- orths %>% select(c(Gene.stable.ID, Transcript.stable.ID, Protein.stable.ID, Gene.name, Saccharomyces.cerevisiae.gene.stable.ID, Saccharomyces.cerevisiae.gene.name, Saccharomyces.cerevisiae.protein.or.transcript.stable.ID))
worm_map <- orths %>% select(c(Gene.stable.ID, Transcript.stable.ID, Protein.stable.ID, Gene.name, Caenorhabditis.elegans.gene.stable.ID, Caenorhabditis.elegans.gene.name, Caenorhabditis.elegans.protein.or.transcript.stable.ID))
fly_map <- orths %>% select(c(Gene.stable.ID, Transcript.stable.ID, Protein.stable.ID, Gene.name, Fruitfly.gene.stable.ID, Fruitfly.gene.name, Fruitfly.protein.or.transcript.stable.ID))
rm(orths)


convert_list_ids <- function(gene_list, human_map) {
  # # # Convert human IDs from name to ID
  gene_map <- unique(merge(gene_list, human_map[c('Gene.stable.ID', 'Protein.stable.ID' ,'Gene.name')], by.x='gene' , by.y='Gene.name'))
  return(gene_list)
}

# # load list of human gene symbols 
gene_list <- read.table(sprintf('%s/gene_lists/raw/%s_orths.csv', data_dir, gi_tag), header=TRUE)
str(gene_list)
cancer_census <- read.table(sprintf('%s/gene_lists/raw/gene_census.csv', data_dir), sep=',', header=TRUE) %>%
  select(Gene.name = Gene.Symbol) %>%
  left_join(human_map) %>%
  select(gene = Gene.stable.ID) %>%
  distinct()
cancer_census
gene_list <- rbind(gene_list, cancer_census)
names(gene_list) <- c('Gene.stable.ID')
gene_list <- unique(gene_list)
str(gene_list)
head(gene_list)



### convert_list_ids(gene_list, human_map) ### SL file doesnt need converting

# Process pombe orthologs
pombe_map <- read.table(sprintf('%s/orthologs/pombe_id_map.txt', data_dir), header = TRUE, fill = TRUE, sep='\t', quote = "")
names(pombe_map) <- c('Pombe.gene.stable.ID', 'Pombe.transcript.stable.ID', 'Pombe.protein.or.transcript.stable.ID',  'Pombe.associated.gene.name')
pombe_orths <- read.table(sprintf('%s/orthologs/pombe_human_orthologs.txt', data_dir), header = FALSE, fill = TRUE, sep='\t', quote = "")
names(pombe_orths) <- c('Pombe.gene.stable.ID', 'Ensembl.Gene.ID')
pombe_map <- merge(pombe_map, pombe_orths, by.x='Pombe.gene.stable.ID', by.y='Pombe.gene.stable.ID')
pombe_map <- merge(human_map, pombe_map, by.x='Gene.name', by.y='Ensembl.Gene.ID')
pombe_map <- pombe_map %>% select(-c(Pombe.transcript.stable.ID))

# Human gene list
human_gene_list <- gene_list %>%
  select(Gene.stable.ID) %>%
  filter(Gene.stable.ID != '') %>%
  na.omit() %>%
  distinct()

# Yeast gene list
yeast_gene_list <- gene_list %>%
  left_join(yeast_map, by = "Gene.stable.ID") %>%
  select(Saccharomyces.cerevisiae.gene.stable.ID) %>%
  filter(Saccharomyces.cerevisiae.gene.stable.ID != '') %>%
  na.omit() %>%
  distinct()

# Worm gene list
worm_gene_list <- gene_list %>%
  left_join(worm_map, by = "Gene.stable.ID") %>%
  select(Caenorhabditis.elegans.gene.stable.ID) %>%
  filter(Caenorhabditis.elegans.gene.stable.ID != '') %>%
  na.omit() %>%
  distinct()

# Fly gene list
fly_gene_list <- gene_list %>%
  left_join(fly_map, by = "Gene.stable.ID") %>%
  select(Fruitfly.gene.stable.ID) %>%
  filter(Fruitfly.gene.stable.ID != '') %>%
  na.omit() %>%
  distinct()

# Pombe gene list
pombe_gene_list <- gene_list %>%
  left_join(pombe_map, by = "Gene.stable.ID") %>%
  select(Pombe.gene.stable.ID) %>%
  filter(Pombe.gene.stable.ID != '') %>%
  na.omit() %>%
  distinct()

# Write to file
write.table(human_gene_list, sprintf('%s/gene_lists/processed/human_%s_gene_list.csv', data_dir, gi_tag), sep=",",  col.names=FALSE, row.names=FALSE, quote = F)
write.table(yeast_gene_list, sprintf('%s/gene_lists/processed/yeast_%s_gene_list.csv', data_dir, gi_tag), sep=",",  col.names=FALSE, row.names=FALSE, quote = F)
write.table(worm_gene_list, sprintf('%s/gene_lists/processed/worm_%s_gene_list.csv', data_dir, gi_tag), sep=",",  col.names=FALSE, row.names=FALSE, quote = F)
write.table(pombe_gene_list, sprintf('%s/gene_lists/processed/pombe_%s_gene_list.csv', data_dir, gi_tag), sep=",",  col.names=FALSE, row.names=FALSE, quote = F)
write.table(fly_gene_list, sprintf('%s/gene_lists/processed/fly_%s_gene_list.csv', data_dir, gi_tag), sep=",",  col.names=FALSE, row.names=FALSE, quote = F)

# Clear current environment

