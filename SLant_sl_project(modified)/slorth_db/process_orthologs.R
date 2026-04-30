
library(dplyr)
data_dir <- '/home/g/gb/gb293/phd/data/slorth'

orths <- read.table(sprintf('%s/orthologs/human_orths.txt', data_dir), header=TRUE, sep='\t', stringsAsFactors = F, fill=T, comment.char = '', quote = '')
orths

yeast <- orths %>%
  select(gene_id = Gene.stable.ID, gene_name=Gene.name, orth_id=Saccharomyces.cerevisiae.gene.stable.ID, orth_name = Saccharomyces.cerevisiae.gene.name) %>%
  mutate(organism = 'S. cerevisiae')
worm <- orths %>%
  select(gene_id = Gene.stable.ID, gene_name=Gene.name, orth_id=Caenorhabditis.elegans.gene.stable.ID, orth_name = Caenorhabditis.elegans.gene.name) %>%
  mutate(organism = 'C. elegans')
fly <- orths %>%
  select(gene_id = Gene.stable.ID, gene_name=Gene.name, orth_id=Fruitfly.gene.stable.ID, orth_name = Fruitfly.gene.name) %>%
  mutate(organism = 'D. melanogaster')

orth_list <- rbind(yeast, worm, fly)

orth_list  <- orth_list %>%
  filter(orth_name!='') %>%
  distinct()

write.table(orth_list, sprintf('%s/webapp_data/orthologs.csv', data_dir), sep='\t', quote=F, row.names=F, col.names = F)
