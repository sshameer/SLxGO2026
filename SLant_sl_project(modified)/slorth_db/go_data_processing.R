library(dplyr)
data_dir <- '/home/g/gb/gb293/phd/data/slorth'
  
process_go_file <- function(go_file, organism) {
  id_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, organism), header=TRUE, sep='\t', stringsAsFactors = F, fill=T, comment.char = '', quote = '')
  names(id_map) <- c('Gene.ID',	'Transcript.ID',	'Protein.ID',	'Associated.Gene.Name',	'External.ID')
  id_map <- id_map %>% select(c(id=Gene.ID, gene=Associated.Gene.Name))
  go_terms <- read.csv(sprintf("%s/go_terms/goc/%s", data_dir, go_file), sep='\t', stringsAsFactors = F, header=F, comment.char = '!')
  go_names <- read.csv(sprintf('%s/go_terms/go_term_names.csv', data_dir), sep=',', stringsAsFactors = F)
  
  go_terms_filter <- filter(go_terms, V9=='F') %>%
    select(gene=V3, go_term=V5) %>%
    left_join(y=id_map, by=c('gene')) %>%
    left_join(y=go_names, by=c('go_term'='id')) %>%
    select(gene, id, go_term, name) %>%
    distinct() %>%
    na.omit() 
  
  write.table(go_terms_filter, sprintf('%s/webapp_data/go_terms_%s.csv', data_dir, organism), sep='\t', quote=F, row.names=F, col.names = F)
}


process_go_file('goa_human.gaf', 'human' )
process_go_file('gene_association.sgd', 'yeast' )
process_go_file('gene_association.wb', 'worm' )
process_go_file('gene_association.fb', 'fly' )
process_go_file('gene_association.pombase', 'pombe' )
