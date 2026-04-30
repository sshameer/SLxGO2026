#library(dplyr)

#data_dir = '/home/g/gb/gb293/phd/data/slorth'

process_go_terms <- function(organism_name, go_file) {
  go_terms <- read.csv(sprintf("%s/go_terms/goc/%s", data_dir, go_file), sep='\t', stringsAsFactors = F, header=F, comment.char = '!')
  
  id_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, organism_name), header=TRUE, sep='\t', stringsAsFactors = F, fill=T, comment.char = '', quote = '')
  names(id_map) <- c('Gene.ID',	'Transcript.ID',	'Protein.ID',	'Associated.Gene.Name',	'External.ID')
  id_map <- id_map %>% select(c(Gene.ID, Associated.Gene.Name))
  
  go_terms_f <- filter(go_terms, V9=='F') %>%
    select(V3, V5) %>%
    rename(gene=V3, go_term=V5) %>%
    left_join(y=id_map, by=c('gene' = 'Associated.Gene.Name')) %>%
    distinct() %>%
    na.omit() %>%
    group_by(Gene.ID) %>%
    summarise(go_terms=paste(go_term, sep=',', collapse=", "))%>%
    ungroup()
  
  go_terms_c <- filter(go_terms, V9=='C') %>%
    select(V3, V5) %>%
    rename(gene=V3, go_term=V5) %>%
    left_join(y=id_map, by=c('gene' = 'Associated.Gene.Name')) %>%
    distinct() %>%
    na.omit() %>%
    group_by(Gene.ID) %>%
    summarise(go_terms=paste(go_term, sep=',', collapse=", "))%>%
    ungroup()
  
  go_terms_p <- filter(go_terms, V9=='P') %>%
    select(V3, V5) %>%
    rename(gene=V3, go_term=V5) %>%
    left_join(y=id_map, by=c('gene' = 'Associated.Gene.Name')) %>%
    distinct() %>%
    na.omit() %>%
    group_by(Gene.ID) %>%
    summarise(go_terms=paste(go_term, sep=',', collapse=", "))%>%
    ungroup()
  
  go_terms_f <- data.frame(go_terms_f)
  go_terms_c <- data.frame(go_terms_c)
  go_terms_p <- data.frame(go_terms_p)
  
  go_terms <- go_terms_f %>%
    left_join(go_terms_c, by='Gene.ID') %>%
    left_join(go_terms_p, by='Gene.ID') %>%
    rename(go_terms_f=go_terms.x, go_terms_c=go_terms.y, go_terms_p=go_terms)
    
  
  return(go_terms)
}


human_go <- process_go_terms('human', 'goa_human.gaf')
head(human_go)
write.csv(human_go, sprintf("%s/go_terms/processed/human_go_terms.csv", data_dir), row.names=FALSE)

yeast_go <- process_go_terms('yeast', 'gene_association.sgd')
head(yeast_go)
write.csv(yeast_go, sprintf("%s/go_terms/processed/yeast_go_terms.csv", data_dir), row.names=FALSE)

worm_go <- process_go_terms('worm', 'gene_association.wb')
head(worm_go)
write.csv(worm_go, sprintf("%s/go_terms/processed/worm_go_terms.csv", data_dir), row.names=FALSE)

fly_go <- process_go_terms('fly', 'gene_association.fb')
head(fly_go)
write.csv(fly_go, sprintf("%s/go_terms/processed/fly_go_terms.csv", data_dir), row.names=FALSE)

pombe_go <- process_go_terms('pombe', 'gene_association.pombase')
head(pombe_go)
write.csv(pombe_go, sprintf("%s/go_terms/processed/pombe_go_terms.csv", data_dir), row.names=FALSE)
