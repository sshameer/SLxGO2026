ibrary(igraph)
library(dplyr)
data_dir <- '/its/home/gb293/phd/data/slorth'
organism_code_key = c('human'='9606', 'yeast'='559292', 'fly'='7227', 'worm'='6239', 'pombe'='4896', 'mouse'='10090')
gi <- c('Synthetic Lethality')

process_biogrid_sl <- function(organism_name, organism_id, biogrid_file, sym_map, filter_thresh) {
  
  sym_map <- sym_map %>% 
    select(Gene.ID, Associated.Gene.Name) %>%
    distinct(Gene.ID, Associated.Gene.Name)
  
  # read_biogrid data
  bg_file <- sprintf('%s/sl_files/biogrid/%s', data_dir, biogrid_file)
  bg_pairs <- read.table(bg_file, fill=T, header=T, sep="\t", quote="", comment.char = '', stringsAsFactors = FALSE)
  
  # Filter biogrid data for negative interactions and by organism then select just gene names
  sl_pairs <- bg_pairs %>%
    filter(Experimental.System %in% gi) %>% 
    filter(Organism.Interactor.A==Organism.Interactor.B) %>%
    filter(Organism.Interactor.A==organism_id) %>%
    select(gene1=Official.Symbol.Interactor.A, gene2=Official.Symbol.Interactor.B)
  
  ### Merge gene id map with biogrid gene names for emsembl IDs
  sl_pairs <- sl_pairs %>%
    left_join(sym_map, c('gene1' = 'Associated.Gene.Name'))
  sl_pairs <- sl_pairs %>%
    left_join(sym_map, c('gene2' = 'Associated.Gene.Name'))
  sl_pairs <- sl_pairs %>%
    select(gene1=Gene.ID.x, gene2=Gene.ID.y)
  
  ### Order genes to avoid dupicates and make comparisons easier
  sl_pairs = sl_pairs %>% 
    na.omit() %>%
    rowwise() %>% 
    mutate(min_gene=min(gene1, gene2), max_gene=max(gene1, gene2))
  
  sl_pairs <- sl_pairs %>%
    select(gene1=min_gene, gene2=max_gene)
  
  
  ### filter for ref count
  pairs_count <- sl_pairs %>%
    group_by(gene1, gene2) %>%
    summarise(count=n()) %>%
    as.data.frame()
  
  sl_pairs <- sl_pairs %>%
    left_join(pairs_count) %>%
    filter(count > filter_thresh)
  
  print(str(sl_pairs))
  
  # remove duplicates
  sl_pairs <- sl_pairs %>%
    select(-count) %>%
    distinct() %>%
    mutate(sl = 1) %>%
    as.data.frame()
  
  return(sl_pairs ) # (sl_pairs)
}

run_the_numbers <- function(pairs) {
  pair_count <- nrow(pairs)
  gene_count <- (length(unique(rbind(pairs$gene1, pairs$gene2))))
  sprintf('%s pairs from %s genes', pair_count, gene_count)
}


####################
### Yeast processing
####################
organism_name <- 'yeast'
organism_id = organism_code_key[organism_name]
yeast_sym_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, organism_name), header=TRUE, sep='\t', fill=T, comment.char = '', quote = '', stringsAsFactors = F)

# BioGrid
bg_yeast_pairs <- process_biogrid_sl(organism_name, organism_id, 'BIOGRID-ALL-3.2.104.tab2.txt', yeast_sym_map, 0)

run_the_numbers(bg_yeast_pairs)
head(bg_yeast_pairs)

yeast_pairs <- bg_yeast_pairs# unique(rbind(bg_yeast_pairs, cellmap_mapped))
yeast_file = sprintf("%s/sl_files/processed/yeast_%s_old.csv", data_dir, gi_tag)
write.csv(yeast_pairs, file=yeast_file, row.names=FALSE)

run_the_numbers(yeast_pairs)


###################
#### Pombe processing
###################
organism_name <- 'pombe'
organism_id = organism_code_key[organism_name]
pombe_sym_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, organism_name), header=TRUE, sep='\t', fill=T, comment.char = '', quote = '', stringsAsFactors = F)
names(pombe_sym_map) <- c('Gene.ID',	'Transcript.ID',	'Protein.ID',	'Associated.Gene.Name', 'EntrezGene.ID')

# BioGrid
bg_pombe_pairs <- process_biogrid_sl(organism_name, organism_id, 'BIOGRID-ALL-3.2.104.tab2.txt', pombe_sym_map, 0)
head(bg_pombe_pairs)

pombe_pairs <- bg_pombe_pairs
run_the_numbers(pombe_pairs)

pombe_file = sprintf("%s/sl_files/processed/pombe_%s_old.csv", data_dir, gi_tag)
write.csv(pombe_pairs, file=pombe_file, row.names=FALSE)

