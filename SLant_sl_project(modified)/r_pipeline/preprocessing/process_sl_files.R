#library(dplyr)

#data_dir = '/home/g/gb/gb293/phd/data/slorth'
#organism_code_key = c('human'='9606', 'yeast'='559292', 'fly'='7227', 'worm'='6239', 'pombe'='284812', 'mouse'='10090')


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
### Human processing
####################
organism_name <- 'human'
organism_id = organism_code_key[organism_name]
human_sym_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, organism_name), header=TRUE, sep='\t', fill=T, comment.char = '', quote = '', stringsAsFactors = F)

bg_human_pairs <- process_biogrid_sl(organism_name, organism_id, 'BIOGRID-ALL-3.4.147.tab2.txt', human_sym_map, 0)

human_pairs <- bg_human_pairs
human_file = sprintf("%s/sl_files/processed/human_%s.csv", data_dir, gi_tag)
write.csv(human_pairs, file=human_file, row.names=FALSE)


run_the_numbers(human_pairs)


####################
### Yeast processing
####################
organism_name <- 'yeast'
organism_id = organism_code_key[organism_name]
yeast_sym_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, organism_name), header=TRUE, sep='\t', fill=T, comment.char = '', quote = '', stringsAsFactors = F)

# BioGrid
bg_yeast_pairs <- process_biogrid_sl(organism_name, organism_id, 'BIOGRID-ALL-3.4.147.tab2.txt', yeast_sym_map, 0)

run_the_numbers(bg_yeast_pairs)
head(bg_yeast_pairs)
# ## Cellmap
# cellmap_raw <- read.table('~/phd/data/slorth/sl_files/cellmap/SGA_NxN.txt', header=T, fill=T, stringsAsFactors = F, sep='\t', comment.char = '', quote = '')
# cellmap_data <- cellmap_raw %>%
#   filter(Genetic.interaction.score..ε. < -0.65) %>%
#   select(Query.allele.name, Array.allele.name)
#
# cellmap_mapped <- cellmap_data %>%
#   mutate(Query.allele.name = toupper(Query.allele.name)) %>%
#   mutate(Array.allele.name = toupper(Array.allele.name)) %>%
#   left_join(yeast_sym_map, c('Query.allele.name' = 'Associated.Gene.Name')) %>%
#   left_join(yeast_sym_map, c('Array.allele.name' = 'Associated.Gene.Name')) %>%
#   select(Gene.ID.x, Gene.ID.y) %>%
#   na.omit()
#
# names(cellmap_mapped) <- c('gene1', 'gene2')
#
# cellmap_mapped <- sort_pairs(cellmap_mapped)
#
# # Add mutate column (Again useful later on)
# cellmap_mapped <- cellmap_mapped %>%
#   mutate(sl = 1)

yeast_pairs <- bg_yeast_pairs# unique(rbind(bg_yeast_pairs, cellmap_mapped))
yeast_file = sprintf("%s/sl_files/processed/yeast_%s.csv", data_dir, gi_tag)
write.csv(yeast_pairs, file=yeast_file, row.names=FALSE)

run_the_numbers(yeast_pairs)

####################
### Worm processing
####################
organism_name <- 'worm'
organism_id = organism_code_key[organism_name]
worm_sym_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, organism_name), header=TRUE, sep='\t', fill=T, comment.char = '', quote = '', stringsAsFactors = F)

# BioGrid
bg_worm_pairs <- process_biogrid_sl(organism_name, organism_id, 'BIOGRID-ALL-3.4.147.tab2.txt', worm_sym_map, 0)

worm_pairs <- bg_worm_pairs
worm_file = sprintf("%s/sl_files/processed/worm_%s.csv", data_dir, gi_tag)
write.csv(worm_pairs, file=worm_file, row.names=FALSE)

run_the_numbers(worm_pairs)

###################
#### Fly processing
###################
organism_name <- 'fly'
organism_id = organism_code_key[organism_name]
fly_sym_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, organism_name), header=TRUE, sep='\t', fill=T, comment.char = '', quote = '', stringsAsFactors = F)
names(fly_sym_map) <- c('Gene.ID',	'Transcript.ID',	'Protein.ID',	'Associated.Gene.Name', 'Flybase.ID')

# BioGrid
bg_fly_pairs <- process_biogrid_sl(organism_name, organism_id, 'BIOGRID-ALL-3.4.147.tab2.txt', fly_sym_map, 0)


### Flybase
flybase_raw <-read.table(sprintf('%s/sl_files/flybase/gene_genetic_interactions_fb_2017_01.tsv', data_dir), stringsAsFactors = F)
flybase <- flybase_raw %>%
  filter(V5 == 'suppressible') %>%
  select(V2, V4)
names(flybase) <- c('gene1', 'gene2')
#flybase <- sort_pairs(flybase)
print('Order flybase')
### Order genes to avoid dupicates and make comparisons easier
flybase = flybase %>%
  na.omit() %>%
  rowwise() %>%
  mutate(min_gene=min(gene1, gene2),  max_gene=max(gene1, gene2)) %>%
  select(min_gene, max_gene) %>%
  mutate(gene1=min_gene, gene2=max_gene) %>%
  select(gene1, gene2)
flybase <- flybase %>%
  mutate(sl = 1)

### Combine
fly_pairs <- unique(rbind(bg_fly_pairs, flybase))

fly_file = sprintf("%s/sl_files/processed/fly_%s.csv", data_dir, gi_tag)
write.csv(fly_pairs, file=fly_file, row.names=FALSE)

run_the_numbers(fly_pairs)

###################
#### Pombe processing
###################
organism_name <- 'pombe'
organism_id = organism_code_key[organism_name]
pombe_sym_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, organism_name), header=TRUE, sep='\t', fill=T, comment.char = '', quote = '', stringsAsFactors = F)
names(pombe_sym_map) <- c('Gene.ID',	'Transcript.ID',	'Protein.ID',	'Associated.Gene.Name', 'EntrezGene.ID')

# BioGrid
bg_pombe_pairs <- process_biogrid_sl(organism_name, organism_id, 'BIOGRID-ALL-3.4.147.tab2.txt', pombe_sym_map, 1)

pombe_pairs <- bg_pombe_pairs
run_the_numbers(pombe_pairs)

pombe_file = sprintf("%s/sl_files/processed/pombe_%s.csv", data_dir, gi_tag)
write.csv(pombe_pairs, file=pombe_file, row.names=FALSE)







