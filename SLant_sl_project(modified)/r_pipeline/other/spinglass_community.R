# library(dplyr)
# library(igraph)
# 
# data_dir <- '/home/g/gb/gb293/phd/data/slorth'
# organism_code_key = c('human'='9606', 'yeast'='4932', 'fly'='7227', 'worm'='6239', 'pombe'='4896')
# 
# organism_name = 'human'
# organism_code = organism_code_key[organism_name]
# #output_features_file = sprintf("%s/training/%s_full_features.csv", data_dir, organism_name)
# #write.table(pairs, file=output_features_file, row.names = F, quote = F, sep='\t')
# 
# 
# id_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, organism_name), header=TRUE, sep='\t', fill=T, comment.char = '', quote = '', stringsAsFactors = F)
# names(id_map) <- c('Gene.ID', 'Transcript.ID',	'Protein.ID',	'Associated.Gene.Name',	'External.ID')
# 
# ## Read interaction data
# print('Reading and preprocess data')
# interactions <- read.table(sprintf('%s/interactions/%s.protein.links.detailed.v10.txt', data_dir, organism_code), sep = ' ', header=T, stringsAsFactors = F)
# ## preprocess interaction data
# interactions <- interactions %>% 
#   filter(experimental > 800) %>%
#   mutate(protein1 = gsub(sprintf('%s.', organism_code), "", protein1)) %>%
#   mutate(protein2 = gsub(sprintf('%s.', organism_code), "", protein2)) %>%
#   select(c(protein1, protein2))
# 
# # Add gene IDs based on protein ID
# gene_protein_map <- id_map %>% select(c(Gene.ID, Protein.ID))
# interactions <- merge(interactions, gene_protein_map, by.x='protein1', by.y='Protein.ID', suffixes = c('1', '2'))
# interactions <- merge(interactions, gene_protein_map, by.x='protein2', by.y='Protein.ID', suffixes = c('1', '2'))
# interactions <- interactions %>% 
#   rename(gene1 = Gene.ID1, gene2 = Gene.ID2) %>%
#   select(c(gene1, gene2))
# rm(gene_protein_map)
# 
# # build graph
# print('Building graph')
# nodes <- unique(as.vector(as.matrix(interactions[,c("gene1", "gene2")])))
# g <- graph_from_data_frame(d=interactions, vertices=nodes, directed=T)
# rm(interactions)
# 
# # Process graph for spinwalk
# g_wc <- simplify(g)
# g_wc.components <- clusters(g_wc)
# ix <- which.max(g_wc.components$csize)
# g_wc <- induced.subgraph(g_wc, which(g_wc.components$membership == ix))
# 
# # #### Nodewise spinglass community
# print('Generate walktrap crossing data')
# wc <- cluster_spinglass(g_wc, spins=50)
# 
# cross_cluster <- igraph::crossing(wc, g_wc)
# pair_names <- unlist(lapply(names(cross_cluster), as.character))
# cross=as.vector(cross_cluster)
# 
# membership_list = membership(wc)
# member_df <- data.frame(gene=unlist(lapply(names(membership_list), as.character)), community= as.vector(membership_list))
# 
# cross_df <- data.frame(pair=pair_names, cross=cross) %>%
#   tidyr::separate(pair, c("gene1", "gene2"), "\\|", fixed=T)
# 
# pairs <- read.table(sprintf('%s/training/%s_full_features.csv', data_dir, organism_name), sep='\t', header=TRUE, fill=T, stringsAsFactors = F) %>%
#   select(-cross)
# 
# pairs <- pairs %>%
#     left_join(cross_df, by=c('gene1', 'gene2')) %>%
#     mutate(cross = ifelse(is.na(cross),F,cross)) %>%
#     left_join(member_df, by=c('gene1' = 'gene'), suffix=c('1','2')) %>%
#     left_join(member_df, by=c('gene2' = 'gene'), suffix=c('1','2')) %>%
#     mutate(share_community = (community1 == community2))
# 
# 
# head(pairs, 100)