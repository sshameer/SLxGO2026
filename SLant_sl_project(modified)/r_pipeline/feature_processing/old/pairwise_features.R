

#---
#title: "Feature Extraction"
#output: network features csv
#---

library('igraph')

data_input_dir <- '/home/g/gb/gb293/phd/data/networks/input'
data_output_dir <- '/home/g/gb/gb293/phd/data/networks/output'
organism_name <- commandArgs(trailingOnly = TRUE)

## Read data
print('Reading data')

interactions_file = sprintf("%s/%s_interactions.csv", data_output_dir, organism_name)
data <- read.csv(interactions_file, sep = ',', header=T, as.is=T)
features_file = sprintf("%s/%s_pairwise_nodal_features.csv", data_output_dir, organism_name)
pairs <- read.csv(features_file) 

data <- data[data$experimental > 0,]
data$gene1 <- gsub('9606.', "", data$gene1)
data$gene2 <- gsub('9606.', "", data$gene2)
data <- data[c('gene1', 'gene2')]

print('Building graph')
nodes <- unique(c(data$gene1,  data$gene2))
g <- graph_from_data_frame(d=data, vertices=nodes, directed=F) 

print('Mutual neighbours')
mutual_neighbours <- apply(pairs, 1, function(x) { length(intersect(neighborhood(graph=g, order=1, nodes=x['gene1'])[[1]], neighborhood(graph=g, order=1, nodes=x['gene2'])[[1]]))})
pairs$mutual_neighbours <- mutual_neighbours

print('Calculating distances')
shortest <- shortest.paths(g) 
distances <- apply(pairs, 1, function(x) {shortest[x['gene1'], x['gene2']]})
pairs$shortest_path <- distances


print('Calculating pairwise adhesion')
adhesion <- apply(pairs, 1, function(x) {edge_disjoint_paths(g, source = x['gene1'], target = x['gene2'])})
pairs$adhesion <- adhesion

print('Calculating pairwise cohesion')
cohesion <- apply(pairs, 1, function(x) {vertex_disjoint_paths(g, source = x['gene1'], target = x['gene2'])})
pairs$cohesion <- cohesion

print('Measuring adjacency')
adjacent <- apply(pairs, 1, function(x) are_adjacent(g, x['gene1'], x['gene2']))
pairs$adjacent<- adjacent

output_features_file = sprintf("%s/%s_pairwise_features.csv", data_output_dir, organism_name)
write.table(pairs, file=output_features_file)





