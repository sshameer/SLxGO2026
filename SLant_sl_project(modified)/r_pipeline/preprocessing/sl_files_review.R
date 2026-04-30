library(dplyr)

### Biogrid

bgrid <- read.table('~/phd/data/slorth/sl_files/biogrid/BIOGRID-ALL-3.4.147.tab2.txt', fill=T, header=T, sep="\t", quote="", comment.char = '', stringsAsFactors = FALSE)


table(bgrid$Experimental.System)

bg_count <- bgrid %>%
  filter(Experimental.System %in% c('Synthetic Lethality', 'Negative Genetic')) %>%
  filter(Organism.Interactor.A==Organism.Interactor.B) %>%
  group_by(Organism.Interactor.A) %>%
  summarise(count=n())

bg_count



bgrid %>%
  filter(Experimental.System %in% c('Synthetic Lethality', 'Negative Genetic')) %>%
  filter(Organism.Interactor.A=='7227')

### Cellmap

cellmap <- read.table('~/phd/data/slorth/sl_files/cellmap/SGA_NxN.txt', header=T, fill=T, stringsAsFactors = F, sep='\t', comment.char = '', quote = '')
cm_sl <- cellmap %>%
  filter(Genetic.interaction.score..ε. < -0.65)

head(cm_sl)


Flybase

fb <-read.table('~/phd/data/slorth/sl_files/flybase/gene_genetic_interactions_fb_2017_01.tsv')
fb_n <- fb %>%
  filter(V5 == 'suppressible')
head(fb)



### all GI from IntAct  --  not sure if SL are labelled

all_gi <- read.table(sprintf('%s/interactions/gi_all.txt', data_dir), quote = "", header=T,sep='\t', fill=T)

all_gi %>%
  select(ID.s..interactor.A, ID.s..interactor.B, Confidence.value.s., Interaction.type.s.) %>%
  filter(Negative==true)


levels(all_gi$Interaction.type.s.)





print('Reading and preprocess data')
interactions <- read.table(sprintf('%s/interactions/4896.protein.links.detailed.v10.txt', data_dir), sep = ' ', header=T)
## preprocess interaction data
interactions <- interactions %>% 
  filter(experimental > 800) %>%
  select(c(protein1, protein2))
nrow(interactions)


gene_list <- as.vector(unlist(read.table(sprintf('%s/gene_lists/processed/human_sl_gene_list.csv', data_dir), stringsAsFactors = F)))

length(gene_list)
