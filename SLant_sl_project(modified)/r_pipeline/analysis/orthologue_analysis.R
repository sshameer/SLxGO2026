library(dplyr)

data_dir = '/home/g/gb/gb293/phd/data/slorth'

human_orth <- read.table(sprintf('%s/orthologs/human_orths.txt', data_dir), header = TRUE, fill = TRUE, sep='\t', stringsAsFactors = F)
human_orth <- human_orth %>%
  select(Gene.stable.ID, Saccharomyces.cerevisiae.gene.stable.ID, 
         Caenorhabditis.elegans.gene.stable.ID, 
         Fruitfly.gene.stable.ID) %>%
  rename(human=Gene.stable.ID, 
         yeast=Saccharomyces.cerevisiae.gene.stable.ID,
         worm=Caenorhabditis.elegans.gene.stable.ID,
         fly=Fruitfly.gene.stable.ID) %>%
  filter(human %in% p_gene_list) %>%
  distinct()


orth_ratio <- function(human_pairs) {

p_gene_list <- c(human_pairs$gene1, human_pairs$gene2)

prediction_orths <-  human_pairs %>%
  select(gene1, gene2) %>%
  left_join(human_orth, by=c('gene1' =  'human')) %>%
  left_join(human_orth, by=c('gene2' =  'human')) %>%
  distinct()

prediction_orths <- replace(prediction_orths, is.na(prediction_orths), "") 

head(prediction_orths, 100)

prediction_orths <- prediction_orths %>% 
  mutate(yeast_o=(yeast.x!='' & yeast.x!=''),
         worm_o=(worm.x!='' & worm.x!=''),
         fly_o=(fly.x!='' & fly.x!=''))
         
orth_summary <- prediction_orths %>%
  select(gene1, gene2, yeast_o, worm_o, fly_o) %>%
  distinct()
  
print(sprintf('yeast - %s', sum(orth_summary$yeast_o) / length(orth_summary$yeast_o)))
print(sprintf('worm - %s', sum(orth_summary$worm_o) / length(orth_summary$worm_o)))
print(sprintf('fly - %s', sum(orth_summary$fly_o) / length(orth_summary$fly_o)))

}

print('training')
human_training <- read.csv(sprintf('%s/training/human_features.csv', data_dir), sep='\t', header=TRUE, fill=T, stringsAsFactors = F) %>%
  filter(sl==1)
orth_ratio(human_training)

print('predictions')
human_predcitions<- read.csv('results/recent/human_predictions.csv', sep=' ', stringsAsFactors = F)
orth_ratio(human_predictions)