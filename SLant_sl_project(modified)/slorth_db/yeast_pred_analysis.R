library(dplyr)

bg_pairs <- read.table(sprintf('webapp_data/%s_biogrid_pairs.csv', tolower('yeast')), sep='\t', header=T, stringsAsFactors = F)
head(bg_pairs)
predictions <- read.csv(sprintf('~/phd/projects/synthetic_lethal/slorth/r_pipeline/results/recent/%s_predictions.csv', tolower('yeast')), sep=' ')
head(predictions)
joined <- bg_pairs %>%
  left_join(predictions, by=c('id1'='gene1', 'id2'='gene2')) %>%
  na.omit()


ratio_np <- function(n) {
both <- joined %>%
  filter(score==n, consensus > 0.5)
np <- joined %>%
  filter(score==n, consensus < 0.5)

return(count(both) / (count(np) + count(both)))

}
  

ratio_np(1)
ratio_np(2)
ratio_np(3)


