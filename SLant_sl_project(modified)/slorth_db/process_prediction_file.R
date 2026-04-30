

process_predictions <- function(predictions, organism) {
  
  print('Read data')
  predictions <- read.csv(sprintf('%s/results/used_in_slorth/%s_predictions_%s_%s.csv', data_dir, tolower(organism), gi_tag, tag), sep=' ')
  id_map <- read.csv(sprintf('%s/id_maps/%s_id_map.txt', data_dir, tolower(organism)), sep='\t') %>%
    select(Gene.ID, Associated.Gene.Name)

  print('merge data')
  predictions_processed <- predictions %>%
    select(gene1, gene2, consensus) %>%
    filter(consensus>0.70) %>%
    left_join(id_map, c('gene1' = 'Gene.ID')) %>%
    left_join(id_map, c('gene2' = 'Gene.ID')) %>%
    mutate_(organism=quote(orgs[organism])) %>%
    mutate(source='Slorth', type=toupper(gi_tag), refs='-') %>%
    select(gene1=Associated.Gene.Name.x, gene2=Associated.Gene.Name.y, id1=gene1, id2=gene2, type, organism, source, refs, score=consensus) %>%
    distinct()

  print('Write data')
  write.table(predictions_processed, sprintf('%s/webapp_data/%s_prediction_slorth_%s_%s.csv', data_dir, tolower(organism), gi_tag, tag), sep='\t', quote=F, row.names=F)
  return(predictions_processed)
}

h = process_predictions(human_predictions, 'Human')
str(h)
process_predictions(yeast_predictions, 'Yeast')
if(gi_tag == 'sl') {
process_predictions(fly_predictions, 'Fly')
process_predictions(worm_predictions, 'Worm')
process_predictions(pombe_predictions, 'Pombe')
}



