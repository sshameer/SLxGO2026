rm(list=ls(all=TRUE)) 

library(ggplot2)
library(igraph)
library(caret)
library(mlbench)
library(plotROC)
library(pROC)
library(dplyr)

library(doMC)
registerDoMC(cores = 4)

set.seed(0)
gi_tag <- 'ssl'
tag <- 'san_go'

node_features <- c('betweenness.dist', 'constraint.dist', 'closeness.dist', 'coreness.dist', 'degree.dist', 'eccentricity.dist', 'eigen_centrality.dist', 'hub_score.dist', 'neighborhood1.size.dist', 'neighborhood2.size.dist', 'neighborhood5.size.dist', 'neighborhood6.size.dist')
node_ind_features <- c('betweenness1', 'constraint1', 'closeness1', 'coreness1', 'degree1', 'eccentricity1', 'eigen_centrality1', 'hub_score1',  'neighborhood2.size1', 'page_rank1', 'betweenness2', 'constraint2', 'closeness2', 'coreness2', 'degree2', 'eccentricity2', 'eigen_centrality2', 'hub_score2', 'neighborhood2.size2', 'page_rank2')
pair_features <- c('cohesion', 'mutual_neighbours', 'shortest_path')
community_features <- c('cross', 'share_community')
go_features <- c('shared_go_count_p', 'shared_go_count_f', 'shared_go_count_c')
slant <- c('gene1', 'gene2', node_features, pair_features, community_features, 'sl')
sinatra <- c('gene1', 'gene2', 'betweenness1', 'closeness1', 'degree1', 'eccentricity1', 'eigen_centrality1', 'neighborhood2.size1', 'page_rank1', 'betweenness2', 'closeness2', 'degree2', 'eccentricity2', 'eigen_centrality2', 'neighborhood2.size2', 'page_rank2', 'mutual_neighbours', 'shortest_path', 'sl')


process_training_data <- function(features) {
		      
  print('preprocess features')
  print(str(features))
  features %>%
    	   mutate(cross=as.integer(cross), share_community=as.integer(share_community))
  print('remove go term node features')
  print('remove individual node features') 
  print('select sinatra features')
  features <- features %>%
    	   select(one_of(slant))
print('completed preprocessing features')
print(str(features))   

print('Normalise feature data')
  genes <- features %>% select(gene1, gene2)
  labels <- features %>% select(sl)
  features <- features %>%
  	   select(-gene1, -gene2, -sl) ### Only inlcude secondary features
  # #features <- features %>%
  #   #mutate_all(scale)
  # 
  preprocessParams <- preProcess(features, method=c("range"))
  features <- predict(preprocessParams, features)
  
  
  training <- cbind(genes, features, labels)
  
  training <- training %>%
    na.omit()
  print(sprintf('%s /  %s', sum(training$sl), length(training$sl)))
  
  print('Undersample and extract unlabelled')
  print('make non_sl')
  #print(str(training))
  print(head(training))
  ratio <- 1 ###  To change ratio between sl and non-sl
  non_sl <- filter(training, sl==0) 
  print('make non_sl_pairs')
  non_sl_pairs <- sample_n(non_sl, nrow(filter(training, sl==1))*ratio)
  print('Make unlabelled')
  unlabelled <- anti_join(non_sl, non_sl_pairs)
  print('Make sl_pairs')
  sl_pairs <- filter(training, sl==1) 
  print('Make training')
  training <- rbind(non_sl_pairs, sl_pairs)
  
  # print('randomise order of training data')
  # training <- training[sample(nrow(training)),]
  # unlabelled<- unlabelled[sample(nrow(unlabelled)),]
  
  # Make test subset
  trainIndex <- createDataPartition(training$sl, p = .5, 
                                    list = FALSE, 
                                    times = 1)
  testing  <- training[-trainIndex,]
  training <- training[ trainIndex,]
  
  training_genes <- training %>% select(gene1, gene2)
  testing_genes <- testing %>% select(gene1, gene2)

  print('before filter')
  print(nrow(training))
  print(nrow(testing))
  print(table(training$sl))
  print(table(testing$sl))


  #### remove testpairs with genes from training pairs
  #training_gene_list <- unique(c(training_genes$gene1, training_genes$gene2))
  #train_filter = head(training_gene_list, length(training_gene_list)/2)
  #test_filter = tail(training_gene_list, length(training_gene_list)/2)

  
  
  #testing <- testing %>%
  #  	  filter(!gene1 %in% test_filter & !gene2 %in% test_filter )
  #training <- training %>%
  #	  filter(!gene1 %in% train_filter & !gene2 %in% train_filter )
  
  print('after filter')
  print(nrow(training))
  print(nrow(testing))
  print(table(training$sl))
  print(table(testing$sl))


  unlabelled_genes <- unlabelled %>% select(gene1, gene2)
  
  training <- training %>% select(-gene1, -gene2)
  testing <- testing %>% select(-gene1, -gene2)
  unlabelled <- unlabelled %>% select(-gene1, -gene2)
  
  training$sl <- factor(make.names(training$sl))
  testing$sl <- factor(make.names(testing$sl))
  unlabelled$sl <- factor(make.names(unlabelled$sl))
  
  return(list('training'=training, 'testing'=testing, 'ul'=unlabelled, 'training_genes'=training_genes, 'testing_genes'=testing_genes, 'ul_genes' = unlabelled_genes))   # (c(training, unlabelled))
}

feature_processing <- function(training) {
  ### feature selection
  x <- training %>%
    select(-sl)
  y <- training %>%
    select(sl)
  control <- rfeControl(functions=rfFuncs, method="cv", number=5)
  results <- rfe(x, y$sl, sizes=c(1:22), rfeControl=control)
  print(results)
  predictors(results)
  plot(results)
  important <- as.vector(unlist(results$optVariables[1:5]))
  return(important)
}

run_the_figures <- function(features) {
  print('SL pairs / Total pairs')
  sprintf('%s / %s', sum(features$sl), length(features$sl))
  
}



data_dir <- '/home/g/gb/gb293/lustre/phd/data'
gi_tag <- 'sl'

organism_name <- 'human'
human_features <- read.table(sprintf('%s/training/%s_full_features_%s.csv', data_dir, organism_name, gi_tag), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)
print(dim(filter(human_features, sl==1)))
head(human_features)
human_data <- process_training_data(human_features)
head(human_data)
human_training <- human_data[['training']]
head(human_training)
training_genes <- human_data[['training_genes']]
human_testing <- human_data[['testing']]
testing_genes <- human_data[['testing_genes']]
human_unlabelled <- human_data[['ul']]
unlabelled_genes <- human_data[['ul_genes']]
print(sprintf('%s balance', organism_name))
print(nrow(human_training))
print(table(human_training$sl))
print(sprintf('%s balance', organism_name))
print(nrow(human_testing))
print(table(human_testing$sl))

write.table(human_training, sprintf('%s/training/%s_training_%s.csv', data_dir, organism_name, gi_tag), row.names = F, sep='\t', quote = F)
head(human_features)

rm(human_features)

organism_name <- 'yeast'
yeast_features <- read.table(sprintf('%s/training/%s_filtered_features_%s.csv', data_dir, organism_name, gi_tag), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)
table(yeast_features$sl)
yeast_data <- process_training_data(yeast_features)
yeast_training <- yeast_data[['training']]
yeast_training_genes <- yeast_data[['training_genes']]
yeast_testing <- yeast_data[['testing']]
yeast_testing_genes <- yeast_data[['testing_genes']]
yeast_unlabelled <- yeast_data[['ul']]
yeast_unlabelled_genes <- yeast_data[['ul_genes']]
write.table(yeast_training, sprintf('%s/training/%s_training_%s.csv', data_dir, organism_name, gi_tag), row.names = F, sep='\t', quote = F)

rm(yeast_features)

organism_name <- 'worm'

worm_features <- read.table(sprintf('%s/training/%s_full_features_%s.csv', data_dir, organism_name, gi_tag), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)

worm_data <- process_training_data(worm_features)
worm_training <- worm_data[['training']]
worm_training_genes <- worm_data[['training_genes']]
worm_testing <- worm_data[['testing']]
worm_testing_genes <- worm_data[['testing_genes']]
worm_unlabelled <- worm_data[['ul']]
worm_unlabelled_genes <- worm_data[['ul_genes']]
write.table(worm_training, sprintf('%s/training/%s_training_%s.csv', data_dir, organism_name, gi_tag), row.names = F, sep='\t', quote = F)

rm(worm_features)


organism_name <- 'fly'
fly_features <- read.table(sprintf('%s/training/%s_full_features_%s.csv', data_dir, organism_name, gi_tag), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)

fly_data <- process_training_data(fly_features)
fly_training <- fly_data[['training']]
fly_training_genes <- fly_data[['training_genes']]
fly_testing <- fly_data[['testing']]
fly_testing_genes <- fly_data[['testing_genes']]
fly_unlabelled <- fly_data[['ul']]
fly_unlabelled_genes <- fly_data[['ul_genes']]


write.table(fly_training, sprintf('%s/training/%s_training_%s.csv', data_dir, organism_name, gi_tag), row.names = F, sep='\t', quote = F)

rm(fly_features)

 
organism_name <- 'pombe'
pombe_features <- read.table(sprintf('%s/training/%s_filtered_features_%s.csv', data_dir, organism_name, gi_tag), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)
pombe_data <- process_training_data(pombe_features)
pombe_training <- pombe_data[['training']]
pombe_training_genes <- pombe_data[['training_genes']]
pombe_testing <- pombe_data[['testing']]
pombe_testing_genes <- pombe_data[['testing_genes']]
pombe_unlabelled <- pombe_data[['ul']]
pombe_unlabelled_genes <- pombe_data[['ul_genes']]

write.table(pombe_training, sprintf('%s/training/%s_training_%s.csv', data_dir, organism_name, gi_tag), row.names = F, sep='\t', quote = F)

rm(pombe_features)


### Feature selection

### create a smaller segment for yeast (the full version takes too long!)
# yeastIndex <- createDataPartition(yeast_training$sl, p = .2, 
#                                   list = FALSE, 
#                                   times = 1)
# yeast_training_subset  <- yeast_training[yeastIndex,]
# 
# flyIndex <- createDataPartition(fly_training$sl, p = .4, 
#                                   list = FALSE, 
#                                   times = 1)
# fly_training_subset  <- fly_training[flyIndex,]
# 
# 
# 
human_importance <- feature_processing(human_training)
#yeast_importance <- feature_processing(yeast_training)
#worm_importance <- feature_processing(worm_training)
#fly_importance <- feature_processing(fly_training)
#pombe_importance <- feature_processing(pombe_training)
# 
# 
# features <- unique( c(human_importance, yeast_importance, worm_importance, fly_importance, pombe_importance) )
# 
# human_training_top_f <- human_training %>%
#   select_(.dots=human_importance, 'sl')

### Cross validation

#control <- trainControl(method="repeatedcv", number=5, repeats=2, summaryFunction=twoClassSummary, classProbs=TRUE, savePredictions = T)

control <- trainControl(method="cv", summaryFunction=twoClassSummary, classProbs=T,
                        savePredictions = T)

print('======================data being trained')
print(str(human_training))
print(table(human_training$sl))

human_rf <- train(sl~., data=human_training, method='ranger', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))
yeast_rf <- train(sl~., data=yeast_training, method='ranger', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))
worm_rf <- train(sl~., data=worm_training, method='ranger', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))
fly_rf <- train(sl~., data=fly_training, method='ranger', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))
pombe_rf <- train(sl~., data=pombe_training, method='ranger', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))

### Make two test sets one for consensus training and the other for testing the consensus

#########

cross_species_predictions <- function(test_data, label) {
  # Make predictions on human data from other models
  human_pred <- predict(human_rf, newdata=test_data, type="prob")
  yeast_pred <- predict(yeast_rf, newdata=test_data, type="prob")
  worm_pred <- predict(worm_rf, newdata=test_data, type="prob")
  fly_pred <- predict(fly_rf, newdata=test_data, type="prob")
  pombe_pred <- predict(pombe_rf, newdata=test_data, type="prob")

  
  predictions_m <- data.frame('human'=human_pred[,2], 'yeast'=yeast_pred[,2], 'worm'=worm_pred[,2], 'fly'=fly_pred[,2], 'pombe'=pombe_pred[,2])
  predictions_m <- predictions_m  %>% mutate(sl=test_data$sl)
  
  testIndex <- createDataPartition(predictions_m$sl, p = .25, 
                                   list = FALSE, 
                                   times = 1)
  pred_train  <- predictions_m[-testIndex,]
  pred_test <- predictions_m[ testIndex,]
  pred_train_genes <- testing_genes[-testIndex,]
  pred_test_genes <- testing_genes[ testIndex,]
  
  
  control <- trainControl(method="cv", summaryFunction=twoClassSummary, classProbs=T,
                          savePredictions = T)
  consensus_fit <- train(sl~., data=pred_train, method='glmboost', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))
  print('Consensus fit scores')
  consensus_pred <- predict(consensus_fit, newdata=pred_test, type="prob")
  
  human_roc <- roc(test_data$sl, human_pred$X1) # Draw ROC curve.
  #plot(result.roc, print.thres="best", print.thres.best.method="closest.topleft")
  human_coords <- coords(human_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))
  print(human_coords)#to get threshold and accuracy
  
  yeast_roc <- roc(test_data$sl, yeast_pred$X1) # Draw ROC curve.
  yeast_coords <- coords(yeast_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))
  
  worm_roc <- roc(test_data$sl, worm_pred$X1) # Draw ROC curve.
  worm_coords <- coords(worm_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))
   
  fly_roc <- roc(test_data$sl, fly_pred$X1) # Draw ROC curve.
  fly_coords <- coords(fly_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))

  pombe_roc <- roc(test_data$sl, pombe_pred$X1) # Draw ROC curve.
  pombe_coords <- coords(pombe_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))
  
  consensus_roc <- roc(pred_test$sl, consensus_pred[,2]) # Draw ROC curve.
  consensus_coords <- coords(consensus_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))
  
  interval = 0.2
  breaks = seq(0, 1, interval)
  
  roc_plot <- ggplot() +
    geom_segment(aes(x = 0, y = 1, xend = 1,yend = 0), alpha = 0.5) +
    geom_step() +
    geom_path(aes(x=human_roc$specificities, y=human_roc$sensitivities, colour='Human')) +
    geom_path(aes(x=yeast_roc$specificities, y=yeast_roc$sensitivities, colour='Yeast')) +
    geom_path(aes(x=worm_roc$specificities, y=worm_roc$sensitivities, colour='Worm')) +
    geom_path(aes(x=fly_roc$specificities, y=fly_roc$sensitivities, colour='Fly')) +
    geom_path(aes(x=pombe_roc$specificities, y=pombe_roc$sensitivities, colour='Pombe')) +
    geom_path(aes(x=consensus_roc$specificities, y=consensus_roc$sensitivities, colour='Consensus')) +
    scale_x_reverse(name = "Specificity",limits = c(1,0), breaks = breaks, expand = c(0.001,0.001)) +
    scale_y_continuous(name = "Sensitivity", limits = c(0,1), breaks = breaks, expand = c(0.001, 0.001)) +
    ggtitle(sprintf('%s cross-species validation with consensus', label)) +
    annotate("text", x = interval/2 + 0.1, y = interval/2, vjust = 0, label = paste("Consensus AUC \t",sprintf("%.3f",consensus_roc$auc), "\n", 
                                                                                    "Human AUC \t",sprintf("%.3f",human_roc$auc), "\n",
                                                                                    "Yeast AUC \t",sprintf("%.3f",yeast_roc$auc), "\n",
                                                                                    "Fly AUC \t",sprintf("%.3f",fly_roc$auc), "\n",
                                                                                    "Pombe AUC \t",sprintf("%.3f",pombe_roc$auc), "\n",
                                                                                    "Worm AUC \t",sprintf("%.3f",worm_roc$auc), "\n"))
  human_roc

  ggsave(sprintf('%s/results/recent/%s_roc_%s_%s.pdf', data_dir, label, gi_tag, tag), roc_plot)
  return(consensus_fit)
}

human_consensus <- cross_species_predictions(human_testing, 'Human')
yeast_consensus <- cross_species_predictions(yeast_testing, 'Yeast')
worm_consensus <- cross_species_predictions(worm_testing, 'Worm')
fly_consensus <- cross_species_predictions(fly_testing, 'Fly')
pombe_consensus <- cross_species_predictions(pombe_testing, 'Pombe')


# Make prediction set from unlabelled pairs using all models
predict_unlabelled <- function(unlabelled_data, unlabelled_gene_names, model_consensus) {
  human_pred_ul <- predict(human_rf, newdata=unlabelled_data, type="prob")
  yeast_pred_ul <- predict(yeast_rf, newdata=unlabelled_data, type="prob")
  worm_pred_ul <- predict(worm_rf, newdata=unlabelled_data, type="prob")
  fly_pred_ul <- predict(fly_rf, newdata=unlabelled_data, type="prob")
  pombe_pred_ul <- predict(pombe_rf, newdata=unlabelled_data, type="prob")
  
  predictions_ul <- data.frame('human'=human_pred_ul[,2], 'yeast'=yeast_pred_ul[,2]) # , 'worm'=worm_pred_ul[,2], 'fly'=fly_pred_ul[,2], 'pombe'=pombe_pred_ul[,2])
  consensus_pred <- predict(model_consensus, newdata=predictions_ul, type="prob")
  predictions_ul<- predictions_ul %>% mutate('consensus'=consensus_pred[,2], 'gene1'=unlabelled_gene_names[['gene1']], 'gene2'=unlabelled_gene_names[['gene2']])
  predictions_ul_top <- predictions_ul %>% filter(consensus>0.0)
  return(predictions_ul_top)
}


predictions_graph <- function(predictions, training, training_gene_names, testing, testing_gene_names) {
predicted_pairs <- predictions %>%
  mutate(p=consensus) %>%
  select(gene1, gene2, p)
training_pairs <- cbind(training_gene_names, training) %>%
                  filter(sl=='X1') %>%
                  select(gene1, gene2) %>%
                  mutate(p=1)
testing_pairs <- cbind(testing_gene_names, testing) %>%
                  filter(sl=='X1') %>%
                  select(gene1, gene2) %>%
                  mutate(p=1)
pairs_complete <- rbind(predicted_pairs, training_pairs, testing_pairs)

nodes <- unique(as.vector(as.matrix(pairs_complete[,c("gene1", "gene2")])))
g <- graph_from_data_frame(d=pairs_complete[,c("gene1", "gene2")], vertices=nodes, directed=F)
E(g)$weight <- pairs_complete$p
return(g)
}


#human_predictions <- predict_unlabelled(human_unlabelled, unlabelled_genes, human_consensus)
#write.table(human_predictions, sprintf('%s/results/recent/human_predictions_%s.csv', data_dir, gi_tag))
#yeast_predictions <- predict_unlabelled(yeast_unlabelled, yeast_unlabelled_genes, yeast_consensus)
#write.table(yeast_predictions, sprintf('%s/results/recent/yeast_predictions_%s.csv', data_dir, gi_tag))

# worm_predictions <- predict_unlabelled(worm_unlabelled, worm_unlabelled_genes, worm_consensus)
# write.table(worm_predictions, sprintf('%s/results/recent/worm_predictions.csv', data_dir))
# fly_predictions <- predict_unlabelled(fly_unlabelled, fly_unlabelled_genes, fly_consensus)
# write.table(fly_predictions, sprintf('%s/results/recent/fly_predictions.csv', data_dir))
# pombe_predictions <- predict_unlabelled(pombe_unlabelled, pombe_unlabelled_genes, pombe_consensus)
# write.table(pombe_predictions, sprintf('%s/results/recent/pombe_predictions.csv', data_dir))


#human_graph <- predictions_graph(human_predictions, human_training, training_genes, human_testing, testing_genes)
#write_graph(human_graph, sprintf('%s/results/networks/human_complete_%s.gml', data_dir, gi_tag), format = c("gml"))
# yeast_graph <- predictions_graph(yeast_predictions, yeast_training, yeast_training_genes, yeast_testing, yeast_testing_genes)
# write_graph(yeast_graph, 'results/networks/yeast_complete.gml', format = c("gml"))
# worm_graph <- predictions_graph(worm_predictions, worm_training, worm_training_genes, worm_testing, worm_testing_genes)
# write_graph(worm_graph, 'results/networks/worm_complete.gml', format = c("gml"))
# fly_graph <- predictions_graph(fly_predictions, fly_training, fly_training_genes, fly_testing, fly_testing_genes)
# write_graph(worm_graph, 'results/networks/fly_complete.gml', format = c("gml"))
# pombe_graph <- predictions_graph(pombe_predictions, pombe_training, pombe_training_genes, pombe_testing, pombe_testing_genes)
# write_graph(pombe_graph, 'results/networks/pombe_complete.gml', format = c("gml"))



