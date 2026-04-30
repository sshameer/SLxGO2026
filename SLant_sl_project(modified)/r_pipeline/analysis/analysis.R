library(ggplot2)
library(igraph)
library(caret)
library(mlbench)
library(plotROC)
library(pROC)
library(dplyr)

library(doMC)
registerDoMC(cores = 4)

# set.seed(0)


node_features <- c('betweenness.dist', 'constraint.dist', 'closeness.dist', 'coreness.dist', 'degree.dist', 'eccentricity.dist', 'eigen_centrality.dist', 'hub_score.dist', 'neighborhood1.size.dist', 'neighborhood2.size.dist', 'neighborhood5.size.dist', 'neighborhood6.size.dist')
node_ind_features <- c('betweenness1', 'constraint1', 'closeness1', 'coreness1', 'degree1', 'eccentricity1', 'eigen_centrality1', 'hub_score1',  'neighborhood2.size1', 'page_rank1', 'betweenness2', 'constraint2', 'closeness2', 'coreness2', 'degree2', 'eccentricity2', 'eigen_centrality2', 'hub_score2', 'neighborhood2.size2', 'page_rank2')
pair_features <- c('cohesion', 'mutual_neighbours', 'shortest_path')
#community_features <- c('share_community')
go_features <- c('shared_go_count_p', 'shared_go_count_f', 'shared_go_count_c')

slant <- c('gene1', 'gene2', node_features, node_ind_features, pair_features, go_features, 'sl') # pair_features
sin <- c('gene1', 'gene2', node_ind_features, 'mutual_neighbours', 'shortest_path', 'sl')

# data_dir <- "C:/Users/HP/Documents/Github/data_dir"
data_dir <- "/home/user-kp/Documents/GitHub/data_dir"
gi_tag <- 'sl'
tag <- 'all'
feature_tag <- 'slant'
model <- slant

print('======================data being trained')

print('loading data')


control <- trainControl(method="cv", summaryFunction=twoClassSummary, classProbs=T,
                        savePredictions = T)

human_training <- read.table(sprintf('%s/training/%s_training_%s_%s.csv', data_dir, 'human', gi_tag, tag), sep='\t', header=T) %>%
  select(one_of(model)) %>%
  na.omit()
human_training$sl <- factor(human_training$sl, levels=c(0, 1), labels=c("neg", "pos"))
human_rf <- train(sl~., data=select(human_training, -gene1, -gene2), method='ranger', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))

yeast_training <- read.table(sprintf('%s/training/%s_training_%s_%s.csv', data_dir, 'yeast', gi_tag, tag), sep='\t', header=T) %>%
  select(one_of(model)) %>%
  na.omit()
yeast_training$sl <- factor(yeast_training$sl, levels=c(0, 1), labels=c("neg", "pos"))
yeast_rf <- train(sl~., data=select(yeast_training, -gene1, -gene2), method='ranger', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))
print(yeast_rf)

worm_training <- read.table(sprintf('%s/training/%s_training_%s_%s.csv', data_dir, 'worm', gi_tag, tag), sep='\t', header=T) %>%
  select(one_of(model)) %>%
  na.omit()
worm_training$sl <- factor(worm_training$sl, levels=c(0, 1), labels=c("neg", "pos"))
worm_rf <- train(sl~., data=select(worm_training, -gene1, -gene2), method='ranger', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))

fly_training <- read.table(sprintf('%s/training/%s_training_%s_%s.csv', data_dir, 'fly', gi_tag, tag), sep='\t', header=T) %>%
  select(one_of(model)) %>%
  na.omit()
fly_training$sl <- factor(fly_training$sl, levels=c(0, 1), labels=c("neg", "pos"))
fly_rf <- train(sl~., data=select(fly_training, -gene1, -gene2), method='ranger', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))

# pombe_training <- read.table(sprintf('%s/training/%s_training_%s_%s.csv', data_dir, 'pombe', gi_tag, tag), sep='\t', header=T) %>%
#   select(one_of(model)) %>%
#   na.omit()
# pombe_training$sl <- factor(pombe_training$sl, levels=c(0, 1), labels=c("neg", "pos"))
# pombe_rf <- train(sl~., data=select(pombe_training, -gene1, -gene2), method='ranger', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))
# print(pombe_rf)

### Make two test sets one for consensus training and the other for testing the consensus

#########

cross_species_predictions <- function(test_data, label) {
  # Make predictions on human data from other models
  human_pred <- predict(human_rf, newdata=test_data, type="prob")
  yeast_pred <- predict(yeast_rf, newdata=test_data, type="prob")
  worm_pred <- predict(worm_rf, newdata=test_data, type="prob")
  fly_pred <- predict(fly_rf, newdata=test_data, type="prob")
  # pombe_pred <- predict(pombe_rf, newdata=test_data, type="prob")
  
  print("check1")

  # predictions_m <- data.frame('human'=human_pred[,2], 'yeast'=yeast_pred[,2], 'worm'=worm_pred[,2], 'fly'=fly_pred[,2], 'pombe'=pombe_pred[,2])
  predictions_m <- data.frame('human'=human_pred[,2], 'yeast'=yeast_pred[,2], 'worm'=worm_pred[,2], 'fly'=fly_pred[,2])
  predictions_m$sl <- factor(test_data$sl, levels=c(0,1), labels=c("neg", "pos"))
  # predictions_m <- predictions_m  %>% mutate(sl=test_data$sl)
  
  print("check2")

  testIndex <- createDataPartition(predictions_m$sl, p = .25,
                                   list = FALSE,
                                   times = 1)
  pred_train  <- predictions_m[-testIndex,]
  pred_test <- predictions_m[ testIndex,]

  print("check3")
  
  control <- trainControl(method="cv", summaryFunction=twoClassSummary, classProbs=T,
                          savePredictions = T)
  print("check3.1")
  consensus_fit <- train(sl~., data=pred_train, method='glmboost', trControl=control, tuneLength=5, metric="ROC", preProc=c("center", "scale"))
  print('Consensus fit scores')
  consensus_pred <- predict(consensus_fit, newdata=pred_test, type="prob")
  
  print("check4")

  human_roc <- roc(test_data$sl, human_pred$pos) # Draw ROC curve.
  #plot(result.roc, print.thres="best", print.thres.best.method="closest.topleft")
  human_coords <- coords(human_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))
  print(human_coords)#to get threshold and accuracy
  
  print("check5")

  yeast_roc <- roc(test_data$sl, yeast_pred$pos) # Draw ROC curve.
  yeast_coords <- coords(yeast_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))

  worm_roc <- roc(test_data$sl, worm_pred$pos) # Draw ROC curve.
  worm_coords <- coords(worm_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))

  fly_roc <- roc(test_data$sl, fly_pred$pos) # Draw ROC curve.
  fly_coords <- coords(fly_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))

  # pombe_roc <- roc(test_data$sl, pombe_pred$pos) # Draw ROC curve.
  # pombe_coords <- coords(pombe_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))

  consensus_roc <- roc(pred_test$sl, consensus_pred[,2]) # Draw ROC curve.
  consensus_coords <- coords(consensus_roc, "best", best.method="closest.topleft", ret=c("threshold", "accuracy"))

  print("check6")
  
  interval = 0.2
  breaks = seq(0, 1, interval)

  roc_plot <- ggplot() +
    geom_segment(aes(x = 0, y = 1, xend = 1,yend = 0), alpha = 0.5) +
    geom_step() +
    geom_path(aes(x=human_roc$specificities, y=human_roc$sensitivities, colour='Human')) +
    geom_path(aes(x=yeast_roc$specificities, y=yeast_roc$sensitivities, colour='Yeast')) +
    geom_path(aes(x=worm_roc$specificities, y=worm_roc$sensitivities, colour='Worm')) +
    geom_path(aes(x=fly_roc$specificities, y=fly_roc$sensitivities, colour='Fly')) +
    geom_path(aes(x=consensus_roc$specificities, y=consensus_roc$sensitivities, colour='Consensus')) +
    scale_x_reverse(name = "Specificity",limits = c(1,0), breaks = breaks, expand = c(0.001,0.001)) +
    scale_y_continuous(name = "Sensitivity", limits = c(0,1), breaks = breaks, expand = c(0.001, 0.001)) +
    ggtitle(sprintf('%s cross-species validation', label)) +
    annotate("text", x = interval/2 + 0.1, y = interval/2, vjust = 0, label = paste("Consensus AUC \t",sprintf("%.3f",consensus_roc$auc), "\n",
                                                                                    "Human AUC \t",sprintf("%.3f",human_roc$auc), "\n",
                                                                                    "Yeast AUC \t",sprintf("%.3f",yeast_roc$auc), "\n",
                                                                                    "Fly AUC \t",sprintf("%.3f",fly_roc$auc), "\n",
                                                                                    "Worm AUC \t",sprintf("%.3f",worm_roc$auc)))
  
  print("check7")
  
  ggsave(sprintf('%s/results/recent/%s_roc_%s_%s_%s_old.pdf', data_dir, label, gi_tag, tag, feature_tag), roc_plot)
  print(' *********************  human_roc$auc  ******************* ')
  print(human_roc$auc)
  return(consensus_fit)
}


human_testing <- read.table(sprintf('%s/training/%s_testing_%s_%s.csv', data_dir, 'human', gi_tag, tag), sep='\t', header=T) %>%
  select(one_of(model)) %>%
  na.omit()
human_consensus <- cross_species_predictions(human_testing, 'Human')
# 
# yeast_testing <- read.table(sprintf('%s/training/%s_testing_%s_%s_old.csv', data_dir, 'yeast', gi_tag, tag), sep='\t', header=T) %>%
#   select(one_of(model)) %>%
#   na.omit()
# yeast_consensus <- cross_species_predictions(yeast_testing, 'Yeast')
# 
# worm_testing <- read.table(sprintf('%s/training/%s_testing_%s_%s.csv', data_dir, 'worm', gi_tag, tag), sep='\t', header=T) %>%
#   select(one_of(model)) %>%
#   na.omit()
# worm_consensus <- cross_species_predictions(worm_testing, 'Worm')
# 
# fly_testing <- read.table(sprintf('%s/training/%s_testing_%s_%s.csv', data_dir, 'fly', gi_tag, tag), sep='\t', header=T) %>%
#   select(one_of(model)) %>%
#   na.omit()
# fly_consensus <- cross_species_predictions(fly_testing, 'Fly')

# pombe_testing <- read.table(sprintf('%s/training/%s_testing_%s_%s_old.csv', data_dir, 'pombe', gi_tag, tag), sep='\t', header=T) %>%
#   select(one_of(model)) %>%
#   na.omit()
# pombe_consensus <- cross_species_predictions(pombe_testing, 'Pombe')


# Make prediction set from unlabelled pairs using all models
predict_unlabelled <- function(unlabelled_data, model_consensus) {
  human_pred_ul <- predict(human_rf, newdata=unlabelled_data, type="prob")
  yeast_pred_ul <- predict(yeast_rf, newdata=unlabelled_data, type="prob")
  worm_pred_ul <- predict(worm_rf, newdata=unlabelled_data, type="prob")
  fly_pred_ul <- predict(fly_rf, newdata=unlabelled_data, type="prob")

  predictions_ul <- data.frame('human'=human_pred_ul[,2], 'yeast'=yeast_pred_ul[,2] , 'worm'=worm_pred_ul[,2], 'fly'=fly_pred_ul[,2])
  consensus_pred <- predict(model_consensus, newdata=predictions_ul, type="prob")
  predictions_ul<- predictions_ul %>% mutate('consensus'=consensus_pred[,2], 'gene1'=unlabelled_data[['gene1']], 'gene2'=unlabelled_data[['gene2']])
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

human_unlabelled <- read.table(sprintf('%s/training/%s_unlabelled.csv', data_dir, 'human'), sep='\t', header=T) %>%
  select(one_of(model)) %>%
  na.omit()
human_predictions <- predict_unlabelled(human_unlabelled, human_consensus)
write.table(human_predictions, sprintf('%s/results/recent/human_predictions_%s_%s.csv', data_dir, gi_tag, tag))

human_graph <- predictions_graph(human_predictions, human_training, training_genes, human_testing, testing_genes)
write_graph(human_graph, sprintf('%s/results/networks/human_complete_%s.gml', data_dir, gi_tag), format = c("gml"))


# yeast_predictions <- predict_unlabelled(yeast_unlabelled, yeast_unlabelled_genes, yeast_consensus)
# write.table(yeast_predictions, sprintf('%s/results/recent/yeast_predictions_%s_%s.csv', data_dir, gi_tag, tag))
# worm_predictions <- predict_unlabelled(worm_unlabelled, worm_unlabelled_genes, worm_consensus)
# write.table(worm_predictions, sprintf('%s/results/recent/worm_predictions_%s_%s.csv', data_dir, gi_tag, tag))
# fly_predictions <- predict_unlabelled(fly_unlabelled, fly_unlabelled_genes, fly_consensus)
# write.table(fly_predictions, sprintf('%s/results/recent/fly_predictions_%s_%s.csv', data_dir, gi_tag, tag))
# pombe_predictions <- predict_unlabelled(pombe_unlabelled, pombe_unlabelled_genes, pombe_consensus)
# write.table(pombe_predictions, sprintf('%s/results/recent/pombe_predictions_%s_%s.csv', data_dir, gi_tag, tag))


# yeast_graph <- predictions_graph(yeast_predictions, yeast_training, yeast_training_genes, yeast_testing, yeast_testing_genes)
# write_graph(yeast_graph, 'results/networks/yeast_complete.gml', format = c("gml"))
# worm_graph <- predictions_graph(worm_predictions, worm_training, worm_training_genes, worm_testing, worm_testing_genes)
# write_graph(worm_graph, 'results/networks/worm_complete.gml', format = c("gml"))
# fly_graph <- predictions_graph(fly_predictions, fly_training, fly_training_genes, fly_testing, fly_testing_genes)
# write_graph(worm_graph, 'results/networks/fly_complete.gml', format = c("gml"))
# pombe_graph <- predictions_graph(pombe_predictions, pombe_training, pombe_training_genes, pombe_testing, pombe_testing_genes)
# write_graph(pombe_graph, 'results/networks/pombe_complete.gml', format = c("gml"))



