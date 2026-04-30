library(ggplot2)
library(igraph)
library(caret)
library(mlbench)
library(plotROC)
library(pROC)
library(dplyr)
library(doMC)
registerDoMC(cores = 4)

# Define feature sets
node_features <- c('betweenness.dist', 'constraint.dist', 'closeness.dist', 'coreness.dist', 'degree.dist', 'eccentricity.dist', 'eigen_centrality.dist', 'hub_score.dist', 'neighborhood1.size.dist', 'neighborhood2.size.dist', 'neighborhood5.size.dist', 'neighborhood6.size.dist')
node_ind_features <- c('betweenness1', 'constraint1', 'closeness1', 'coreness1', 'degree1', 'eccentricity1', 'eigen_centrality1', 'hub_score1',  'neighborhood2.size1', 'page_rank1', 'betweenness2', 'constraint2', 'closeness2', 'coreness2', 'degree2', 'eccentricity2', 'eigen_centrality2', 'hub_score2', 'neighborhood2.size2', 'page_rank2')
pair_features <- c('cohesion', 'mutual_neighbours', 'shortest_path')
go_features <- c('shared_go_count_p', 'shared_go_count_f', 'shared_go_count_c')

print('======================data being trained')
print('loading data')

# Setup cross-validation
control <- trainControl(method="cv", summaryFunction=twoClassSummary, classProbs=TRUE,
                        savePredictions = TRUE)

# Load and prepare training data
human_training1 <- read.csv("~/Documents/GitHub/SL_project/SLant_test.csv", header=TRUE) %>%
  select(-wiki_gene1, -wiki_gene2) %>%
  rename(sl = label)

human_training2 <- read.csv("~/Documents/GitHub/SL_project/SLant_train.csv", header=TRUE) %>%
  select(-wiki_gene1, -wiki_gene2) %>%
  rename(sl = label)

# Combine the two training datasets
human_training <- rbind(human_training1, human_training2)

# Continue with processing
human_training <- human_training %>%
  select(all_of(c('gene1', 'gene2', node_features, node_ind_features, pair_features, go_features, 'sl'))) %>%
  na.omit()
human_training$sl <- factor(human_training$sl, levels=c("negative", "positive"), labels=c("neg", "pos"))

# Train the model
human_rf <- train(sl ~ ., data=select(human_training, -gene1, -gene2), 
                  method='ranger', 
                  trControl=control, 
                  tuneLength=5, 
                  metric="ROC", 
                  preProc=c("center", "scale"))

# Load prediction dataset
human_prediction <- read.csv("~/Documents/GitHub/SL_project/Unknown_SLant.csv", header=TRUE) %>%
  select(-name1, -name2)

# Prepare prediction data with same feature selection and preprocessing
human_prediction <- human_prediction %>%
  select(all_of(c('gene1', 'gene2', node_features, node_ind_features, pair_features, go_features))) %>%
  na.omit()

# Predict probabilities and classes
predictions <- predict(human_rf, newdata = select(human_prediction, -gene1, -gene2), type = "prob")
predicted_classes <- predict(human_rf, newdata = select(human_prediction, -gene1, -gene2), type = "raw")

# Combine results with original gene pairs
prediction_results <- cbind(
  human_prediction[, c('gene1', 'gene2')], 
  predicted_classes, 
  predictions
)

# Rename columns for clarity
colnames(prediction_results)[3:5] <- c("Predicted_Class", "Probability_Negative", "Probability_Positive")

# Optional: Print summary of predictions
print("Prediction Summary:")
print(table(prediction_results$Predicted_Class))

# Save prediction results
write.csv(prediction_results, "~/Documents/GitHub/SL_project/prediction_output.csv", row.names = FALSE)