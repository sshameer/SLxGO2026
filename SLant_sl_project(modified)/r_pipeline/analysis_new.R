library(ggplot2)
library(igraph)
library(caret)
library(mlbench)
library(plotROC)
library(pROC)
library(dplyr)
library(doMC)
library(ranger)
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

# Load and prepare training data - using read.csv instead of read.table
human_training <- read.csv("~/Documents/GitHub/SL_project/SLant_train.csv", header=TRUE) %>%
  select(-wiki_gene1, -wiki_gene2) %>%
  # Use the existing 'label' column instead of renaming
  select(all_of(c('gene1', 'gene2', node_features, node_ind_features, pair_features, go_features, 'label'))) %>%
  na.omit()

# Convert label to factor with consistent levels
human_training$label <- factor(human_training$label, levels=c("negative", "positive"))

# Train the model using 'label' instead of 'sl'
human_rf <- train(label ~ ., data=select(human_training, -gene1, -gene2), 
                  method='ranger', 
                  trControl=control, 
                  tuneLength=5, 
                  metric="ROC", 
                  preProc=c("center", "scale"))

# Load and prepare testing data
human_testing <- read.csv("~/Documents/GitHub/SL_project/SLant_test.csv", header=TRUE) %>%
  select(-wiki_gene1, -wiki_gene2) %>%
  # Keep original 'label' column
  select(all_of(c('gene1', 'gene2', node_features, node_ind_features, pair_features, go_features, 'label'))) %>%
  na.omit()

# Convert label to factor with consistent levels
human_testing$label <- factor(human_testing$label, levels=c("negative", "positive"))

# Make predictions
human_pred <- predict(human_rf, newdata=human_testing, type="prob")

# Get predicted classes based on optimal threshold
human_roc <- roc(human_testing$label, human_pred$positive)
optimal_threshold <- coords(human_roc, "best", best.method="closest.topleft")$threshold
human_pred_class <- factor(ifelse(human_pred$positive >= optimal_threshold, "positive", "negative"), 
                           levels=c("negative", "positive"))

# Extract gene pairs with incorrect predictions
false_positives <- human_testing %>%
  bind_cols(predicted = human_pred_class) %>%
  filter(label == "negative" & predicted == "positive") %>%
  select(gene1, gene2)

false_negatives <- human_testing %>%
  bind_cols(predicted = human_pred_class) %>%
  filter(label == "positive" & predicted == "negative") %>%
  select(gene1, gene2)

# Print false positives
print("============= False Positive Pairs =============")
print(false_positives)

# Print false negatives
print("============= False Negative Pairs =============")
print(false_negatives)

# Display results
print("============= ROC Analysis =============")
print(paste("AUC:", round(human_roc$auc, 4)))
print(paste("Optimal threshold:", round(optimal_threshold, 4)))

# Create confusion matrix
conf_matrix <- confusionMatrix(human_pred_class, human_testing$label, positive="positive")

print("============= Performance Metrics =============")
print(paste("Accuracy:", round(conf_matrix$overall["Accuracy"], 4)))
print(paste("Precision/PPV:", round(conf_matrix$byClass["Pos Pred Value"], 4)))
print(paste("Recall/Sensitivity:", round(conf_matrix$byClass["Sensitivity"], 4)))
print(paste("Specificity:", round(conf_matrix$byClass["Specificity"], 4)))
print(paste("F1 Score:", round(conf_matrix$byClass["F1"], 4)))

print("============= Counts =============")
print(paste("True Positives:", conf_matrix$table[2,2]))
print(paste("False Positives:", conf_matrix$table[2,1]))
print(paste("True Negatives:", conf_matrix$table[1,1]))
print(paste("False Negatives:", conf_matrix$table[1,2]))

# Plot ROC curve
# After running your model, extract ROC data
roc_data <- data.frame(
  fpr = 1 - human_roc$specificities,
  tpr = human_roc$sensitivities
)

auc_val <- round(as.numeric(human_roc$auc), 4)

ggplot(roc_data, aes(x = fpr, y = tpr)) +
  geom_line(aes(color = paste0("ROC Curve (AUC = ", auc_val, ")")), linewidth = 1) +
  geom_abline(aes(intercept = 0, slope = 1, color = "Random Classifier"),
              linetype = "dashed", linewidth = 0.8) +
  scale_color_manual(
    name = NULL,
    values = c("ROC Curve (AUC = 0.9784)" = "#1f77b4", "Random Classifier" = "#ff7f0e"),  # adjust AUC if needed
    breaks = c(paste0("ROC Curve (AUC = ", auc_val, ")"), "Random Classifier")
  ) +
  scale_x_continuous(breaks = seq(0, 1, 0.2), limits = c(0, 1)) +
  scale_y_continuous(breaks = seq(0, 1, 0.2), limits = c(0, 1)) +
  labs(
    title = "Receiver Operating Characteristic (ROC) Curve",
    x = "False Positive Rate",
    y = "True Positive Rate"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 13),
    legend.position = c(0.72, 0.15),
    legend.background = element_rect(color = "grey80", fill = "white"),
    legend.key.width = unit(1.2, "cm"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank()
  )

ggsave("roc_curve.png", width = 6.5, height = 5, dpi = 150)