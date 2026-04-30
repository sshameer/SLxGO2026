# Clear R environment
rm(list = ls())

# Set working directory and check files
setwd('~/study/R/r4all/sl_network/')
list.files()

# Load required libraries
library(dplyr)
library(ggplot2)
library(gridExtra)
library(ggthemes)

data_input_dir <- '/home/g/gb/gb293/phd/data/networks/input'
data_output_dir <- '/home/g/gb/gb293/phd/data/networks/output'
organism_name = 'human'

## Read data
print('Reading data')
interactions_file = sprintf("%s/%s_training_data.csv", data_output_dir, organism_name)
sl <- read.csv(interactions_file, sep = ',', header=T, as.is=T)
str(sl)
ggplot(sl)

sllm <- glm(sl ~ ., data=sl, family='binomial')
par(mfrow=c(2,2))
plot(sllm)
par(mfrow=c(1,1))


anova(sllm, test="Chisq")
summary(sllm)

ggplot(sl) + aes(x=sl) + geom_point() + facet_wrap(~sl)



#ggplot(sl) + aes(x=sl) + geom_point() + facet_wrap(~sl)
