

##

library(downloader)
library(dplyr)
url <- "https://raw.githubusercontent.com/genomicsclass/dagdata/master/inst/extdata/femaleMiceWeights.csv"
filename <- "femaleMiceWeights.csv"
if(!file.exists("femaleMiceWeights.csv")) download(url,destfile=filename)
dat <- read.csv(filename)

X <- filter(dat, Diet=="chow") %>% select(Bodyweight) %>% unlist
Y <- filter(dat, Diet=="hf") %>% select(Bodyweight) %>% unlist


(mean(Y) - mean(X))/1.469867

N <- length(Y)
obs <- mean(Y) - mean(X)
se <- sqrt(var(Y)/N + var(X)/N)
tstat <- obs / se
2 * (1 - pnorm(tstat))
