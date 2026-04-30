library(ggplot2)
library(ggthemes)
library(ggpmisc)
library(igraph)
library(dplyr)
library(reshape)
library(gplots)
library(RColorBrewer)
library(apcluster)

data_input_dir <- '/home/g/gb/gb293/phd/data/networks/input'
data_output_dir <- '/home/g/gb/gb293/phd/data/networks/output'
organism_name = 'human'

## Read interaction data
print('Reading data')
interactions_file = sprintf("%s/%s_training_data.csv", data_output_dir, organism_name)
df <- read.csv(interactions_file, sep = ',', header=T, as.is=T)
names(df) <- gsub('_._diff', '', names(df))

factor(df)

sllm <- glm(sl ~ ., data=df, family='binomial')

a <- anova(sllm, test="Chisq")

pvs <- tail(a[,5], -1) ### Removes the first item used for intercept in anova
nms <- head(names(df), -1) ### Removes SL

pvals <- data.frame(nms, pvs)
names(pvals) <- c('variable', 'p.value')


df_melt <- melt(df, id=c('sl'))


ggplot() +
  geom_violin(aes(x=sl, y=value, fill=factor(sl), group=factor(sl)), data=df_melt, alpha=0.4) +
  geom_text(aes(x=-.4, y=1.4, label = paste('p-value=', format.pval(p.value))), data = pvals, size=2.5, hjust='left') +
  facet_wrap(~variable, ncol=3) +
  theme_bw()
  

df_m <-df %>% select(-sl)
df_m <- as.matrix(df_m)
df_m
my_col <- rev(colorRampPalette(brewer.pal(9,"GnBu"))(100))
r_colors <- colorRampPalette(c("cornflowerblue", "lightblue"))(n = nrow(df_m))
heatmap(df_m, col=my_col, RowSideColors = r_colors, cexRow = 0.1, cexCol = 0.7)



#  orderedcolors2 <- rainbow(length(df$sl))[order(order(df$sl))]
# plot(orderedcolors2)

# 
# hclustfunc <- function(x) hclust(x, method="complete")
# distfunc <- function(x) dist(x,method="euclidean")
# 
# d <- distfunc(df)
# fit <- hclustfunc(d)
# clusters <- cutree(fit, h=100)
# nofclust.height <-  length(unique(as.vector(clusters)));
# 
# # Colorings
# hmcols <- rev(redgreen(100))
# selcol <- colorRampPalette(brewer.pal(5,"Set3"))
# selcol2 <- colorRampPalette(brewer.pal(5,"Set1"))
# clustcol.height = selcol2(nofclust.height);
# 
# heatmap.2(as.matrix(df), 
#           trace='none', 
#           dendrogram='both', 
#           key=F,
#           Colv=T, 
#           scale='row',
#           hclust=hclustfunc, distfun=distfunc, col=hmcols,
#           symbreak=T,
#           margins=c(7,10), keysize=0.1,
#           lwid=c(5,0.5,3), lhei=c(0.05,0.5),
#           lmat=rbind(c(5,0,4),c(3,1,2)),
#           labRow=rownames(df),
#           #ColSideColors=clustcol.height[clusters],  # This line doesn't work
#           RowSideColors=clustcol.height[clusters])
