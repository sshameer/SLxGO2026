library(ggplot2)
library(ggthemes)
library(dplyr)

df <- read.csv('../validation/final_clonogenic.csv')

df <- df %>%
  mutate(ewidth=c(rep(0.1, 10), rep(0.2,10), rep(1.8,10)))

df

val_plot <- ggplot(df, log="y") +
  aes(x=concentration, y=mean_survival_rate, color=cell_line) +
  facet_grid(.~inhibitor, scales='free_x') +
  geom_line() + geom_point() +
  geom_errorbar(aes(width=ewidth, ymin=lower_limit, ymax=upper_limit)) +
  xlab("Concentration (uM)") +
  ylab("Survival Rate %") +
  theme_bw()

val_plot 
ggsave('validation_plot3.pdf', val_plot)
ggsave('validation_plot3.png', val_plot)


test <- function(inhibitor, concentration) {
  nsc <- df %>%
    filter(inhibitor==inhibitor, concentration==concentration, cell_line == 'shNSC') %>%
    select(e1,e2,e3)
  baf180 <- df %>%
    filter(inhibitor==inhibitor, concentration==concentration, cell_line == 'shBAF180')%>%
    select(e1,e2,e3)
  return(t.test(x = nsc, y=baf180))
}
test('Ergocalciferol', '20')

