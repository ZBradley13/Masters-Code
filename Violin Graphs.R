library(tidyverse)
library(ggplot2)

##This script is for violin plots of data across groups
##Call in data along with additional variable creation
setwd("C:\\Users\\zacha\\Documents\\Masters\\Summer 25") 
big6All <- read.csv("C:\\Users\\zacha\\Documents\\Masters\\Summer 25\\Big6_Urb_25_phenotypes.csv") 
big6All <- big6All %>%
  mutate(
    pMMC = (big6All$Spike.wet.weight...g.post.flowering.COMP.0001480-big6All$Spike.dry.weight...g.post.flowering.COMP.0001482)/big6All$Spike.dry.weight...g.post.flowering.COMP.000148,
    fiveDays = (big6All$Spike.wet.weight...g.after.maturity.COMP.0001479-big6All$Spike.dry.weight...g.after.maturity.COMP.0001481)/big6All$Spike.dry.weight...g.after.maturity.COMP.000148,
    fiveDaysDate = big6All$Maturity.time...physiological...Julian.date..JD..CO_321.0001288+5
  ) 
##Add in groups
violinBig6 <- big6All %>%
  mutate(
      Group = case_when(
        grepl("^IL|^07-19334$", germplasmName) ~ "IL",
        grepl("^OH", germplasmName) ~ "OH",
        grepl("^X", germplasmName)  ~ "X",
        grepl("^PU|21PU|22PU", germplasmName) ~ "PU",
        grepl("^NY", germplasmName) ~ "NY",
        grepl("^MI", germplasmName) ~ "MI")
  ) %>% ##Clean up trait names
  rename(
    grainArea = Grain.Area...mm2.CO_321.0501234,
    grainLength = Grain.length...mm.CO_321.0001467,
    grainMC = Grain.moisture.content.....CO_321.0001198,
    spikeletFertility = Grain.number.per.spikelet...grain.spikelet.CO_321.0001201,
    testWeight = Grain.test.weight...g.L.CO_321.0001210,
    yield = Grain.yield...kg.ha.CO_321.0001218,
    ThousKW = Grain.weight...1000.kernels...g.1000.grain.CO_321.0001213,
    indvKW = Grain.weight...g.CO_321.0501085,
    Heading = Heading.time...Julian.date..JD..CO_321.0001233,
    Lodging = Lodging.incidence...0.9.percentage.scale.CO_321.0001282,
    PM = Maturity.time...physiological...Julian.date..JD..CO_321.0001288,
    Height = Plant.height...cm.CO_321.0001301,
    Awnedness = Spike.awnedness...0.9.AWNS.scale.CO_321.0001361,
    matDryWeight = Spike.dry.weight...g.post.flowering.COMP.0001482,
    fiveDaysDryWeight = Spike.dry.weight...g.after.maturity.COMP.0001481,
    matWetWeight = Spike.wet.weight...g.post.flowering.COMP.0001480,
    fiveDaysWetWeight = Spike.wet.weight...g.after.maturity.COMP.0001479,
    tillerCnt = Spike.number...spike.m2.CO_321.0001599,
    spikeletCount = Spikelet.number...spikelet.spike.CO_321.0001369
  )%>%
  select(-c(Maturity.time...spike.estimation...Julian.date..JD..CO_321.0501101, notes))
##Add in other traits 
##Bring in senescence metrics
violinBig6 <- violinBig6 %>%
  left_join(harvestPoints %>% select (germplasmName,plotNumber,harvestJulian, julian_40), by =c("germplasmName","plotNumber"))%>%
  left_join(harvestPointsGDD %>% select (germplasmName,plotNumber,harvestGDD, GDD_40), by = c("germplasmName","plotNumber"))%>%
  left_join(maxRateByPlot %>% select(germplasmName,plotNumber,maxSenRate,GDD_at_maxRate))
##Make a loop to go through all the traits of interest
##Get rid of outliers 
remove_outliers <- function(df, yvar, groupvar = "Group") {
  df %>%
    group_by(across(all_of(groupvar))) %>%
    filter({
      ynum <- as.numeric(.data[[yvar]])
      # if all NA, keep nothing
      keep <- !is.na(ynum)
      if(any(keep)) {
        q1 <- quantile(ynum[keep], 0.25, na.rm = TRUE)
        q3 <- quantile(ynum[keep], 0.75, na.rm = TRUE)
        iqr <- q3 - q1
        ynum >= (q1 - 1.5 * iqr) & ynum <= (q3 + 1.5 * iqr)
      } else {
        rep(FALSE, length(ynum))  # all are NA, remove all
      }
    }) %>%
    ungroup()
}

startCol <- which(names(violinBig6) == "Flag.leaf.senescence.score...0.9.percentage.scale.day.181.COMP.0001478") +1
traitCols <- names(violinBig6)[startCol:length(names(violinBig6))]

plot_list <- list()

for(trait in traitCols){
  
  df_filtered <- remove_outliers(violinBig6, yvar = trait)
  
  p <- ggplot(df_filtered, aes_string(x = "Group", y = trait)) +
    geom_violin(fill = "lightblue", color = "black") +
    stat_summary(fun = mean, geom = "crossbar", width = 0.5, color = "red", size = 1) +
    labs(
      x = "Group",
      y = trait,
      title = trait
    ) +
    theme_bw()
  
  plot_list[[trait]] <- p
}

# Combine all plots in a grid (patchwork)
combined_plot <- wrap_plots(plot_list, ncol = 5) # 3 columns; adjust as needed



