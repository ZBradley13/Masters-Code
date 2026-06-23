library(tidyverse)
library(ggplot2)
library(patchwork)

##Script for harvest maturity date
##First need to get the 3 dates and MC we have and put them together
##Call in data
setwd("C:\\Users\\zacha\\Documents\\Masters\\Summer 25") 
big6All <- read.csv("C:\\Users\\zacha\\Documents\\Masters\\Summer 25\\Big6_Urb_25_phenotypes.csv") 

##add columns and calculations to find Moisture Content at PM and 5 days after
big6All <- big6All %>%
  mutate(
    pMMC = (big6All$Spike.wet.weight...g.post.flowering.COMP.0001480-big6All$Spike.dry.weight...g.post.flowering.COMP.0001482)/big6All$Spike.dry.weight...g.post.flowering.COMP.000148,
    fiveDays = (big6All$Spike.wet.weight...g.after.maturity.COMP.0001479-big6All$Spike.dry.weight...g.after.maturity.COMP.0001481)/big6All$Spike.dry.weight...g.after.maturity.COMP.0001481
  ) 
big6All <- big6All %>%
  mutate(fillDiff = Spike.dry.weight...g.post.flowering.COMP.0001482- Spike.dry.weight...g.after.maturity.COMP.0001481 ,
         percentageDifference =fillDiff
         /Spike.dry.weight...g.post.flowering.COMP.0001482*100,
         fiveDaysDate = big6All$Maturity.time...physiological...Julian.date..JD..CO_321.0001288+5,##Some were 4 days after
         harvestDate = 183)
##Create dataframe with 3 timepoints and their MC for each line
MCLong <- big6All %>%
  select(germplasmName,plotNumber,pMMC,fiveDays,Grain.moisture.content.....CO_321.0001198,
         Maturity.time...spike.estimation...Julian.date..JD..CO_321.0501101,fiveDaysDate,harvestDate) %>%
  mutate(Grain.moisture.content.....CO_321.0001198 = Grain.moisture.content.....CO_321.0001198/100)%>%
  pivot_longer(
    cols = c(pMMC,fiveDays, Grain.moisture.content.....CO_321.0001198),
    names_to = "timepoint",
    values_to = "MC"
  ) %>%
  mutate(
    julianDate = case_when(
      timepoint == "pMMC" ~ Maturity.time...spike.estimation...Julian.date..JD..CO_321.0501101,
      timepoint == "fiveDays" ~ fiveDaysDate,
      timepoint == "Grain.moisture.content.....CO_321.0001198" ~ harvestDate
    )
  )
##Add groups to data
MCLong <- MCLong %>%
  mutate(
    Group = case_when(
      grepl("^IL|^07-19334$", germplasmName) ~ "IL",
      grepl("^OH", germplasmName) ~ "OH",
      grepl("^X", germplasmName)  ~ "X",
      grepl("^PU|21PU|22PU", germplasmName) ~ "PU",
      grepl("^NY", germplasmName) ~ "NY",
      grepl("^MI", germplasmName) ~ "MI"))
##Run exponential Decay curve 
MCLongClean <- MCLong %>%
  filter(!is.na(MC)& !is.na(julianDate))

expDecayFitsMC <- MCLongClean %>%
  group_by(germplasmName, plotNumber) %>%
  nest() %>%
  mutate(
    Group = map_chr(data, ~ unique(.x$Group)),
    
    # Fit exponential decay
    model = map(data, ~ {
      dat <- .x
      tryCatch({
        t0 <- min(dat$julianDate)
        t_last <- max(dat$julianDate)
        y0 <- dat$MC[which.min(dat$julianDate)]
        y_last <- dat$MC[which.max(dat$julianDate)]
        
        k_start <- ifelse(y_last == 0, 0.01, -log(y_last / y0) / (t_last - t0))
        
        nls(MC ~ y0 * exp(-k * (julianDate - t0)),
            data = dat,
            start = list(y0 = y0, k = k_start),
            control = nls.control(maxiter = 500, warnOnly = TRUE))
      }, error = function(e) NULL)
    }),
    
    # Prediction grid
    predGrid = map(data, ~ tibble(
      julianDate = seq(min(.x$julianDate), max(.x$julianDate) + 30, length.out = 200) # extend a bit past last measurement
    )),
    
    # Generate predictions
    preds = map2(model, predGrid, ~ {
      if(is.null(.x)) return(NULL)
      .y %>% mutate(MCHat = predict(.x, newdata = .y))
    }),
    
    # Calculate Julian day at MC = 0.14 (14%)
    harvestJulian = map2_dbl(model, data, ~ {
      if(is.null(.x)) return(NA_real_)
      y0 <- coef(.x)["y0"]
      k <- coef(.x)["k"]
      t0 <- min(.y$julianDate)
      julian_harvest <- t0 - log(0.14 / y0) / k
      julian_harvest
    })
  )

# Combine all predictions for plotting
predLong <- expDecayFitsMC %>%
  select(germplasmName, plotNumber, Group, preds, harvestJulian) %>%
  unnest(cols = preds)

# Create a dataframe of harvest points
harvestPoints <- expDecayFitsMC %>%
  select(germplasmName, plotNumber, Group, harvestJulian, model) %>%
  mutate(MC = 0.14)

# Plot example for each plot
for(i in seq_len(nrow(expDecayFitsMC))) {
  
  dat <- expDecayFitsMC$data[[i]]
  pred <- expDecayFitsMC$preds[[i]]
  harvest14 <- harvestPoints[i, ] %>% select(harvestJulian) %>% pull()
  harvest40 <- harvestPoints[i, ] %>% select(julian_40) %>% pull()
  
  if(is.null(dat) || is.null(pred)) next
  
  p <- ggplot() +
    geom_point(data = dat, aes(x = julianDate, y = MC), color = "blue") +
    geom_line(data = pred, aes(x = julianDate, y = MCHat), color = "red", size = 1) +
    # Add points for 14% and 40% MC
    geom_point(aes(x = harvest14, y = 0.14), color = "green", size = 3) +
    geom_point(aes(x = harvest40, y = 0.40), color = "purple", size = 3) +
    # Add horizontal lines for 14% and 40%
    geom_hline(yintercept = 0.14, color = "green", linetype = "dashed", size = 1) +
    geom_hline(yintercept = 0.40, color = "purple", linetype = "dashed", size = 1) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.1)) +
    labs(
      title = paste0(expDecayFitsMC$germplasmName[i], " - Plot ", expDecayFitsMC$plotNumber[i]),
      x = "Julian Day",
      y = "Moisture Content"
    ) +
    theme_bw()
  
  print(p)}

# harvestPoints now contains all plots with the estimated Julian day at MC=14%
summary(harvestPoints)

##Do it for groups and overall
predLongMC <- expDecayFitsMC %>%
  select(germplasmName, plotNumber, Group, preds) %>%
  unnest(cols = preds)

gridJulian <- seq(min(predLongMC$julianDate),
                  max(predLongMC$julianDate),
                  length.out = 100)
# Overall average across all plots

avgOverallMC <- predLongMC %>%
  mutate(julianDateBin = cut(julianDate, breaks = gridJulian, include.lowest = TRUE)) %>%
  group_by(julianDateBin) %>%
  summarise(
    julianDate = mean(julianDate),
    MCAvg = mean(MCHat, na.rm = TRUE)
  )

# Average by group
avgGroupMC <- predLongMC %>%
  mutate(julianDateBin = cut(julianDate, breaks = gridJulian, include.lowest = TRUE)) %>%
  group_by(Group, julianDateBin) %>%
  summarise(
    julianDate = mean(julianDate, na.rm = TRUE),
    MCAvg = mean(MCHat, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Group, julianDate)



# Plot overall average
pOverallMC <- ggplot(avgOverallMC, aes(x = julianDate, y = MCAvg)) +
  geom_line(color = "darkgreen", size = 1) +
  geom_hline(yintercept = 0.14, color = "green", linetype = "dashed", size = 1) +  # 14% MC
  geom_hline(yintercept = 0.40, color = "purple", linetype = "dashed", size = 1) + # 40% MC
  labs(x = "Julian Day", y = "Average MC", title = "Overall MC Decay") +
  theme_bw()

# Plot group averages
pGroupMC <- ggplot(avgGroupMC, aes(x = julianDate, y = MCAvg, color = Group)) +
  geom_line(size = 1) +
  geom_hline(yintercept = 0.14, color = "green", linetype = "dashed", size = 1) +  # 14% MC
  geom_hline(yintercept = 0.40, color = "purple", linetype = "dashed", size = 1) + # 40% MC
  labs(x = "Julian Day", y = "Average MC", title = "MC Decay by Group") +
  theme_bw()

# Combine the plots side by side
pOverallMC | pGroupMC


##Now to do it for GDD
##GDD
gdd<- function(loc=c(40.078910, -88.244530), plntDate="2025-01-01", date="2025-07-15"){
  temps<- as.data.frame(weather_history(
    location=loc,
    start=plntDate,
    end=date,
    daily = c("temperature_2m_max", "temperature_2m_min")))
  vec<- c(temps[,2]+temps[,3])/2
  vec[which(vec<0)]<- 0
  vec[which(vec>26)]<- 26
  a_gdd<- sum(vec)
  profile<- c()
  for(j in 1:length(vec)){
    profile<- append(profile, sum(vec[1:j]))
  }
  jd<- yday(as.Date(temps$date))
  jd[1:which(jd==1)-1]<- jd[1:which(jd==1)-1]-365
  return(list(a_gdd=a_gdd, profile=profile, julian=jd))
}

GDD_Urbana25<- gdd(loc=c(40.078910, -88.244530), plntDate="2025-01-01", date="2025-07-15")

gDData<- data.frame(julianDate=GDD_Urbana25$julian, cumulativeGDD= GDD_Urbana25$profile)

##Pull Senescence Data out
senCols <- grep("^Flag\\.leaf\\.senescence\\.score", names(big6All), value = TRUE)
senLong <- big6All %>%
  pivot_longer(
    cols = all_of(senCols),
    names_to = "variable",
    values_to = "FLS"
  ) %>%
  # extract the Julian Date from the column name
  mutate(
    julianDate = as.numeric(str_extract(variable, "(?<=day\\.)\\d+"))
  ) %>%
  select(
    germplasmName, plotNumber,
    headingDate = Heading.time...Julian.date..JD..CO_321.0001233,
    julianDate, FLS, Maturity.time...physiological...Julian.date..JD..CO_321.0001288
  )
##Merge Senescence and GDD
combinedSenMC <- senLong %>%
  left_join(gDData, by = "julianDate")
##Keep only needed data 
combinedSenFilteredMC <- combinedSen %>%
  group_by(germplasmName, plotNumber) %>%
  arrange(germplasmName) %>%
  filter(julianDate >= headingDate) %>%
  ungroup()
##Merge them together
MCLong2 <- big6All %>%
  select(germplasmName, plotNumber,
         pMMC, fiveDays, Grain.moisture.content.....CO_321.0001198,
         Maturity.time...spike.estimation...Julian.date..JD..CO_321.0501101,
         fiveDaysDate, harvestDate) %>%
  mutate(
    Grain.moisture.content.....CO_321.0001198 = Grain.moisture.content.....CO_321.0001198 / 100
  ) %>%
  pivot_longer(
    cols = c(pMMC, fiveDays, Grain.moisture.content.....CO_321.0001198),
    names_to = "timepoint",
    values_to = "MC"
  ) %>%
  mutate(
    julianDate = case_when(
      timepoint == "pMMC" ~ Maturity.time...spike.estimation...Julian.date..JD..CO_321.0501101,
      timepoint == "fiveDays" ~ fiveDaysDate,
      timepoint == "Grain.moisture.content.....CO_321.0001198" ~ harvestDate
    )
  )


MCLongGDD <- MCLong2 %>%
  left_join(gDData, by = "julianDate") %>%  # adds cumulativeGDD column
  mutate(
    Group = case_when(
      grepl("^IL|^07-19334$", germplasmName) ~ "IL",
      grepl("^OH", germplasmName) ~ "OH",
      grepl("^X", germplasmName)  ~ "X",
      grepl("^PU|21PU|22PU", germplasmName) ~ "PU",
      grepl("^NY", germplasmName) ~ "NY",
      grepl("^MI", germplasmName) ~ "MI"
    )
  ) %>%
  filter(!is.na(MC) & !is.na(cumulativeGDD))

expDecayFitsGDD <- MCLongGDD %>%
  group_by(germplasmName, plotNumber) %>%
  nest() %>%
  mutate(
    Group = map_chr(data, ~ unique(.x$Group)),
    
    model = map(data, ~ {
      dat <- .x
      tryCatch({
        t0 <- min(dat$cumulativeGDD)
        t_last <- max(dat$cumulativeGDD)
        y0 <- dat$MC[which.min(dat$cumulativeGDD)]
        y_last <- dat$MC[which.max(dat$cumulativeGDD)]
        
        k_start <- ifelse(y_last == 0, 0.01, -log(y_last / y0) / (t_last - t0))
        
        nls(MC ~ y0 * exp(-k * (cumulativeGDD - t0)),
            data = dat,
            start = list(y0 = y0, k = k_start),
            control = nls.control(maxiter = 500, warnOnly = TRUE))
      }, error = function(e) NULL)
    }),
    
    predGrid = map(data, ~ tibble(
      cumulativeGDD = seq(min(.x$cumulativeGDD), max(.x$cumulativeGDD) + 50, length.out = 200)
    )),
    
    preds = map2(model, predGrid, ~ {
      if(is.null(.x)) return(NULL)
      .y %>% mutate(MCHat = predict(.x, newdata = .y))
    }),
    
    harvestGDD = map2_dbl(model, data, ~ {
      if(is.null(.x)) return(NA_real_)
      y0 <- coef(.x)["y0"]
      k <- coef(.x)["k"]
      t0 <- min(.y$cumulativeGDD)
      t0 - log(0.14 / y0) / k
    })
  )
predLongGDD <- expDecayFitsGDD %>%
  select(germplasmName, plotNumber, Group, preds, harvestGDD) %>%
  unnest(cols = preds)

harvestPointsGDD <- expDecayFitsGDD %>%
  select(germplasmName, plotNumber, Group, harvestGDD, model) %>%
  mutate(MC = 0.14)
for(i in seq_len(nrow(expDecayFitsGDD))) {
  dat <- expDecayFitsGDD$data[[i]]
  pred <- expDecayFitsGDD$preds[[i]]
  harvest <- harvestPointsGDD[i, ]
  
  if(is.null(dat) || is.null(pred)) next
  
  p <- ggplot() +
    geom_point(data = dat, aes(x = cumulativeGDD, y = MC), color = "blue") +
    geom_line(data = pred, aes(x = cumulativeGDD, y = MCHat), color = "red", size = 1) +
    geom_point(data = harvest, aes(x = harvestGDD, y = MC), color = "green", size = 3) +
    labs(
      title = paste0(expDecayFitsGDD$germplasmName[i], " - Plot ", expDecayFitsGDD$plotNumber[i]),
      x = "Cumulative GDD",
      y = "Moisture Content"
    ) +
    theme_bw()
  
  print(p)
}
predLongGDD <- expDecayFitsGDD %>%
  select(germplasmName, plotNumber, Group, preds) %>%
  unnest(cols = preds)

gridGDD <- seq(min(predLongGDD$cumulativeGDD),
               max(predLongGDD$cumulativeGDD),
               length.out = 100)

# Overall average
avgOverallGDD <- predLongGDD %>%
  mutate(GDDBin = cut(cumulativeGDD, breaks = gridGDD, include.lowest = TRUE)) %>%
  group_by(GDDBin) %>%
  summarise(
    cumulativeGDD = mean(cumulativeGDD),
    MCAvg = mean(MCHat, na.rm = TRUE)
  )

# Average by group
avgGroupGDD <- predLongGDD %>%
  mutate(GDDBin = cut(cumulativeGDD, breaks = gridGDD, include.lowest = TRUE)) %>%
  group_by(Group, GDDBin) %>%
  summarise(
    cumulativeGDD = mean(cumulativeGDD, na.rm = TRUE),
    MCAvg = mean(MCHat, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Group, cumulativeGDD)

# Plot overall and group averages
pOverallGDD <- ggplot(avgOverallGDD, aes(x = cumulativeGDD, y = MCAvg)) +
  geom_line(color = "darkgreen", size = 1) +
  geom_hline(yintercept = 0.14, color = "red", linetype = "dashed", size = 1) +
  labs(x = "Cumulative GDD", y = "Average MC", title = "Overall MC Decay (GDD)") +
  theme_bw()

pGroupGDD <- ggplot(avgGroupGDD, aes(x = cumulativeGDD, y = MCAvg, color = Group)) +
  geom_line(size = 1) +
  geom_hline(yintercept = 0.14, color = "red", linetype = "dashed", size = 1) +
  labs(x = "Cumulative GDD", y = "Average MC", title = "MC Decay by Group (GDD)") +
  theme_bw()

pOverallGDD | pGroupGDD

##See the four main plots together
(pOverallMC | pGroupMC)/
(pOverallGDD | pGroupGDD)


##I want to try to predict expected physiological maturity date, which should be around 40%
##GDD first 
expDecayFitsGDD <- expDecayFitsGDD %>%
  mutate(
    GDD_40 = map2_dbl(model, data, ~ {
      if (is.null(.x)) return(NA_real_)
      y0 <- coef(.x)["y0"]
      k  <- coef(.x)["k"]
      t0 <- min(.y$cumulativeGDD)
      t0 - log(0.4 / y0) / k
    })
  )
harvestPointsGDD <- expDecayFitsGDD %>%
  select(germplasmName, plotNumber, Group, harvestGDD, GDD_40, model)

##Now Julian Days
harvestPoints <- expDecayFitsMC %>%
  select(germplasmName, plotNumber, Group, harvestJulian, model,data) %>%
  mutate(
    MC_harvest = 0.14,
    MC_40 = 0.40,
    julian_40 = map2_dbl(model, data, ~ {
      if (is.null(.x)) return(NA_real_)
      y0 <- coef(.x)["y0"]
      k  <- coef(.x)["k"]
      t0 <- min(.y$julianDate)
      t0 - log(0.4 / y0) / k
    })
  )


##Plot PM, expected maturity, and HMD on the average plot
mean14 <- mean(harvestPoints$harvestJulian, na.rm=TRUE)
mean40 <- mean(harvestPoints$julian_40,na.rm=TRUE)
meanPM <- mean(big6All$Maturity.time...physiological...Julian.date..JD..CO_321.0001288)
meanMC <- mean(big6All$pMMC)


pOverallMC <- ggplot(avgOverallMC, aes(x = julianDate, y = MCAvg)) +
  geom_line(color = "darkgreen", size = 1) +
  annotate("point", x = mean14, y = 0.14, color = "blue", size = 3) +   # 14% MC
  annotate("point", x = mean40, y = 0.40, color = "orange", size = 3) + # 40% MC
  annotate("point", x = meanPM, y = meanMC, color = "purple", size = 3) + # observed maturity MC
  labs(x = "Julian Day", y = "Average MC", title = "Overall MC Decay") +
  theme_bw()

pOverallMC


##Senescence Rate Curves

logisticFits <- logisticFits %>%
  mutate(
    ratePreds = map2(model, predGrid, ~{
      if (is.null(.x)) return(NULL)
      pars <- coef(.x)
      .y %>%
        mutate(
          senRate = (pars["K"] * pars["r"] *
                       exp(-pars["r"] * (cumulativeGDD - pars["t0"]))) /
            (1 + exp(-pars["r"] * (cumulativeGDD - pars["t0"])))^2
        )
    }))

logisticFits <- logisticFits %>%
  mutate(
    K = map_dbl(model, function(m) {
      if (is.null(m)) return(NA_real_)
      coef(m)[["K"]]
    }),
    r = map_dbl(model, function(m) {
      if (is.null(m)) return(NA_real_)
      coef(m)[["r"]]
    }),
    t0 = map_dbl(model, function(m) {
      if (is.null(m)) return(NA_real_)
      coef(m)[["t0"]]
    })
  )

rateLong <- logisticFits %>%
  select(germplasmName, plotNumber, Group, ratePreds,t0) %>%
  unnest(ratePreds)

##Senescence Rates across GDD by individual plots
ggplot(rateLong, aes(x = cumulativeGDD, y = senRate)) +
  geom_line(alpha = 0.3) +
  labs(
    x = "Cumulative GDD",
    y = "Senescence rate (ΔFLS / GDD)",
    title = "Instantaneous Senescence Rate vs GDD"
  ) +
  theme_bw()
##colored By groups
ggplot(rateLong, aes(x = cumulativeGDD, y = senRate, color = Group)) +
  geom_line(alpha = 0.9) +
  labs(
    x = "Cumulative GDD",
    y = "Senescence rate (ΔFLS / GDD)",
    title = "Senescence Rate vs GDD by Group"
  ) +
  theme_bw()

##Finding time of maximum senescence
maxRateByPlot <- rateLong %>%
  group_by(germplasmName, plotNumber, Group) %>%
  slice_max(senRate, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(
    germplasmName, plotNumber, Group,
    GDD_at_maxRate = cumulativeGDD,
    maxSenRate = senRate,
    t0
  )
summary(maxRateByPlot$GDD_at_maxRate - maxRateByPlot$t0)

##Average Rate by group
avgRateByGroup <- rateLong %>%
  group_by(Group, cumulativeGDD) %>%
  summarise(
    meanSenRate = mean(senRate, na.rm = TRUE),
    .groups = "drop"
  )
ggplot(avgRateByGroup, aes(x = cumulativeGDD, y = meanSenRate, color = Group)) +
  geom_line(size = 1.2) +
  labs(
    x = "Cumulative GDD",
    y = "Mean senescence rate (ΔFLS / GDD)",
    title = "Average Senescence Rate by Group"
  ) +
  theme_bw()

##Showing rate of senescence for each plot over time
plots <- rateLong %>%
  distinct(germplasmName, plotNumber, Group)
for (i in seq_len(nrow(plots))) {
  
  pdat <- rateLong %>%
    filter(
      germplasmName == plots$germplasmName[i],
      plotNumber     == plots$plotNumber[i]
    )
  
  p <- ggplot(pdat, aes(x = cumulativeGDD, y = senRate)) +
    geom_line() +
    labs(
      x = "Cumulative GDD",
      y = "Senescence rate (ΔFLS / GDD)",
      title = paste(
        "Senescence Rate vs GDD\n",
        plots$germplasmName[i],
        "- Plot", plots$plotNumber[i],
        "(", plots$Group[i], ")"
      )
    ) +
    theme_bw()
  
  print(p)
}

##Show by groups with individual lines
plots <- rateLong %>%
  distinct(germplasmName, plotNumber, Group)

ggplot(rateLong, aes(x = cumulativeGDD, y = senRate, group = plotNumber)) +
  geom_line(alpha = 0.4) +
  facet_wrap(~ Group) +
  labs(
    x = "Cumulative GDD",
    y = "Senescence rate (ΔFLS / GDD)",
    title = "Senescence Rate vs GDD by Plot Within Group"
  ) +
  theme_bw()
##Highlights max senescence rate
for (i in seq_len(nrow(plots))) {
  
  pdat <- rateLong %>%
    filter(
      germplasmName == plots$germplasmName[i],
      plotNumber     == plots$plotNumber[i]
    )
  
  maxdat <- maxRateByPlot %>%
    filter(
      germplasmName == plots$germplasmName[i],
      plotNumber     == plots$plotNumber[i]
    )
  
  p <- ggplot(pdat, aes(x = cumulativeGDD, y = senRate)) +
    geom_line() +
    geom_vline(
      data = maxdat,
      aes(xintercept = GDD_at_maxRate),
      linetype = "dashed",
      color = "red"
    ) +
    labs(
      x = "Cumulative GDD",
      y = "Senescence rate (ΔFLS / GDD)",
      title = paste(
        "Senescence Rate vs GDD (Max Highlighted)\n",
        plots$germplasmName[i],
        "- Plot", plots$plotNumber[i],
        "(", plots$Group[i], ")"
      )
    ) +
    theme_bw()
  
  print(p)
}

##Pulling the selected plots from the end of the Senescence curves script
###MC Decay
selected_MC_GDD <- predLongGDD %>%
  inner_join(
    selected_plots,
    by = c("germplasmName", "plotNumber")
  )
ggplot(selected_MC_GDD,
       aes(cumulativeGDD, MCHat, color = type)) +
  geom_line(linewidth = 1.3) +
  scale_color_manual(
    values = c(Early = "red", Average = "black", Late = "blue")
  ) +
  labs(
    title = "MC Decay vs GDD (Representative Plots)",
    x = "Cumulative GDD",
    y = "Moisture Content"
  ) +
  theme_bw()

##Sen Rate Curves
selected_rateLong <- rateLong %>%
  inner_join(
    selected_plots,
    by = c("germplasmName", "plotNumber")
  )

ggplot(selected_rateLong,
       aes(x = cumulativeGDD, y = senRate, color = type)) +
  geom_line(linewidth = 1.3) +
  scale_color_manual(
    values = c(Early = "red", Average = "black", Late = "blue")
  ) +
  labs(
    title = "Senescence Rate Curves (Representative Plots)",
    x = "Cumulative GDD",
    y = "Senescence rate (ΔFLS / GDD)",
    color = "Curve type"
  ) +
  theme_bw()

##Adding senescence duration from heading as a trait
big6All <- big6All %>%
  mutate(
    gDDHeading = gDData$cumulativeGDD[match(Heading.time...Julian.date..JD..CO_321.0001233, gDData$julianDate)]
  )
senMetrics <- dplyr::bind_rows(senMetrics)
senMetrics <- senMetrics %>%
  left_join(
    big6All %>% select(germplasmName, plotNumber, gDDHeading),
    by = c("germplasmName", "plotNumber")
  ) %>%
  mutate(
    headingSenDuration = ifelse(!is.na(GDD_FLS10) & !is.na(gDDHeading),
                                GDD_FLS10 - gDDHeading,
                                NA_real_)
  )


##Making plot graghs for chosen plots

mcAnnotations <- selected_plots %>%
  left_join(
    harvestPointsGDD %>%
      select(germplasmName, plotNumber, harvestGDD, GDD_40),
    by = c("germplasmName", "plotNumber")
  ) %>%
  left_join(
    big6All %>%
      select(
        germplasmName,
        plotNumber,
        PM_julian = Maturity.time...physiological...Julian.date..JD..CO_321.0001288,
        PM_MC = pMMC
      ),
    by = c("germplasmName", "plotNumber")
  ) %>%
  mutate(
    PM_GDD = approx(
      x = gDData$julianDate,
      y = gDData$cumulativeGDD,
      xout = PM_julian
    )$y
  )

senAnnotations <- selected_plots %>%
  left_join(
    senMetrics %>%
      select(germplasmName, plotNumber,
             senOnsetGDD = senOnset),
    by = c("germplasmName", "plotNumber")
  ) %>%
  left_join(
    mcAnnotations %>%
      select(germplasmName, plotNumber, PM_GDD),
    by = c("germplasmName", "plotNumber")
  )

for(i in seq_len(nrow(selected_plots))) {
  
  germ <- selected_plots$germplasmName[i]
  plotNum <- selected_plots$plotNumber[i]
  curveType <- selected_plots$type[i]
  
  # ----- MC decay -----
  mcDat <- selected_MC_GDD %>%
    filter(germplasmName == germ, plotNumber == plotNum)
  
  mcPts <- mcAnnotations %>%
    filter(germplasmName == germ, plotNumber == plotNum)
  
  pMC <- ggplot(mcDat, aes(x = cumulativeGDD, y = MCHat, color = type)) +
    geom_line(linewidth = 1.3) +
    
    # Observed physiological maturity (from big6All)
    geom_point(
      data = mcPts,
      aes(x = PM_GDD, y = PM_MC),
      color = "purple",
      size = 3
    ) +
    
    # Expected maturity at 40% MC
    geom_point(
      data = mcPts,
      aes(x = GDD_40, y = 0.40),
      color = "orange",
      size = 3
    ) +
    
    # Harvest maturity at 14% MC
    geom_point(
      data = mcPts,
      aes(x = harvestGDD, y = 0.14),
      color = "darkgreen",
      size = 3
    ) +
    
    scale_color_manual(values = c(Early = "red", Average = "black", Late = "blue")) +
    labs(
      title = paste(germ, "- Plot", plotNum, "(MC Decay)"),
      x = "Cumulative GDD",
      y = "Moisture Content"
    ) +
    theme_bw() +
    theme(legend.position = "none")
  # ----- Senescence rate -----
  senDat <- selected_rateLong %>%
    filter(germplasmName == germ, plotNumber == plotNum)
  
  senPts <- senAnnotations %>%
    filter(germplasmName == germ, plotNumber == plotNum)
  
  senOnsetPoint <- senDat %>%
    filter(cumulativeGDD <= senPts$senOnsetGDD) %>%
    slice_max(cumulativeGDD, n = 1)
  
  senPMPoint <- senDat %>%
    filter(cumulativeGDD <= senPts$PM_GDD) %>%
    slice_max(cumulativeGDD, n = 1)
  
  pSen <- ggplot(senDat, aes(x = cumulativeGDD, y = senRate, color = type)) +
    geom_line(linewidth = 1.3) +
    
    # Senescence onset
    geom_point(
      data = senOnsetPoint,
      aes(x = cumulativeGDD, y = senRate),
      color = "yellow",
      size = 3
    ) +
    
    # Physiological maturity
    geom_point(
      data = senPMPoint,
      aes(x = cumulativeGDD, y = senRate),
      color = "purple",
      size = 3
    ) +
    
    scale_color_manual(values = c(Early = "red", Average = "black", Late = "blue")) +
    labs(
      title = paste(germ, "- Plot", plotNum, "(Senescence Rate)"),
      x = "Cumulative GDD",
      y = "Senescence Rate (ΔFLS / GDD)"
    ) +
    theme_bw() +
    theme(legend.position = "none")
  
  # ----- Observed vs predicted FLS -----
  logFitPlot <- logisticFits %>%
    filter(germplasmName == germ, plotNumber == plotNum)
  
  dat  <- logFitPlot$data[[1]]       # observed FLS
  pred <- logFitPlot$preds[[1]]      # predicted FLS
  
  flsPts <- senAnnotations %>%
    filter(germplasmName == germ, plotNumber == plotNum)
  
  flsOnsetPoint <- pred %>%
    filter(cumulativeGDD <= flsPts$senOnsetGDD) %>%
    slice_max(cumulativeGDD, n = 1)
  
  flsPMPoint <- pred %>%
    filter(cumulativeGDD <= flsPts$PM_GDD) %>%
    slice_max(cumulativeGDD, n = 1)
  
  pFLS <- ggplot() +
    geom_point(
      data = dat,
      aes(x = cumulativeGDD, y = FLS),
      color = "blue"
    ) +
    geom_line(
      data = pred,
      aes(x = cumulativeGDD, y = FLSHat),
      color = "red",
      linewidth = 1
    ) +
    
    # Senescence onset
    geom_point(
      data = flsOnsetPoint,
      aes(x = cumulativeGDD, y = FLSHat),
      color = "yellow",
      size = 3
    ) +
    
    # Physiological maturity
    geom_point(
      data = flsPMPoint,
      aes(x = cumulativeGDD, y = FLSHat),
      color = "purple",
      size = 3
    ) +
    
    labs(
      title = paste(germ, "Plot", plotNum, "(FLS Observed vs Predicted)"),
      x = "Cumulative GDD",
      y = "Flag Leaf Senescence"
    ) +
    theme_bw()
  
  # ----- Combine plots -----
  combined <- (pMC | pSen) / pFLS   # MC and Sen side by side, FLS below
  print(combined)
}



##Area under SenRatecurve
trapz <- function(x, y) {
  valid <- !is.na(x) & !is.na(y)
  x <- x[valid]
  y <- y[valid]
  
  if (length(x) < 2) return(NA_real_)
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}
rateLongClean <- rateLong %>%
  mutate(
    cumulativeGDD = as.numeric(cumulativeGDD),
    senRate = as.numeric(senRate)
  )
areaUnderSenRateCurve <- rateLongClean %>%
  group_by(germplasmName, plotNumber, Group) %>%
  arrange(cumulativeGDD) %>%
  summarise(
    areaUnderSenRateCurve = trapz(cumulativeGDD, senRate),
    .groups = "drop"
  )
head(areaUnderSenRateCurve)


##Matuirty Disregulation
big6All_longFLS <- big6All %>%
  pivot_longer(
    cols = starts_with("Flag.leaf.senescence.score"),
    names_to = "trait",
    values_to = "FLS"
  ) %>%
  mutate(
    FLS_julian = str_extract(trait, "(?<=day\\.)\\d+") %>% as.numeric()
  )
FLS_at_maturity <- big6All_longFLS %>%
  mutate(
    maturityJD = as.numeric(Maturity.time...spike.estimation...Julian.date..JD..CO_321.0501101),
    dayDiff = abs(FLS_julian - maturityJD)
  ) %>%
  group_by(germplasmName, plotNumber) %>%
  slice_min(dayDiff, n = 1, with_ties = FALSE) %>%
  summarise(
    FLS_at_maturity = FLS,
    FLS_day_used = FLS_julian,
    maturityJD = maturityJD,
    dayOffset = dayDiff,
    .groups = "drop"
  )
mod_senDisregulation <- asreml(
  fixed =   FLS_at_maturity~  1,
  random = ~ as.factor(germplasmName),
  data = FLS_at_maturity,
  na.action = na.method(y = "omit", x = "omit")
)
varcomp_senDisregulation <- summary(mod_senDisregulation)$varcomp
sigma_g <- varcomp_senDisregulation$component[1]
sigma_e <- varcomp_senDisregulation$component[2]
H2senDisregulation <- sigma_g / (sigma_g + sigma_e / n_rep)
H2senDisregulation

mod_senRateCurve <- asreml(
  fixed =   areaUnderSenRateCurve~  1,
  random = ~ as.factor(germplasmName),
  data = areaUnderSenRateCurve,
  na.action = na.method(y = "omit", x = "omit")
)
varcomp_senRateCurve <- summary(mod_senRateCurve)$varcomp
sigma_g <- varcomp_senRateCurve$component[1]
sigma_e <- varcomp_senRateCurve$component[2]
H2senSenRateCurve <- sigma_g / (sigma_g + sigma_e / n_rep)
H2senSenRateCurve

##True Area Under curve for SenRate
flsWidth <- predLongClean %>%
  group_by(germplasmName, plotNumber, Group) %>%
  summarise(
    AUC_FLS = trapz(cumulativeGDD, FLSHat),
    amplitude = max(FLSHat, na.rm = TRUE) - min(FLSHat, na.rm = TRUE),
    width_index = AUC_FLS / amplitude,
    .groups = "drop"
  )

mod_senRateCurve <- asreml(
  fixed =   amplitude~  1,
  random = ~ as.factor(germplasmName),
  data = flsWidth,
  na.action = na.method(y = "omit", x = "omit")
)
varcomp_senRateCurve <- summary(mod_senRateCurve)$varcomp
sigma_g <- varcomp_senRateCurve$component[1]
sigma_e <- varcomp_senRateCurve$component[2]
H2senSenRateCurve <- sigma_g / (sigma_g + sigma_e / n_rep)
H2senSenRateCurve