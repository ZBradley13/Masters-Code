library(tidyverse)
library(ggplot2)
library(agricolae)
library(rrBLUP)
library(asreml)
library(data.table)
library(openmeteo)
library(lubridate)
library(tidyverse)
library(splines)
library(purrr)
library(patchwork)
library(nasapower)
library(car)
library(broom)
library(grid)
##Call in document
setwd("C:\\Users\\zacha\\Documents\\Masters\\Summer 25") 
big6All <- read.csv("C:\\Users\\zacha\\Documents\\Masters\\Summer 25\\Big6_Urb_25_phenotypes.csv") 

##add columns and calculations for traits
big6All <- big6All %>%
  mutate( 
    pMMC = (big6All$Spike.wet.weight...g.post.flowering.COMP.0001480-big6All$Spike.dry.weight...g.post.flowering.COMP.0001482)/big6All$Spike.dry.weight...g.post.flowering.COMP.000148,
    fiveDays = (big6All$Spike.wet.weight...g.after.maturity.COMP.0001479-big6All$Spike.dry.weight...g.after.maturity.COMP.0001481)/big6All$Spike.dry.weight...g.after.maturity.COMP.000148,
    fiveDaysDate = big6All$Maturity.time...physiological...Julian.date..JD..CO_321.0001288+5,
    fillDiff = Spike.dry.weight...g.post.flowering.COMP.0001482- Spike.dry.weight...g.after.maturity.COMP.0001481 ,
         percentageDifference =fillDiff
         /Spike.dry.weight...g.post.flowering.COMP.0001482*100,
    Group = case_when(
      grepl("^IL|^07-19334$|^16-8048|^12-26004", germplasmName) ~ "IL",
      grepl("^OH", germplasmName) ~ "OH",
      grepl("^X", germplasmName)  ~ "X",
      grepl("^PU|21PU|22PU", germplasmName) ~ "PU",
      grepl("^NY", germplasmName) ~ "NY",
      grepl("^MI", germplasmName) ~ "MI",
      TRUE ~ "Control"))  %>% ##Clean up names and get rid of redundant data
  rename(
        grainArea = Grain.Area...mm2.CO_321.0501234,
        grainLength = Grain.length...mm.CO_321.0001467,
        grainMC = Grain.moisture.content.....CO_321.0001198,
        grainWidth = Grain.width...mm.CO_321.0001468,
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

##Calculate Senescence curves
##Need Growing Degree Days first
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
  ## extract the Julian Date from the column name
  mutate(
    julianDate = as.numeric(str_extract(variable, "(?<=day\\.)\\d+"))
  ) %>%
  select(
    germplasmName, plotNumber,
    headingDate = Heading,
    julianDate, FLS, PM
  )
##Merge Senescence and GDD
combinedSen <- senLong %>%
  left_join(gDData, by = "julianDate")
##Keep only needed data 
combinedSenFiltered <- combinedSen %>%
  group_by(germplasmName, plotNumber) %>%
  arrange(germplasmName) %>%
  filter(julianDate >= headingDate) %>%
  ungroup()

##Grouping samples
sampleGroups <- combinedSenFiltered %>%
  mutate(
    Group = case_when(
      grepl("^IL|^07-19334$", germplasmName) ~ "IL",
      grepl("^OH", germplasmName) ~ "OH",
      grepl("^X", germplasmName)  ~ "X",
      grepl("^PU|21PU|22PU", germplasmName) ~ "PU",
      grepl("^NY", germplasmName) ~ "NY",
      grepl("^MI", germplasmName) ~ "MI"))

#Average for all using GDD
avgOverall <- sampleGroups %>%
  group_by(cumulativeGDD) %>%
  summarise(
    FLSAvg = mean(FLS, na.rm = TRUE),
    n= n(),
    avgMat = mean(PM),
    .groups = "drop"
  )

##Average for all using JD
avgOverallJD <- sampleGroups %>%
  group_by(julianDate) %>%
  summarise(
    FLSAvg = mean(FLS, na.rm = TRUE),
    n= n(),
    avgMat = mean(PM),
    .groups = "drop"
  )
##For each group
avgGroup <- sampleGroups %>%
  group_by(Group,cumulativeGDD) %>%
  summarise(
    FLSAvg = mean(FLS, na.rm = TRUE),
    avgMat = mean(PM),
    n= n(),
    .groups = "drop"
  )
avgGroupJD <- sampleGroups %>%
  group_by(Group,julianDate) %>%
  summarise(
    FLSAvg = mean(FLS, na.rm = TRUE),
    n= n(),
    avgMat = mean(PM),
    .groups = "drop"
  )


##GDD and score
FLS_at_avgGDD <- approx(
  x = avgOverall$cumulativeGDD,
  y = avgOverall$FLSAvg,
  xout = 1580.85  # or replace with your variable
)$y

##GDD by group
matPointGroupGDD <- avgGroupJD %>%
  group_by(Group) %>%
  slice(which.min(abs(julianDate - avgMat))) %>%
  ungroup()
matPointGroupGDD <- matPointGroupGDD %>%
  rowwise() %>%
  mutate(
    cumGDDatMat = approx(
      x = gDData$julianDate,
      y = gDData$cumulativeGDD,
      xout = avgMat
    )$y
  ) %>%
  ungroup()

## Julian date by group
matPointGroup <- avgGroupJD %>%
  dplyr::filter(julianDate ==avgMat)%>%
  dplyr::distinct(Group,avgMat,julianDate,avgMat)
matPointGroup <-avgGroupJD %>%
  group_by(Group) %>%
  slice(which.min(abs(julianDate - avgMat))) %>%
  ungroup() %>%
  select(Group, julianDate, FLSAvg, avgMat)

combinedSen <- senLong %>%
  left_join(gDData, by = "julianDate")%>%
  mutate(
    GDDatHeading = approx(
      x = gDData$julianDate,
      y= gDData$cumulativeGDD,
      xout=headingDate
    )$y 
  )
combinedSenAligned <- combinedSen %>%
  group_by(germplasmName, plotNumber) %>%
  arrange(cumulativeGDD) %>%
  mutate(
    first_FLS_GDD = min(cumulativeGDD[FLS > 0], na.rm = TRUE),
    FLS = ifelse(cumulativeGDD < first_FLS_GDD, 0, FLS)
  ) %>%
  ungroup()

headingRows <- combinedSenAligned %>%
  distinct(germplasmName, plotNumber, headingDate, GDDatHeading,PM) %>%
  mutate(
    julianDate = headingDate,
    cumulativeGDD = GDDatHeading,
    FLS = 0
  )

combinedSenFinal <- bind_rows(
  combinedSenAligned,
  headingRows
) %>%
  arrange(germplasmName, plotNumber, cumulativeGDD)


##Now going to use logistic growth curve
combinedSenFinal <- combinedSenFinal %>%
  filter(!is.na(FLS), !is.na(cumulativeGDD)) %>%
  mutate(
    Group = case_when(
      grepl("^IL|^07-19334$", germplasmName) ~ "IL",
      grepl("^OH", germplasmName) ~ "OH",
      grepl("^X", germplasmName)  ~ "X",
      grepl("^PU|21PU|22PU", germplasmName) ~ "PU",
      grepl("^NY", germplasmName) ~ "NY",
      grepl("^MI", germplasmName) ~ "MI"
    )
  )

logisticFits <- combinedSenFinal %>%
  group_by(germplasmName, plotNumber) %>%
  nest() %>%
  mutate(
    Group = map_chr(data, ~unique(.x$Group)),
    model = map(data, ~ {
      dat <- .x
      tryCatch(
        nls(
          FLS ~ K / (1 + exp(-r * (cumulativeGDD - t0))),
          data = dat,
          start = list(
            K  = min(max(dat$FLS, na.rm = TRUE), 10),  # starting guess capped at 10
            r  = 0.01,
            t0 = median(dat$cumulativeGDD, na.rm = TRUE)
          ),
          algorithm = "port",   # allows bounds
          lower = c(K = 0, r = 0, t0 = min(dat$cumulativeGDD, na.rm = TRUE)),
          upper = c(K = 10, r = Inf, t0 = max(dat$cumulativeGDD, na.rm = TRUE)),
          control = nls.control(maxiter = 500, warnOnly = TRUE)
        ),
        error = function(e) NULL
      )
    }),
    predGrid = map(data, ~ tibble(
      cumulativeGDD = seq(
        min(.x$GDDatHeading, na.rm = TRUE),
        max(.x$cumulativeGDD),
        length.out = 200
      )
    )),
    preds = map2(model, predGrid, ~ {
      if(is.null(.x)) return(NULL)
      .y %>% mutate(FLSHat = predict(.x, newdata = .y))
    })
  )
predLong <- logisticFits %>%
  filter(!is.null(preds)) %>%
  select(germplasmName, plotNumber, Group, preds) %>%
  unnest(preds)
##single plots
for (i in seq_len(nrow(logisticFits))) {
  
  dat <- logisticFits$data[[i]]       ## original FLS data for this genotype/plot
  pred <- logisticFits$preds[[i]]     ## predicted logistic curve
  
  ## skip NULLs (e.g., if nls failed)
  if (is.null(dat) || is.null(pred)) next
  
  ## plot
  p <- ggplot() +
    geom_point(data = dat, aes(x = cumulativeGDD, y = FLS), color = "blue") +
    geom_line(data = pred, aes(x = cumulativeGDD, y = FLSHat), color = "red", size = 1) +
    scale_y_continuous(
      breaks = seq(floor(min(dat$FLS, na.rm = TRUE)),
                   ceiling(max(dat$FLS, na.rm = TRUE)),
                   by = 1)
    ) +
    labs(
      title = paste0(logisticFits$germplasmName[i], " - Plot ", logisticFits$plotNumber[i]),
      x = "Cumulative GDD",
      y = "Flag Leaf Senescence"
    ) +
    theme_bw()
  
  print(p)
}


##Now do it for groups
gridGDD <- tibble(
  cumulativeGDD = seq(
    min(combinedSenFinal$GDDatHeading, na.rm = TRUE),
    max(combinedSenFinal$cumulativeGDD, na.rm = TRUE),
    length.out = 300
  )
)

predSmoothGrid <- logisticFits %>%
  filter(!is.null(model)) %>%
  mutate(
    gridPred = map(model, ~ {
      tibble(
        cumulativeGDD = gridGDD$cumulativeGDD,
        FLSHat = predict(.x, newdata = gridGDD)
      )
    })
  ) %>%
  select(germplasmName, plotNumber, Group, gridPred) %>%
  unnest(gridPred)

predSmoothGrid <- predSmoothGrid %>%
  mutate(FLSHat = pmin(FLSHat, 10))

avgOverallLogistic <- predSmoothGrid %>%
  group_by(cumulativeGDD) %>%
  summarise(FLSAvg = mean(FLSHat, na.rm = TRUE), .groups = "drop")

avgGroupLogistic <- predSmoothGrid %>%
  group_by(Group, cumulativeGDD) %>%
  summarise(FLSAvg = mean(FLSHat, na.rm = TRUE), .groups = "drop")

pOverall <- ggplot(avgOverallLogistic, aes(x = cumulativeGDD, y = FLSAvg)) +
  geom_line(color = "darkgreen", size = .8) +
  labs(x = "Cumulative GDD", y = "Average FLS", title = "Overall Logistic Growth") +
  theme_bw()

pGroup <- ggplot(avgGroupLogistic, aes(x = cumulativeGDD, y = FLSAvg, color = Group)) +
  geom_line(size = .8) +
  labs(x = "Cumulative GDD", y = "Average FLS", title = "Logistic Growth by Group") +
  theme_bw()

pOverall | pGroup


##If you want to see a specific plot use this code 
one_plot <- logisticFits %>%
  filter(germplasmName == "IL2021-36639", plotNumber == 110)

dat  <- one_plot$data[[1]]   # observed FLS
pred <- one_plot$preds[[1]]

ggplot() +
  geom_point(data = dat,
             aes(cumulativeGDD, FLS),
             color = "blue") +
  geom_line(data = pred,
            aes(cumulativeGDD, FLSHat),
            color = "red",
            linewidth = 1) +
  labs(
    title = paste(one_plot$germplasmName, "Plot", one_plot$plotNumber),
    x = "Cumulative GDD",
    y = "Flag Leaf Senescence"
  ) +
  theme_bw()

##Finding the earliest, average, and latest lines to use as references 
plotTiming <- logisticFits %>%
  filter(!is.null(model)) %>%
  mutate(
    t0 = map_dbl(model, ~ coef(.x)["t0"])
  ) %>%
  select(germplasmName, plotNumber, Group, t0) %>%
  ungroup()  
early_plot <- plotTiming %>%
  slice_min(t0, n = 1)

late_plot <- plotTiming %>%
  slice_max(t0, n = 1)

avg_plot <- plotTiming %>%
  mutate(dist = abs(t0 - mean(t0))) %>%
  slice_min(dist, n = 1)
selected_plots <- bind_rows(
  early_plot %>% mutate(type = "Early"),
  avg_plot   %>% mutate(type = "Average"),
  late_plot  %>% mutate(type = "Late")
)

selected_curves <- predLong %>%
  inner_join(
    selected_plots,
    by = c("germplasmName", "plotNumber")
  )


##Getting the plots for the earliest, average, and latest curves
latestSenCurvePlot <- logisticFits %>%
  filter(germplasmName == "NY12513-1-16-06-1545", plotNumber == 96)

dat  <- latestSenCurvePlot$data[[1]]   # observed FLS
pred <- latestSenCurvePlot$preds[[1]]
pt <- logisticFits %>%
  filter(germplasmName == "NY12513-1-16-06-1545", plotNumber == 96) %>%
  filter(!is.null(model)) %>%
  mutate(
    t0 = coef(model[[1]])["t0"],
    K  = coef(model[[1]])["K"],
    FLS_at_t0 = K / 2
  ) %>%
  select(t0, FLS_at_t0)
ggplot() +
  geom_point(data = dat,
             aes(cumulativeGDD, FLS),
             color = "blue") +
  geom_point(data = pt,
             aes(x = t0, y = FLS_at_t0),
             color = "green",
             size = 3) +
  geom_line(data = pred,
            aes(cumulativeGDD, FLSHat),
            color = "red",
            linewidth = 1) +
  labs(
    title = paste(latestSenCurvePlot$germplasmName, "Plot", latestSenCurvePlot$plotNumber),
    x = "Cumulative GDD",
    y = "Flag Leaf Senescence"
  ) +
  theme_bw()

avgSenCurvePlot <- logisticFits %>%
  filter(germplasmName == "X17-1413-42-2-5-4", plotNumber == 190)

dat  <- avgSenCurvePlot$data[[1]]   # observed FLS
pred <- avgSenCurvePlot$preds[[1]]
pt_avg <- logisticFits %>%
  filter(germplasmName == "X17-1413-42-2-5-4", plotNumber == 190) %>%
  filter(!is.null(model)) %>%
  mutate(
    t0 = coef(model[[1]])["t0"],
    K  = coef(model[[1]])["K"],
    FLS_at_t0 = K / 2
  ) %>%
  select(t0, FLS_at_t0)

ggplot() +
  geom_point(data = dat,
             aes(cumulativeGDD, FLS),
             color = "blue") +
  geom_line(data = pred,
            aes(cumulativeGDD, FLSHat),
            color = "red",
            linewidth = 1) +
  geom_point(    data = pt_avg,
                 aes(x = t0, y = FLS_at_t0),
                 color = "black",
                 size = 3) +
  labs(
    title = paste(avgSenCurvePlot$germplasmName, "Plot", avgSenCurvePlot$plotNumber),
    x = "Cumulative GDD",
    y = "Flag Leaf Senescence"
  ) +
  theme_bw()

earlySenCurvePlot <- logisticFits %>%
  filter(germplasmName == "22PU-1028", plotNumber == 168)

dat  <- earlySenCurvePlot$data[[1]]   # observed FLS
pred <- earlySenCurvePlot$preds[[1]]
pt_early <- logisticFits %>%
  filter(germplasmName == "22PU-1028", plotNumber == 168) %>%
  filter(!is.null(model)) %>%
  mutate(
    t0 = coef(model[[1]])["t0"],
    K  = coef(model[[1]])["K"],
    FLS_at_t0 = K / 2
  ) %>%
  select(t0, FLS_at_t0)

ggplot() +
  geom_point(data = dat,
             aes(cumulativeGDD, FLS),
             color = "blue") +
  geom_line(data = pred,
            aes(cumulativeGDD, FLSHat),
            color = "red",
            linewidth = 1) +
  geom_point(data = pt_early,
             aes(x = t0, y = FLS_at_t0),
             color = "black",
             size = 3) +
  labs(
    title = paste(earlySenCurvePlot$germplasmName, "Plot", earlySenCurvePlot$plotNumber),
    x = "Cumulative GDD",
    y = "Flag Leaf Senescence"
  ) +
  theme_bw()

##Finding area under the curve
trapz <- function(x, y) {
  # Remove NAs to avoid diff/head/tail errors
  valid <- !is.na(x) & !is.na(y)
  x <- x[valid]
  y <- y[valid]
  
  if(length(x) < 2) return(NA_real_)  # cannot integrate with <2 points
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

# Ensure predLong has correct numeric columns
predLongClean <- predLong %>%
  mutate(
    cumulativeGDD = as.numeric(cumulativeGDD),
    FLSHat = as.numeric(FLSHat)
  )

# Calculate area under curve
areaUnderSenCurve <- predLongClean %>%
  select(-"Group") %>%
  group_by(germplasmName, plotNumber) %>%
  arrange(cumulativeGDD) %>%
  summarise(
    areaUnderSenCurve = trapz(cumulativeGDD, FLSHat),
    .groups = "drop"
  )

head(areaUnderSenCurve)

##Add it to the overall dataframe
big6All <- big6All%>% 
  left_join(areaUnderSenCurve, by = c("germplasmName", "plotNumber"))

##Get senescence rate and duration
senMetrics <- vector("list",nrow(logisticFits))
names(senMetrics) <- paste(logisticFits$germplasmName, logisticFits$plotNumber, sep = "_")

for (i in seq_len(nrow(logisticFits))) {
  
  res <- logisticFits[i, ]
  dat <- res$data[[1]]
  pred <- res$preds[[1]]
  
  if (is.null(dat) || is.null(pred)) next
  
  ## Duration in GDD
  FLSLevels <- 1:9
  
  gddLevels <- sapply(FLSLevels, function(k){
    idx <- which(pred$FLSHat >= k)[1]
    if (is.na(idx)) NA_real_ else pred$cumulativeGDD[idx]
  })
  
  julianLevels <- sapply(FLSLevels, function(k){
    ## interpolate Julian date for the same FLS level
    ## simple linear approximation using the observed data
    idx <- which(dat$FLS >= k)[1]
    if (is.na(idx)) NA_real_ else dat$julianDate[idx]
  })
  
  ## duration
  durationGDD <- gddLevels[9] - gddLevels[1]
  durationJulian <- julianLevels[9] - julianLevels[1]
  
  ## Rate of senescence (derivative)
  ## finite difference approximation: delta FLS / delta GDD
  dFLS_dGDD <- diff(pred$FLSHat) / diff(pred$cumulativeGDD)
  meanRate <- mean(dFLS_dGDD, na.rm = TRUE)  # average rate over the spline
  
  senMetrics[[i]] <- tibble(
    germplasmName = res$germplasmName,
    plotNumber = res$plotNumber,
    durationGDDOnset = durationGDD,
    durationJulianOnset = durationJulian,
    meanRate = meanRate
  )
}
senMetricsSummary <- bind_rows(senMetrics)

##Now find averages across programs
senMetricsGroup <- combinedSenFinal %>%
  group_by(germplasmName, plotNumber, Group) %>%
  summarise(
    # FLS 1-9 in cumulativeGDD
    gdd_1 = cumulativeGDD[which(FLS >= 1)[1]],
    gdd_9 = cumulativeGDD[which(FLS >= 9)[1]],
    julian_1 = julianDate[which(FLS >= 1)[1]],
    julian_9 = julianDate[which(FLS >= 9)[1]],
    durationGDD = gdd_9 - gdd_1,
    durationJulian = julian_9 - julian_1,
    meanRate = (FLS[length(FLS)] - FLS[1]) / (cumulativeGDD[length(FLS)] - cumulativeGDD[1]),
    .groups = "drop"
  )
senMetricsByGroup <- senMetricsGroup %>%
  group_by(Group) %>%
  summarise(
    mean_durationGDD = mean(durationGDD, na.rm = TRUE),
    mean_durationJulian = mean(durationJulian, na.rm = TRUE),
    mean_rate = mean(meanRate, na.rm = TRUE),
    n_plots = n(),
    .groups = "drop"
  )
##Group Averages
senMetricsByGroup

##Get onsetDate and duration from heading as traits as well
senMetrics <- sampleGroups %>%
  group_by(germplasmName, plotNumber) %>%
  summarise(
    senOnset  = ifelse(any(FLS >= 1), min(cumulativeGDD[FLS >= 1]), NA_real_),
    GDD_FLS10 = {
      # if any >=10 use earliest >=10
      if (any(FLS >= 10, na.rm = TRUE)) {
        min(cumulativeGDD[which(FLS >= 10)], na.rm = TRUE)
      } else {
        # find index of last (largest cumulativeGDD) non-NA observation
        safe_gdd <- ifelse(is.na(cumulativeGDD), -Inf, cumulativeGDD)
        last_idx  <- which.max(safe_gdd)
        last_FLS  <- FLS[last_idx]
        # use last GDD only if last recorded score is 9
        if (!is.na(last_FLS) && last_FLS == 9) cumulativeGDD[last_idx] else NA_real_
      }
    },
    
    Group = unique(Group),
    .groups = "drop"
  )

##Now find Senescence Rate curves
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
# 2. Overall Trial Average (Ignoring Group)
avgTrialTotal <- rateLong %>%
  group_by(cumulativeGDD) %>%
  summarise(
    meanSenRate = mean(senRate, na.rm = TRUE),
    .groups = "drop"
  )
# --- GRAPH 1: Smooth Group Averages ---
p_groups_smooth <- ggplot(avgRateByGroup, aes(x = cumulativeGDD, y = meanSenRate, color = Group)) +
  # 'span' controls smoothness; lower is wigglier, higher is smoother
  geom_smooth(method = "loess", span = 0.3, se = FALSE, linewidth = 1.2) +
  labs(
    x = "Cumulative GDD",
    y = "Senescence Rate",
    title = "Smooth Average by Group"
  ) +
  theme_bw() +
  # This ensures the legend is a clean horizontal line
  guides(color = guide_legend(override.aes = list(fill = NA)))
  
p_overall_smooth <- ggplot(avgTrialTotal, aes(x = cumulativeGDD, y = meanSenRate)) +
  geom_smooth(method = "loess", span = 0.3, se = FALSE, color = "black", linewidth = 1.5) +
  labs(
    x = "Cumulative GDD",
    y = "Senescence Rate",
    title = "Smooth Overall Trial Average"
  ) +
  theme_bw()

p_overall_smooth | p_groups_smooth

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

##Adding Senescence duration from heading
##Getting Area Under the curve for Sen Rate as a trait
big6All <- big6All %>%
  mutate(
    gDDHeading = gDData$cumulativeGDD[match(Heading, gDData$julianDate)]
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
big6All <- big6All %>%
  left_join(
    senMetrics %>% select(germplasmName,plotNumber,headingSenDuration),
    by = c("germplasmName", "plotNumber")
  )

##Area Under the Curve for SenRate 

flsWidth <- predLongClean %>%
  group_by(germplasmName, plotNumber, Group) %>%
  summarise(
    aucSenRate = trapz(cumulativeGDD, FLSHat),
    amplitude = max(FLSHat, na.rm = TRUE) - min(FLSHat, na.rm = TRUE),
    width_index = aucSenRate / amplitude,
    .groups = "drop"
  )
big6All <- big6All %>%
  left_join(flsWidth %>% select(germplasmName,plotNumber,aucSenRate), 
            by = c("germplasmName","plotNumber"))
##Senescence disregulation 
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
    maturityJD = as.numeric(PM),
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

big6All <- big6All %>%
  left_join(FLS_at_maturity %>% select(germplasmName,plotNumber,FLS_at_maturity),
            by = c("germplasmName","plotNumber"))

##Bring in other traits from senMetrics
big6All <- big6All %>%
  left_join(senMetrics %>% select(germplasmName,plotNumber,senOnset),
            by = c("germplasmName","plotNumber"))
##Bring in other traits calculated
big6All <- big6All %>%
  left_join(maxRateByPlot %>% select(germplasmName,plotNumber,GDD_at_maxRate,maxSenRate),
            by = c("germplasmName","plotNumber"))

##Find normalized duration of senescence 


big6All <-big6All %>%
  mutate(normlaizedTimeToMaxRate = GDD_at_maxRate- senOnset)

##Senescence rates over the curves are stored in rateLong




##Pull in precipitation information
lat <- 40.078910 
lon <- -88.244530  
year <- 2025

pre <- get_power(
  community = "ag",
  lonlat = c(lon, lat),
  pars = "PRECTOTCORR",   # daily precipitation (mm/day)
  temporal_api = "DAILY",
  dates = c(paste0(year, "0101"), paste0(year, "1231"))
)


##Change to julian date and make percipiation cumulative
cumulPrecJulian <- pre %>%
  mutate(
    date = as.Date(YYYYMMDD),
    julian_day = yday(date),
    precip_mm = PRECTOTCORR,
    cum_precip_mm = cumsum(precip_mm)
  )
ggplot(cumulPrecJulian, aes(julian_day, cum_precip_mm)) +
  geom_line(color = "blue", linewidth = 1) +
  labs(
    x = "Julian Day",
    y = "Cumulative Precipitation (mm)",
    title = paste("Cumulative Precipitation –", year)
  ) +
  theme_minimal()


##Find Moisture Content Curves
##Create dataframe with 3 timepoints and their MC for each line
MCLong <- big6All %>%
  select(germplasmName,plotNumber,pMMC,fiveDays,grainMC,PM,fiveDaysDate,harvestDate,Group) %>%
  mutate(grainMC = grainMC/100)%>%
  mutate(harvestDate = as.numeric(183)) %>%##Julian Date for harvest
  pivot_longer(
    cols = c(pMMC,fiveDays, grainMC),
    names_to = "timepoint",
    values_to = "MC"
  ) %>%
  mutate(
    julianDate = case_when(
      timepoint == "pMMC" ~ PM,
      timepoint == "fiveDays" ~ fiveDaysDate,
      timepoint == "grainMC" ~ harvestDate
    )
  )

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
    headingDate = Heading,
    julianDate, FLS, PM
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
         pMMC, fiveDays, grainMC,
         PM,
         fiveDaysDate, harvestDate,Group) %>%
  mutate(
    grainMC = grainMC / 100
  ) %>%
  mutate(harvestDate = as.numeric(183)
  )%>%
  pivot_longer(
    cols = c(pMMC, fiveDays, grainMC),
    names_to = "timepoint",
    values_to = "MC"
  ) %>%
  mutate(
    julianDate = case_when(
      timepoint == "pMMC" ~ PM,
      timepoint == "fiveDays" ~ fiveDaysDate,
      timepoint == "grainMC" ~ harvestDate
    )
  )


MCLongGDD <- MCLong2 %>%
  left_join(gDData, by = "julianDate") %>%  # adds cumulativeGDD column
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

##Find Expected PM matuirty date assuming 40% = PM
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
expDecayFitsGDD <- expDecayFitsGDD %>%
  filter(!is.na(GDD_40))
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
mean14 <- mean(harvestPointsGDD$harvestGDD, na.rm=TRUE)
mean40 <- mean(harvestPointsGDD$GDD_40,na.rm=TRUE)
gDDPM <- MCLongGDD %>%
  filter(timepoint =="pMMC")
meanPM <- mean(gDDPM$cumulativeGDD)
meanMC <- mean(big6All$pMMC)


pOverallGDD <- ggplot(avgOverallGDD, aes(x =cumulativeGDD, y = MCAvg)) +
  geom_line(color = "darkgreen", size = 1) +
  annotate("point", x = mean14, y = 0.14, color = "blue", size = 3) +   # 14% MC
  annotate("point", x = mean40, y = 0.40, color = "orange", size = 3) + # 40% MC
  annotate("point", x = meanPM, y = meanMC, color = "purple", size = 3) + # observed maturity MC
  labs(x = "GDD", y = "Average MC", title = "Overall MC Decay") +
  theme_bw()

pOverallGDD

##Adding HMD and expected maturity
big6All <- big6All %>%
  left_join(harvestPointsGDD %>% select (germplasmName,plotNumber,harvestGDD,GDD_40),
            by = c("germplasmName", "plotNumber"))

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
        PM_julian = PM,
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
  ) %>%
  left_join(maxRateByPlot %>% select(germplasmName,plotNumber,GDD_at_maxRate),
            by =c("germplasmName","plotNumber"))

mc_plots <- list()
sen_plots <- list()
fls_plots <- list()

# --- Row 1: MC Limits ---
mc_x_range <- range(c(selected_MC_GDD$cumulativeGDD, mcAnnotations$PM_GDD, mcAnnotations$GDD_40, mcAnnotations$harvestGDD), na.rm = TRUE)
mc_y_range <- range(selected_MC_GDD$MCHat, na.rm = TRUE)

# --- Row 2: Senescence Rate Limits ---
sen_x_range <- range(c(selected_rateLong$cumulativeGDD, senAnnotations$senOnsetGDD, senAnnotations$PM_GDD), na.rm = TRUE)
sen_y_range <- range(selected_rateLong$senRate, na.rm = TRUE)

# --- Row 3: FLS Limits ---
# Extract all GDD and FLS values from the nested data frames in logisticFits
all_fls_gdd <- unlist(lapply(logisticFits$data, function(d) d$cumulativeGDD))
all_fls_val <- unlist(lapply(logisticFits$data, function(d) d$FLS))

fls_x_range <- range(all_fls_gdd, na.rm = TRUE)
fls_y_range <- c(0, max(all_fls_val, na.rm = TRUE))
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
    geom_point(data = mcPts, aes(x = PM_GDD, y = PM_MC), color = "purple", size = 3) +
    geom_point(data = mcPts, aes(x = GDD_40, y = 0.40), color = "orange", size = 3) +
    geom_point(data = mcPts, aes(x = harvestGDD, y = 0.14), color = "darkgreen", size = 3) +
    scale_color_manual(values = c(Early = "red", Average = "black", Late = "blue")) +
    labs(title = paste(germ) , x = "GDD", y = "MC") +
    theme_bw() + theme(legend.position = "none")+
    lims(x = mc_x_range, y = mc_y_range)
  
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
    geom_point(data = senOnsetPoint, aes(x = cumulativeGDD, y = senRate), color = "yellow", size = 3) +
    geom_point(data = senPMPoint, aes(x = cumulativeGDD, y = senRate), color = "purple", size = 3) +
    scale_color_manual(values = c(Early = "red", Average = "black", Late = "blue")) +
    labs(title = paste(germ), x = "GDD", y = "Rate") +
    theme_bw() + theme(legend.position = "none")+
    lims(x=sen_x_range, y= sen_y_range)
  
  # ----- Observed vs predicted FLS -----
  logFitPlot <- logisticFits %>%
    filter(germplasmName == germ, plotNumber == plotNum)
  
  dat  <- logFitPlot$data[[1]]
  pred <- logFitPlot$preds[[1]]
  
  flsPts <- senAnnotations %>%
    filter(germplasmName == germ, plotNumber == plotNum)
  
  flsOnsetPoint <- pred %>%
    filter(cumulativeGDD <= flsPts$senOnsetGDD) %>%
    slice_max(cumulativeGDD, n = 1)
  
  flsPMPoint <- pred %>%
    filter(cumulativeGDD <= flsPts$PM_GDD) %>%
    slice_max(cumulativeGDD, n = 1)
  
  pFLS <- ggplot() +
    geom_point(data = dat, aes(x = cumulativeGDD, y = FLS), color = "blue") +
    geom_vline(xintercept = senPts$GDD_at_maxRate, linetype = "dashed", color = "red") +
    geom_line(data = pred, aes(x = cumulativeGDD, y = FLSHat), color = "red", linewidth = 1) +
    geom_point(data = flsOnsetPoint, aes(x = cumulativeGDD, y = FLSHat), color = "yellow", size = 3) +
    geom_point(data = flsPMPoint, aes(x = cumulativeGDD, y = FLSHat), color = "purple", size = 3) +
    labs(title = paste(germ), x = "GDD", y = "FLS") +
    theme_bw()+
    lims(x = fls_x_range, y = fls_y_range)
  
  # 2. Store the plots in the lists instead of printing
  mc_plots[[i]]  <- pMC
  sen_plots[[i]] <- pSen
  fls_plots[[i]] <- pFLS
}

# 3. Combine them using patchwork
# We concatenate the lists: Row 1 (all MC), Row 2 (all Sen), Row 3 (all FLS)
final_plot <- wrap_plots(c(mc_plots, sen_plots, fls_plots), ncol = 3, byrow = TRUE)

# 4. Display the result
print(final_plot)
##Running heritablity scores on all traits of interest
##Running heritabilities on traits of interest
big6All$blockNumber <- as.factor(big6All$blockNumber)

## Compute number of replicates
n_rep <- length(unique(big6All$plotNumber)) / length(unique(big6All$germplasmName))

startCol <- which(names(big6All) == "Flag.leaf.senescence.score...0.9.percentage.scale.day.181.COMP.0001478") + 1
traitCols <- names(big6All)[startCol:length(names(big6All))]
big6All[traitCols] <- lapply(big6All[traitCols], function(x) as.numeric(as.character(x)))
big6All$rowNumber <- factor(big6All$rowNumber)
big6All$colNumber <- factor(big6All$colNumber)
big6All <- big6All[order(big6All$rowNumber, big6All$colNumber), ]
herit_results <- data.frame(
  trait = character(),
  H2 = numeric(),
  stringsAsFactors = FALSE
)

for(trait in traitCols) {
  
  # Skip traits with all NA
  if(all(is.na(big6All[[trait]]))) next
  
  # Force trait to numeric
  big6All[[trait]] <- as.numeric(big6All[[trait]])
  
  # Fit ASReml model with blockNumber as fixed effect
  fixed_formula <- as.formula(paste(trait, "~ blockNumber"))
  
  mod <- tryCatch({
    asreml(
      fixed = fixed_formula,
      random = ~ as.factor(germplasmName),
      data = big6All,
      residual = ~ ar1(rowNumber):ar1(colNumber),
      na.action = na.method(y = "include", x = "include")
    )
  }, error = function(e) {
    # Print the error message to the console!
    message("Failed on trait: ", trait)
    message("Error: ", e$message) 
    return(NULL)
  })
  if(is.null(mod)) next  # skip if model failed
  
  # Extract variance components
  varcomp <- summary(mod)$varcomp
  sigma_g <- varcomp$component[1]
  sigma_e <- varcomp$component[2]
  
  # Calculate heritability
  H2 <- sigma_g / (sigma_g + sigma_e / n_rep)
  
  # Store result
  herit_results <- rbind(herit_results, data.frame(trait = trait, H2 = H2))
}
herit_results$H2 <- round(herit_results$H2, 4)
herit_results


##Check for significant differences
big6All <- big6All %>%
  mutate(
Group = case_when(
  grepl("^IL|^07-19334$", germplasmName) ~ "IL",
  grepl("^OH", germplasmName) ~ "OH",
  grepl("^X", germplasmName)  ~ "X",
  grepl("^PU|21PU|22PU", germplasmName) ~ "PU",
  grepl("^NY", germplasmName) ~ "NY",
  grepl("^MI", germplasmName) ~ "MI"))
big6All$blockNumber <- as.factor(big6All$blockNumber)
big6All$Group <- as.factor(big6All$Group)

startCol <- which(names(big6All) ==
                    "Flag.leaf.senescence.score...0.9.percentage.scale.day.181.COMP.0001478") + 1

traitCols <- big6All %>%
  select(where(is.numeric)) %>%
  select(-matches("^Flag\\.leaf\\.senescence")) %>%
  names()
                            
##Create empty lists for storage
anova_summary <- tibble(
  trait = character(),
  anova_p = numeric(),
  shapiro_p = numeric(),
  shapiro_pass = logical(),
  levene_p = numeric(),
  levene_pass = logical(),
  n_obs = integer()
)

anova_models   <- list()
trait_hist     <- list()
tukey_results  <- list()
diagnostics    <- list()

for (trait in traitCols) {
  
  # Skip empty traits
  if (all(is.na(big6All[[trait]]))) next
  
  big6All[[trait]] <- as.numeric(big6All[[trait]])
  
  dat <- big6All %>%
    select(Group, blockNumber, all_of(trait)) %>%
    drop_na()
  
  if (nrow(dat) < 5) next
  
  # --------------------
  # ANOVA
  # --------------------
  form <- as.formula(paste(trait, "~ Group + blockNumber"))
  fit <- aov(form, data = dat)
  
  anova_p <- summary(fit)[[1]]["Group", "Pr(>F)"]
  
  res_df <- tibble(
    fitted = fitted(fit),
    residuals = residuals(fit)
  )
  
  resid_plot <- ggplot(res_df, aes(x = fitted, y = residuals)) +
    geom_point(alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    theme_bw() +
    labs(
      title = paste("Residuals vs Fitted:", trait),
      x = "Fitted values",
      y = "Residuals"
    )
  
  qq_plot <- ggplot(res_df, aes(sample = residuals)) +
    stat_qq() +
    stat_qq_line() +
    theme_bw() +
    labs(
      title = paste("QQ plot:", trait)
    )
  
  # --------------------
  # Histogram
  # --------------------
  trait_hist[[trait]] <- ggplot(dat, aes(x = .data[[trait]])) +
    geom_histogram(bins = 30, fill = "skyblue", color = "black") +
    theme_bw() +
    labs(title = paste("Histogram:", trait))
  
  # --------------------
  # Residual diagnostics
  # --------------------
  res <- residuals(fit)
  
  shapiro <- shapiro.test(res)
  shapiro_pass <- shapiro$p.value > 0.05
  
  levene <- leveneTest(residuals ~ Group, data = cbind(dat, residuals = res))
  levene_p <- levene$`Pr(>F)`[1]
  levene_pass <- levene_p > 0.05
  
 
  # --------------------
  # Tukey HSD
  # --------------------
  tuk <- TukeyHSD(fit, "Group")
  tukey_results[[trait]] <- as.data.frame(tuk$Group)
  
  # --------------------
  # Store model + diagnostics
  # --------------------
  anova_models[[trait]] <- fit
  
  diagnostics[[trait]] <- list(
    residuals = res,
    shapiro = shapiro,
    levene = levene,
    resid_plot = resid_plot,
    qq_plot = qq_plot
  )
  
  # --------------------
  # Summary row
  # --------------------
  anova_summary <- bind_rows(
    anova_summary,
    tibble(
      trait = trait,
      anova_p = anova_p,
      shapiro_p = shapiro$p.value,
      shapiro_pass = shapiro_pass,
      levene_p = levene_p,
      levene_pass = levene_pass,
      n_obs = nrow(dat)
    )
  )
}

##To check overall results use
anova_summary[[normali]]
##To check histograms use
trait_hist[["grainArea"]]
##To check Tukey use 
tukey_results[["grainArea"]]
##to check shapiro test and levene test use
diagnostics[["grainArea"]]$shapiro
diagnostics[["grainArea"]]$levene
##To check qqplots and residual plots use
diagnostics[["grainArea"]]$qq_plot
diagnostics[["grainArea"]]$resid_plot
##Loop for all the diagnostics

trait_list <- names(trait_hist)  # all traits to loop over

for(trait in trait_list){
  
  # Extract plots
  hist_plot <- trait_hist[[trait]]
  qq_plot <- diagnostics[[trait]]$qq_plot
  resid_plot <- diagnostics[[trait]]$resid_plot
  
  # Create text grobs for Shapiro and Levene tests
  shapiro_text <- ggplot() + 
    annotate("text", x=0.5, y=0.5, 
             label = paste0("Shapiro p = ", round(diagnostics[[trait]]$shapiro$p.value, 4)), 
             size=5) + 
    theme_void()
  
  levene_text <- ggplot() + 
    annotate("text", x=0.5, y=0.5, 
             label = paste0("Levene p = ", round(diagnostics[[trait]]$levene$`Pr(>F)`[1], 4)), 
             size=5) + 
    theme_void()
  
  # Tukey test as text
  tukey_df <- tukey_results[[trait]]
  tukey_text <- paste(capture.output(print(tukey_df)), collapse = "\n")
  tukey_plot <- ggplot() + 
    annotate("text", x=0, y=1, label=tukey_text, hjust=0, vjust=1, size=3) + 
    theme_void()
  
  # Combine plots in patchwork
  panel <- (hist_plot | qq_plot | resid_plot) /
    (shapiro_text | levene_text | tukey_plot) +
    plot_annotation(title = trait)
  
  # Print each panel
  print(panel)
  
}



##Making violin plots to compare groups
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

startCol <- which(names(big6All) == "Flag.leaf.senescence.score...0.9.percentage.scale.day.181.COMP.0001478") +1
traitCols <- big6All %>%
  select(where(is.numeric)) %>%
  select(
    -matches("^Flag\\.leaf\\.senescence\\.score"),
    -plotNumber,
    -blockNumber
  ) %>%
  names()

plot_list <- list()

for(trait in traitCols){
  
  df_filtered <- remove_outliers(big6All, yvar = trait)
  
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

##Begin Factor Analytical Modeling
startCol <- which(
  names(big6All) ==
    "Flag.leaf.senescence.score...0.9.percentage.scale.day.181.COMP.0001478"
) + 1

fa_traits <- big6All[, startCol:ncol(big6All)]
##Build FA matrix 
fa_traits <- fa_traits %>%
  select(where(is.numeric)) %>%
  drop_na()
fa_rows <- as.numeric(rownames(fa_traits))
##Scale traits
  vars <- apply(fa_traits, 2, var)
  fa_traits <- fa_traits[, vars > 0]
fa_scaled <- scale(fa_traits)
qr_obj <- qr(fa_scaled)
fa_indep <- fa_scaled[, qr_obj$pivot[1:qr_obj$rank]]
##Run analysis
library(psych)
fa_mod <- fa(
  fa_indep,
  nfactors = 3,
  rotate = "varimax",
  fm = "pa"
)


print(fa_mod$loadings, cutoff = 0.3)
##Get Scores
fa_scores <- as.data.frame(fa_mod$scores)
colnames(fa_scores) <- c("FA1", "FA2","FA3")


##Cluster graph for scores
set.seed(123)
k <- 3   # number of clusters
clust <- kmeans(fa_scores, centers = k)
fa_scores$cluster <- factor(clust$cluster)
library(plotly)

plot_ly(
  fa_scores,
  x = ~FA1,
  y = ~FA2,
  z = ~FA3,
  color = ~cluster,
  type = "scatter3d",
  mode = "markers"
)

##Now make a factor analytical model (genotypical)
fls_col <- which(names(big6All) ==
                   "Flag.leaf.senescence.score...0.9.percentage.scale.day.181.COMP.0001478")
traitCols <- names(big6All)[(fls_col + 1):ncol(big6All)]
traitCols <- traitCols[traitCols != "Group"]


genoFactors <- big6All %>%
  select(
    germplasmName, blockNumber, rowNumber, colNumber, Group,plotNumber,replicate,
    all_of(traitCols)
  ) %>%
  pivot_longer(
    cols = all_of(traitCols),
    names_to = "Trait",
    values_to = "Value"
  ) 
genoFactors$Trait <- as.factor(genoFactors$Trait)
genoFactors$rowNumber <-as.factor(genoFactors$rowNumber)
genoFactors$colNumber <- as.factor(genoFactors$colNumber)
genoMatrix <- as.matrix(big6All[, traitCols])
genoFactors <- genoFactors %>%
  mutate(
    Trait = factor(Trait),
    germplasmName = factor(germplasmName),
    blockNumber = factor(blockNumber),
    rowNumber = factor(rowNumber),
    colNumber = factor(colNumber)
  ) %>%
  arrange(Trait,plotNumber, rowNumber,colNumber)

# remotes::install_github("zaja10/UtilityFunctions")
library(UtilityFunctions)
genoFactors$rowNumber <- as.numeric(as.character(genoFactors$rowNumber))
genoFactors$colNumber <- as.numeric(as.character(genoFactors$colNumber))

test.df <- genoFactors %>% complete(Trait,
                                    colNumber = 2:25,
                                    rowNumber = 17:32)

colnames(genoMatrix) <- traitCols
mod_fa2 <- asreml(
  fixed = Value ~ Trait,
  random = ~ fa(Trait, 2):germplasmName,
  residual = ~ diag(Trait):ar1(rowNumber):ar1(colNumber),
  data = genoFactors,
  na.action = na.method(y = "include", x = "include"),
  maxit = 50,
  workspace = 1e9,
  ai.sing=TRUE
)

lrt(mod_fa3, mod_fa2)
summary(mod_fa)$varcomp
wald(mod_fa)



##Figuring out FA Models
