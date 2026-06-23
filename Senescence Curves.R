library(reshape2)
library(agricolae)
library(rrBLUP)
library(asreml)
library(vcfR)
library(data.table)
library(openmeteo)
library(lubridate)
library(sicegar)
library(tidyverse)
library(splines)
library(purrr)
library(patchwork)
##This script is for modeling senescence curves
##Use logistic growth curves

##Call in document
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
         /Spike.dry.weight...g.post.flowering.COMP.0001482*100)

##Model Senescence Curves for each plot
##Get GDD first
##Growing degree date function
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
    headingDate = Heading.time...Julian.date..JD..CO_321.0001233,
    julianDate, FLS, Maturity.time...physiological...Julian.date..JD..CO_321.0001288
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
    avgMat = mean(Maturity.time...physiological...Julian.date..JD..CO_321.0001288),
    .groups = "drop"
  )

##Average for all using JD
avgOverallJD <- sampleGroups %>%
  group_by(julianDate) %>%
  summarise(
    FLSAvg = mean(FLS, na.rm = TRUE),
    n= n(),
    avgMat = mean(Maturity.time...physiological...Julian.date..JD..CO_321.0001288),
    .groups = "drop"
  )
##For each group
avgGroup <- sampleGroups %>%
  group_by(Group,cumulativeGDD) %>%
  summarise(
    FLSAvg = mean(FLS, na.rm = TRUE),
    avgMat = mean(Maturity.time...physiological...Julian.date..JD..CO_321.0001288),
    n= n(),
    .groups = "drop"
  )
avgGroupJD <- sampleGroups %>%
  group_by(Group,julianDate) %>%
  summarise(
    FLSAvg = mean(FLS, na.rm = TRUE),
    n= n(),
    avgMat = mean(Maturity.time...physiological...Julian.date..JD..CO_321.0001288),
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
  distinct(germplasmName, plotNumber, headingDate, GDDatHeading,
           Maturity.time...physiological...Julian.date..JD..CO_321.0001288) %>%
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
sampleGroups <- combinedSenFinal %>%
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

logisticFits <- sampleGroups %>%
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
    min(sampleGroups$GDDatHeading, na.rm = TRUE),
    max(sampleGroups$cumulativeGDD, na.rm = TRUE),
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
##Test code 
ggplot(predLong,
       aes(cumulativeGDD, FLSHat,
           group = interaction(germplasmName, plotNumber))) +
  geom_line(alpha = 0.2, color = "gray40") +
  labs(
    x = "Cumulative GDD",
    y = "FLS",
    title = "Individual Logistic Senescence Curves"
  ) +
  theme_bw()


ggplot() +
  geom_line(
    data = predLong,
    aes(cumulativeGDD, FLSHat,
        group = interaction(germplasmName, plotNumber)),
    color = "grey75",
    alpha = 0.25
  ) +
  geom_line(
    data = selected_curves,
    aes(cumulativeGDD, FLSHat, color = type),
    linewidth = 1.3
  ) +
  scale_color_manual(
    values = c(
      Early = "red",
      Average = "black",
      Late = "blue"
    )
  ) +
  labs(
    title = "Representative Senescence Curves",
    x = "Cumulative GDD",
    y = "Flag Leaf Senescence",
    color = "Curve type"
  ) +
  theme_bw()

##Calculating Area under the Curve for the plots as a trait
trapz <- function(x, y) {
  # Remove NAs to avoid diff/head/tail errors
  valid <- !is.na(x) & !is.na(y)
  x <- x[valid]
  y <- y[valid]
  
  if(length(x) < 2) return(NA_real_)  # cannot integrate with <2 points
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

# Ensure predLong has correct numeric columns
predLongClean <- predLongGDD %>%
  mutate(
    cumulativeGDD = as.numeric(cumulativeGDD),
    FLSHat = as.numeric(MCHat)
  )

# Calculate area under curve
areaUnderSenCurve <- predLongClean %>%
  group_by(germplasmName, plotNumber, Group) %>%
  arrange(cumulativeGDD) %>%
  summarise(
    areaUnderSenCurve = trapz(cumulativeGDD, MCHat),
    .groups = "drop"
  )

head(areaUnderSenCurve)

##Merge with existing traits
senMetrics <- senMetrics %>%
  left_join(areaUnderSenCurve, by = c("germplasmName", "plotNumber"))

##Test Code
big6All <- big6All %>%
  ungroup() %>%
  mutate(
    PM_GDD = approx(
      x = gDData$julianDate,
      y = gDData$cumulativeGDD,
      xout = PM
    )$y,
    
    PM_plus5_julian =
      PM + 5,
    
    GDD_PM_plus5 = approx(
      x = gDData$julianDate,
      y = gDData$cumulativeGDD,
      xout = PM_plus5_julian
    )$y
  ) %>%
  mutate(
    fillAfterMat =
      fiveDaysDryWeight -matDryWeight,
    
    senComplete_by5d = .data$GDD_FLS10 <= .data$GDD_PM_plus5,
    gainedWeight_by5d = fillAfterMat > 0,
    filledAfterSen =
      !is.na(.data$GDD_FLS10) &
      senComplete_by5d &
      gainedWeight_by5d
  )
finalTable <- big6All %>%
  arrange(germplasmName) %>%
  select(
    germplasmName,
    plotNumber,
    PM_GDD,
    GDD_FLS10,
    GDD_PM_plus5,
    fillAfterMat,
    filledAfterSen
  )
table(big6All$filledAfterSen)

big6All %>%
  filter(filledAfterSen) %>%
  select(germplasmName, plotNumber, fillAfterMat, GDD_FLS10)


