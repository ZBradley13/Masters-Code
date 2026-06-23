library(nasapower)
library(dplyr)
library(ggplot2)
library(lubridate)


##Need to get precipitation to be able to use it in senescence curves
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



