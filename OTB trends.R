
#*******************************************************************************************;

# Project        :  OTB Regional Stormwater
#
# Program name   :  OTB Trends
#
# Date           :  12/24/25
#
# Description    :   Conducts seasonal mann kendall trend tests 
#
# Input datasets :   Various
#
# Output datasets:   trends_full_join
#
# Programmer(s)  :   Mike Wessel
#
#
#*******************************************************************************************;
#
# History:
#
#
#*******************************************************************************************


# See library statements below for needed packages that need to be installed if not already
# e.g.  install.packages("rkt",dependencies=TRUE) # package to perform seasonal kendall tau;

# open libraries
library(tidyverse)
library(haven)
library(rkt)
library(here)
library(forecast)
library(pracma)
library(xts)
library(lmtest)
library(EnvStats)
library(imputeTS)
library(car)
library(foreign)
library(kableExtra)

### CLEAR WORKSPACE - EACH RUN REQUIRES CLEARING CACHE TO RESET LISTS ETC..
rm(list = ls())


path<-file.path(".")

# declare within year sampling frequency for autocorrelation test
tsfreq<-12

### Haven package reads in a SAS dataset transposed to long format
landrun<-read_sas(file.path(path,"data","coastno_means_for_trends.sas7bdat"))|>
  rename(mon=month, Param=masterCode, yr=year, value=result)|>
  mutate(Station=as.factor(COASTAL_NO),lvl=as.factor("Surface"))|>
  select(Station,Param,lvl,yr,mon,value)


### Read in Location File
location<-read.csv(file.path(path,"data","OTB_Dbasins__g_83_Centroids.csv"))|>
  mutate(Station = as.character(COASTAL_NO))|>
  select(Station,DRNBASIN,Latitude,Longitude)

mut<-landrun

# takes monthly median value
med<-mut|>
  arrange(Station,Param,yr,mon,lvl)%>%
  group_by(Station,Param,yr,mon,lvl)%>%
  summarize(med_val=median(value,na.action=na.pass)) # allow NA's to pass

# produces count for nonmissing values
cnt<-med|>
  filter(!is.na(med_val))%>%
  group_by(Station,Param,lvl)%>%
  summarize(c.nomiss=n(),grand_med=median(med_val,na.action=na.rm))%>%
  droplevels()


subit <- full_join(med, cnt, by = c("Station","Param","lvl")) %>%
  filter(c.nomiss > 59) %>%
  droplevels()

# Fill all months 
ready <- subit %>%
  group_by(Station, Param, lvl) %>%
  complete(
    yr = full_seq(yr, 1),  
    mon = 1:12
  ) %>%
  ungroup() %>%
  arrange(Station, Param, yr, mon, lvl) %>%
  mutate(value = med_val)   # keep your field name expected downstream

# count number of nonmissing obs by block
blocks <- ready |>
  group_by(Station, Param, lvl, mon) |>
  summarise(n = sum(!is.na(med_val)), .groups = "drop")

# RKT kicks out warnings for blocks with less than 4 observations and uses MK instead of SMK in those instances
low_blocks <- blocks |>
  filter(n < 4) |>
  arrange(Station, Param, lvl, mon)|>
  group_by(Station, Param, lvl) |>
  summarise(
    blocks_lt4 = paste0(mon, " (n=", n, ")", collapse = "; "),
    .groups = "drop"
  )

# kable table of low block 
kable(low_blocks)|>
  kableExtra::kable_styling()


########################
# Conduct Tests using function code saved in data folder
# low block warnings expected which are noted in output. Test result is standard nonseasonal mk in these cases 
########################

source("rkt_func2.r")
output<-name(landrun,location)


########################
# Output results  as permanent datasets
########################



# Export to a txt file for GIS
write.table(output,"OTB trends full join.txt", sep=",",row.names = FALSE, col.names=TRUE)

# or use the leaflet package to plot directly from R using a ancillary program accessed via the github links below

  saveRDS(output, file = "OTB_trends_full_join.Rds")

# https://mikewessel.github.io/newPC/Trends.html
# https://github.com/mikewessel/newPC




