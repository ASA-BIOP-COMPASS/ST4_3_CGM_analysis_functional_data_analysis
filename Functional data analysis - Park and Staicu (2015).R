# in this R script, we provide codes to implement the longitudinal functional principal component analysis of
# (Park and Staicu, 2015) on CGM data
library(lubridate)
library(refund)
library(readxl)
library(tidyverse)

# read the data
dat_file <- "Data\\input_data.xlsx"
cgm_dat1 <- read_excel(dat_file, sheet = 1)
cgm_dat2 <- read_excel(dat_file, sheet = 2)
cgm_dat3 <- read_excel(dat_file, sheet = 3)

#we are unable to share the real data we used for this analysis
#However, we provide the formatof the input file here:
#SUBJID2: unique subject identifier. In the data set that we ran this analysis on, there were 12 unique subjects
#LBDTC: date and time of CGM reading in the following format, yyyy-mm-ddThh:mm:ss. Timezone was UTC
#LBDY: study day in reference to treatment initiation. date of interest - reference date + 1 if date of interest is after reference date, reference date - #date of interest if date of interest is before reference date. We suggest using baseline date as the reference date if no treatment is used in the study
#CGM_mg_dL.r: CGM reading in mg/dL

df <- rbind(cgm_dat1, cgm_dat2, cgm_dat3) %>%
  mutate(LBDTC = as.POSIXct(LBDTC, format = "%Y-%m-%dT%H:%M:%S", tz = "UTC"),
         LBWK = sign(LBDY)*(((sign(LBDY)*LBDY - 1) %/% 7) + 1),
         LBMO = sign(LBDY)*(((sign(LBDY)*LBDY - 1) %/% 30) + 1)) %>%
  arrange(SUBJID2, LBDTC)
# filter(LBWK > 0)
colnames(df)=c("id","time","day","glucose","week","month")

# Convert a 7-day CGM trace to a 24-hour curve
# For example, the value between 00:00:00 and 00:00:05 of the 24-hour curve is the average
# of the glucose levels between 00:00:00 and 00:00:05 in 7 days.
# choose bin width in minutes
bin_minutes <- 5
n_measure_day <- 24*60/bin_minutes
ss <- seq(1,n_measure_day)/n_measure_day

weekly_24h_curve <- df %>% filter(between(week, -3,52)) %>%
  mutate(
    # time of day in minutes from midnight
    tod_min = hour(time) * 60 + minute(time),
    
    # assign to time-of-day bin
    tod_bin = floor(tod_min / bin_minutes) * bin_minutes
  ) %>%
  
  # stage 1: daily mean within each time-of-day bin
  group_by(id, week, day, tod_bin) %>%
  summarise(
    daily_mean_glucose = mean(glucose),
    n_in_bin_day = n(),
    .groups = "drop"
  ) %>%
  
  # stage 2: weekly mean across days
  group_by(id, week, tod_bin) %>%
  summarise(
    weekly_avg_glucose = mean(daily_mean_glucose),
    n_days_contributing = n(),
    .groups = "drop"
  ) %>%
  
  # helpful plotting variables
  mutate(
    tod_hour = tod_bin / 60,
    time_label = sprintf("%02d:%02d", tod_bin %/% 60, tod_bin %% 60)
  ) %>%
  
  arrange(id, week, tod_bin)


time_grid <- sort(unique(weekly_24h_curve$tod_hour))

# convert the long data frame to a wide one
weekly_wide <- weekly_24h_curve %>%
  mutate(tod_chr = paste0("t_", round(tod_hour,3))) %>%
  select(id, week, tod_chr, weekly_avg_glucose) %>%
  pivot_wider(
    names_from  = tod_chr,
    values_from = weekly_avg_glucose
  ) %>%
  arrange(id, week) %>%
  as.data.frame()

# impute the missing values
# the missing values occur because some time points may not have CGM measurement
# collected at any day of a week
for(x in 1:nrow(weekly_wide)){
  r <- unlist(weekly_wide[x,-c(1,2)])
  if(any(is.na(r))){
    weekly_wide[x,-c(1,2)] <- imputeTS::na_kalman(r)
  }
}
# metadata
curve_info <- weekly_wide %>%
  select(id, week)

# functional matrix
Y <- weekly_wide %>%
  select(-id, -week) %>%
  as.matrix()

# common argument values
argvals <- sort(unique(weekly_24h_curve$tod_hour))
ss <- argvals
TT <- seq(0,1,length.out=55)

# subject id for longitudinal structure
id <- curve_info$id
visit <- curve_info$week
visit[visit>0] <- visit[visit>0]-1
visit <- visit + abs(min(visit))
visit.time <- visit/max(visit)

# fit the functional PCA
lfpca.fit <- fpca.lfda(Y = Y, subject.index = id,  
          visit.index = visit, obsT = visit.time, 
          LongiModel.method = 'fpca.sc',
          mFPCA.pve = 0.95, funcArg = argvals, numTEvalPoints=55)
# amount of variance explained vs number of PCs
plot(cumsum(lfpca.fit$mFPCA.scree.eval)/sum(lfpca.fit$mFPCA.scree.eval), type='l', 
     ylab = "Percentage of variance explained")
points(cumsum(lfpca.fit$mFPCA.scree.eval)/sum(lfpca.fit$mFPCA.scree.eval), pch=16)

# here, we use 5 PCs
n_efunction <- 5
# visualize the PCs
matplot(ss, lfpca.fit$mFPCA.efunctions[,1:n_efunction], type='l', xlab='s',
        ylab='estimated eigen fn')
legend("topleft",
       legend = paste("EF",seq(1,n_efunction)),
       col = 1:n_efunction,
       lty = 1,
       lwd = 1)

# visualize the principal component scores for each subject
# we use the first PC as an example
matplot(TT, do.call(cbind, lapply(lfpca.fit$sFPCA.xiHat.bySubj, function(a) a[,1])),
        xlab="visit time (T)", ylab="xi_hat(T)", main = "k = 1", type='l')
legend("topleft",
       legend = unique(id),
       col = 1:length(unique(id)),
       lty = 1,
       lwd = 1)
