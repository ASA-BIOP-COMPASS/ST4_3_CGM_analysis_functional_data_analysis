# CGM Analysis using functional data analysis (FDA)
Author: Qi Wang, Siyu Zhang, Chenkun Wang, Vincent Tan

## Summary
Continuous Glucose Monitoring produces huge amounts of data, 1 line of data every 5 mins, 288 lines of data per day. How to summarize, present, and interpret this data becomes challenging. This code implements FDA.

### Input data
The script reads the first three sheets of Data/CGM_Insulin.xlsx and combines them. Each sheet is expected to contain these columns in this order:

Column	Description
SUBJID2	Unique subject identifier. The original analysis included 12 subjects.
LBDTC	CGM reading timestamp in UTC, formatted yyyy-mm-ddThh:mm:ss.
LBDY	Study day relative to treatment initiation. If no treatment is used, a baseline date can serve as the reference.
CGM_mg_dL.r	CGM glucose reading in mg/dL.
The script keeps observations in positive study weeks. It defines a week as 7 study days and a month as 30 study days, rather than a calendar month.

#### Requirements
Install the R packages used by the script:

r
content_copy
install.packages(c("lubridate", "refund", "readxl", "tidyverse", "imputeTS"))

##### Analysis workflow

1. Combine and prepare readings. Read three Excel sheets, parse timestamps as UTC, and calculate study-week and 30-day study-month indices.

2. Construct weekly 24-hour curves. Divide each day into 5-minute time-of-day bins. For each subject and week, calculate a daily mean within each available bin, then average those daily means across contributing days. This gives contributing days equal weight within a bin.

3. Fill gaps in the curves. Reshape the weekly curves into a subject-week-by-time-bin matrix and use Kalman-based imputation for missing bin values.

4. Fit LFPCA. Pass the curve matrix and subject-level visit information to refund::fpca.lfda(), using fpca.sc for the longitudinal model and a marginal FPCA variance-explained threshold of 0.95.

5. Visualize results. Plot cumulative variance explained, the first five estimated eigenfunctions, and first-component score trajectories by subject.

###### Checks before adapting the analysis
Check curve-column order. After pivot_wider(), confirm that columns of Y are in the same time-of-day order as argvals. The generated column names are strings, so their order should not be assumed to match numeric time order.

Check incomplete weeks. A weekly curve can be based on fewer than seven contributing days. Consider a minimum-coverage rule appropriate to your study.

Check imputation and visit times. Inspect weeks with extensive missing data before fitting the model. The visit-time scaling also requires a nonzero maximum visit value.

Check plotting dimensions. The eigenfunction plot assumes at least five components are available, and the score-trajectory plot assumes its returned time grid matches TT. Confirm both against the fitted object.
