# OTB-SWtrends
Seasonal Kendall Trends on WQ

Uses blocking to define seasonality and check for autocorrelation.
if less than 4 observations in a block the test reverts to straight mann kendall
"p.adj": if autocorrelation is present, final p value is pval.corr, else pval
p.FDR: is Benjamini and Hochberg adjustment for multiple comparisons  (i.e. False Discovery Rate)
DW = Durbin Watson test statistic - not used
raw_td = slope significant before adjustment for multiple comparisons
final_td =   slope significant after adjustment for multiple comparisons
final_dir: slope, irrespective of significance level
raw_td = binary significant or not based on p.adj
raw_td = binary significant or not based on p.fdr
final_raw_est: includes descreasing, increasing or no trend based on raw result combinations of raw_td and final_dir
final_fdr_est: includes descreasing, increasing or no trend based on FDR result combinations of final_td and final_dir
Rel_val is the slope as a proportion of grand median value and rel_mag is "small" when < 10%, else large
use Station and Param and either final_raw_est or final_fdr_est, depending on if you want to include the FDR adjustment.






