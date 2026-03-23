### R code:
This code is for Scenario 1 with censoring rate at 50% in the simulation study of the main paper.

It includes R code for data generation and data analysis. In the data analysis part, we present the code for both IPW and MICE methods in the 2nd stage analysis, and both WHD and DHD methods in the 1st stage analysis. In the end, the overall correct rate for identifying optimal DTRs code is shown. Each part can be followed with the help of comments.

###Sample data:
This data is an example data generated from the included R code.

It includes the following variables:
Baseline covariates: X11, X12, X13, X14
First stage treatment: A
Indicator of whether subjects entered the 2nd stage: eta_observed
Post-baseline and pre-second stage covariates: X21, X22
Second stage treatment missness indicator: B_miss
Second stage treatment: B_observed
Second stage survival/censoring time: T2_observed
First stage survival/censoring time: T1_observed
Overall survival/censoring time: T_observed
Censoring indicator: delta






