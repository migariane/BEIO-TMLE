* ============================================================================
*  eltmle (>= 4.0.4): TMLE + Super Learner for the ATE of smoking cessation
*  (qsmk) on weight change (wt82_71), NHEFS.
*  Mirror of the R analysis (tmle_nhefs_example.R).
*
*  Installation (once):
*      net install github, from("https://haghish.github.io/github/")
*      github install migariane/eltmle
*      ssc install causaldata
* ============================================================================
clear all
set more off

* ---------------------------------------------------------------------------
* Data: NHEFS, equivalent to causaldata::nhefs_complete in R.
* Downloaded automatically with `causaldata`; if it is unavailable (offline),
* the local file nhefs.dta is used instead (identical, n = 1566).
* ---------------------------------------------------------------------------
capture causaldata nhefs_complete, use clear download wd
if _rc {
    use "nhefs.dta", clear
}

* ============================================================================
* (1) eltmle default: SL.glm + SL.step + SL.glm.interaction.
*     The `bal` option adds the positivity diagnostic (kernel density plot)
*     and the covariate balance table.
* ============================================================================
eltmle wt82_71 qsmk sex race age school smokeintensity smokeyrs exercise active wt71, tmle bal
graph export "eltmle_bal.pdf", replace

* ============================================================================
* (2) eltmle + lasso (glmnet) + random forest + GAM (tmleglsrf).
* ============================================================================
capture causaldata nhefs_complete, use clear download wd
if _rc {
    use "nhefs.dta", clear
}
eltmle wt82_71 qsmk sex race age school smokeintensity smokeyrs exercise active wt71, tmleglsrf

exit, clear
