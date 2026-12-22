* TMLE risk ratio and odds ratio for a binary outcome (NHEFS), eltmle 4.0.4.
* gain10 = 1 if weight gain 1971-1982 was 10 kg or more.
* Mirrors section 7 of tmle_analysis.R
version 15.1
clear all
set more off
foreach library in tmle tmleglsrf {
    use "nhefs.dta", clear
    gen byte gain10 = wt82_71 >= 10 if !missing(wt82_71)
    eltmle gain10 qsmk sex race age school smokeintensity ///
        smokeyrs exercise active wt71, `library'
    return list
}
