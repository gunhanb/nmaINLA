nmaINLA R package
===============
[![CRAN status](https://www.r-pkg.org/badges/version/nmaINLA)](https://cran.r-project.org/package=nmaINLA)

[![Total Downloads](https://cranlogs.r-pkg.org/badges/grand-total/nmaINLA)](https://cranlogs.r-pkg.org/badges/grand-total/nmaINLA)


`nmaINLA` is an R package for network meta-analysis, network meta-regression and pairwise meta-analysis using integrated nested Laplace approximations (INLA). It is the accompanying R package for our paper:

> Günhan BK, Friede T, Held L. A design-by-treatment interaction model for network meta-analysis and meta-regression with integrated nested Laplace approximations. *Research Synthesis Methods*. 2018;9:179-194. https://doi.org/10.1002/jrsm.1285

The package is in maintenance mode: it is kept working with current versions of R and INLA, but no new features are planned.


Installation
------------
`nmaINLA` needs the R package `INLA`, which is not on CRAN. Install it from the [INLA](https://www.r-inla.org) repository:

```r
install.packages("INLA",
                 repos = c(getOption("repos"),
                           INLA = "https://inla.r-inla-download.org/R/stable"),
                 dependencies = TRUE)
```

Then install `nmaINLA` from CRAN:

```r
install.packages("nmaINLA")
```


Example
-------
A consistency model for the smoking cessation data:

```r
library(INLA)
library(nmaINLA)

# Smoking cessation data: one row per study
data("Smokdat")

# Convert to one row per arm
SmokdatINLA <- create_INLA_dat(dat = Smokdat,
                               armVars = c(treatment = "t", responders = "r",
                                           sampleSize = "n"),
                               nArmsVar = "na", design = "des")

# Network plot
plot_nma(s.id = study, t.id = treatment, data = SmokdatINLA)

# Consistency model with a PC prior for the heterogeneity stdev: P(tau > 1) = 0.1
fit <- nma_inla(SmokdatINLA, likelihood = "binomial", type = "consistency",
                tau.prior = "pc", tau.par = c(1, 0.1))
print(fit)
```

```
Network meta-analysis using INLA
Relative treatment effects
     mean    sd 0.025quant 0.5quant 0.975quant
d12 0.480 0.371     -0.241    0.475      1.228
d13 0.825 0.220      0.407    0.819      1.277
d14 1.075 0.405      0.298    1.067      1.901
Heterogeneity stdev
      mean 0.025quant   0.5quant 0.975quant 
     0.770      0.515      0.752      1.131 
```

The relative treatment effects are log odds ratios compared to treatment 1. The last digits can differ slightly between versions of INLA.

Use `type = "jackson"` for the design-by-treatment interaction model of the paper. For more examples, including network meta-regression, see

```r
vignette("nmaINLA")
```


Testing
-------

The `testthat` package is used for testing. Tests reside in the
`tests/testthat` directory. 


License
-------

    nmaINLA is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 2 of the License, or
    (at your option) any later version.

    nmaINLA is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with nmaINLA  If not, see <http://www.gnu.org/licenses/>.

