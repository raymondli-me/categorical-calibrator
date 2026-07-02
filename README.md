# categoricalCalibrator

GPL-3 companion to the MIT [`categorical`](https://github.com/raymondli-me/categorical)
package. Given a fitted `categorical` MCA, it recomputes the same specific MCA two
independent ways — a from-scratch base-R SVD (the reference) and **FactoMineR** — and lines
every eigenvalue, coordinate, contribution and squared cosine up side by side, differences
ranked. If the maths is right, the largest disagreement is ~1e-13 (machine precision).

Kept separate so `categorical` itself stays free of any copyleft dependency; this package is
GPL-3 because it imports FactoMineR (GPL).

## Install

```r
# install.packages("remotes")
remotes::install_github("raymondli-me/categorical-calibrator")
```

## Use

```r
library(categorical)             # MIT: produces the fit
library(categoricalCalibrator)   # GPL: checks it

tt <- as.data.frame(Titanic)
df <- tt[rep(seq_len(nrow(tt)), tt$Freq), c("Class","Sex","Age")]
df$Survived <- tt$Survived[rep(seq_len(nrow(tt)), tt$Freq)]

fit <- mca_run(df, active = c("Class","Sex","Age"), group = "Survived", k = 3)

cal <- calibrate(fit)
cal$summary        # per-metric max |diff| across reference / categorical / FactoMineR (~1e-13)
cal$compare        # the full lined-up table, ranked by disagreement
cal$hcpc_ari       # cluster agreement vs FactoMineR HCPC
```

`mca_reference()` is the transparent, commented from-scratch MCA used as the reference.

## License

GPL-3. FactoMineR © its authors (GPL). `categorical` is MIT and separate.
