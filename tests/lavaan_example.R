library("lavaan")
library("MNIeffect")


# define and fit lavaan MGCFA model
# Holzinger Swineford
test_model <- ' visual  =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed   =~ x7 + x8 + x9 '
 
fit <- cfa(test_model, data = HolzingerSwineford1939, group = "school")
fit_global <- cfa(test_model, data = HolzingerSwineford1939, meanstructure = TRUE)


# report effects up to 3 decimal places 
EAD(fit, std = "global") |> round(3)
RESD(fit, std = "global") |> round(3)
RESD(fit, baseline = "Pasteur", std = "pooled") |> round(3) # = dMACS

MNIdir(fit) |> round(3)
MNIdir(fit, baseline = "Pasteur", include.sumscore = FALSE) |> round(3)

ED(fit) |> round(3)
ED(fit, baseline = fit_global, std = "global") |> round(3) 