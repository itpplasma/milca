# Restricted likelihood of the law without constraint in lme4 (GPL, run only): independent deviations of the
# level and of each exponent between devices. Usage: Rscript reml.R STD5.csv
library(lme4)
d <- read.csv(commandArgs(TRUE)[1])
inputs <- c("IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF")
for (v in c(inputs, "TAUTH")) d[[v]] <- log(abs(d[[v]]))
terms <- character()
for (v in inputs) {
  d[[paste0("w", v)]] <- d[[v]] - ave(d[[v]], d$TOK)
  d[[v]] <- d[[v]] - mean(d[[v]])
  terms <- c(terms, paste0("(0 + w", v, " | TOK)"))
}
f <- as.formula(paste("TAUTH ~", paste(c(inputs, "(1 | TOK)", terms), collapse = " + ")))
m <- lmer(f, d, REML = TRUE, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
print(data.frame(exponent = fixef(m), error = sqrt(diag(as.matrix(vcov(m))))), digits = 4)
print(as.data.frame(VarCorr(m))[, c("grp", "var1", "sdcor")], digits = 4)
