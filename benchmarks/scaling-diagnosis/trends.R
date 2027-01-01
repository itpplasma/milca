# The table of trends of one input alone by lm and lme4: Rscript trends.R TABLE DEVICE OUTPUT INPUT...
# With more than one input also the table with all inputs held
a <- commandArgs(TRUE); d <- read.csv(a[1]); g <- factor(d[[a[2]]], unique(d[[a[2]]])); y <- log(abs(d[[a[3]]])); library(lme4)
trends <- function(x) {
  p <- ncol(x); m <- rowsum(cbind(y, x), g) / as.vector(table(g)); z <- x - m[g, -1, drop = FALSE]; G <- nlevels(g)
  slope <- function(k) lm.fit(cbind(1, x[k, , drop = FALSE]), y[k])$coefficients[-1]
  left <- matrix(sapply(levels(g), function(h) slope(g != h)), p)
  b <- if (G > p + 1) summary(lm(m[, 1] ~ m[, -1]))$coefficients[-1, , drop = FALSE] else matrix(NA, p, 2)
  t <- data.frame(y, z); names(t) <- c("y", v <- paste0("x", 1:p)); t$g <- g
  f <- lmer(as.formula(paste("y ~", paste(v, collapse = "+"), "+ (1 |g) +", paste0("(0 +", v, "|g)", collapse = "+"))), t,
            control = lmerControl("bobyqa", calc.derivs = FALSE, optCtrl = list(maxfun = 1e5, rhoend = 1e-9)))
  s <- as.data.frame(VarCorr(f)); s <- s$sdcor[match(v, s$var1)]; w <- summary(f)$coefficients[-1, , drop = FALSE]
  for (k in 1:p) cat(sprintf("| %s | %.3f +- %.3f | %.3f +- %.3f | %.3f +- %.3f | %.3f |\n", colnames(x)[k], slope(TRUE)[k],
    sqrt((G - 1) * mean((left[k, ] - mean(left[k, ]))^2)), b[k, 1], b[k, 2], w[k, 1], w[k, 2], s[k]))
}
x <- log(abs(as.matrix(d[a[-(1:3)]])))
cat("| Input | all rows | between devices | inside devices | scatter of the exponent inside |\n")
if (ncol(x) > 1) { trends(x); cat("one input alone\n") }
for (k in 1:ncol(x)) trends(x[, k, drop = FALSE])
