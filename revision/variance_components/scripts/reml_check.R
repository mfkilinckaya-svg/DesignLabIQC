# REML cross-check of nested-ANOVA variance components (lme4)
args <- commandArgs(TRUE)
suppressMessages(library(lme4))
d <- read.csv(args[1]); d <- d[d$analyte != "NRBC abs.", ]
d$date <- substr(d$timestamp, 1, 10)
an <- read.csv(args[2]); out <- list()
for (a in unique(d$analyte)) for (lv in c("L1","L2","L3")) {
  g <- d[d$analyte==a & d$level==lv & !is.na(d$result), ]
  g$y <- 100*(g$result/ave(g$result, g$lot)-1)
  g$AL <- interaction(g$analyser, g$lot, drop=TRUE)
  g$ALD <- interaction(g$AL, g$date, drop=TRUE)
  m <- lmer(y ~ 1 + (1|analyser) + (1|AL) + (1|ALD), data=g, REML=TRUE)
  v <- as.data.frame(VarCorr(m)); s2 <- setNames(v$vcov, v$grp)
  r <- an[an$analyte==a & an$level==lv, ]
  out[[length(out)+1]] <- data.frame(analyte=a, level=lv,
    reml_sd_analyser=sqrt(s2["analyser"]), reml_sd_analyser_lot=sqrt(s2["AL"]),
    reml_sd_day=sqrt(s2["ALD"]), reml_sd_within_day=sqrt(s2["Residual"]),
    reml_cv_repro=sqrt(sum(s2)), anova_cv_repro=r$cv_reproducibility,
    anova_sd_analyser=r$sd_analyser, singular=isSingular(m))
}
R <- do.call(rbind, out); R$diff <- R$reml_cv_repro - R$anova_cv_repro
write.csv(R, args[3], row.names=FALSE)
print(R[, c("analyte","level","reml_cv_repro","anova_cv_repro","diff","reml_sd_analyser","anova_sd_analyser")], digits=3)
cat("max |diff|:", max(abs(R$diff)), "\n"); cat(R.version.string, " lme4", as.character(packageVersion("lme4")), "\n")
