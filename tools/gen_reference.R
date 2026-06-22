# Generate reference estimates from the installed (CRAN) TAM package.
suppressMessages(library(TAM))
dir.create("IRTC/tests/testthat/fixtures", recursive=TRUE, showWarnings=FALSE)

load("IRTC/data/data.sim.rasch.rda")
m1 <- TAM::tam.mml(resp=data.sim.rasch, verbose=FALSE)
saveRDS(list(xsi=as.numeric(m1$xsi$xsi), beta=as.numeric(m1$beta),
             variance=as.numeric(m1$variance), deviance=as.numeric(m1$deviance)),
        "IRTC/tests/testthat/fixtures/ref_rasch.rds")

load("IRTC/data/data.gpcm.rda")
m2 <- TAM::tam.mml(resp=data.gpcm, irtmodel="PCM", verbose=FALSE)
saveRDS(list(xsi=as.numeric(m2$xsi$xsi), deviance=as.numeric(m2$deviance)),
        "IRTC/tests/testthat/fixtures/ref_pcm.rds")
cat("REFERENCES WRITTEN\n")
cat("TAM version used:", as.character(packageVersion("TAM")), "\n")
