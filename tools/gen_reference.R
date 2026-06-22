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
# 2PL / GPCM references from installed TAM (TAM::tam.mml.2pl)
load("IRTC/data/data.sim.rasch.rda")
m3 <- TAM::tam.mml.2pl(resp=data.sim.rasch, irtmodel="2PL", verbose=FALSE)
saveRDS(list(xsi=as.numeric(m3$xsi$xsi), B=as.numeric(m3$B),
             beta=as.numeric(m3$beta), deviance=as.numeric(m3$deviance)),
        "IRTC/tests/testthat/fixtures/ref_2pl.rds")

load("IRTC/data/data.gpcm.rda")
m4 <- TAM::tam.mml.2pl(resp=data.gpcm, irtmodel="GPCM", verbose=FALSE)
saveRDS(list(xsi=as.numeric(m4$xsi$xsi), B=as.numeric(m4$B),
             deviance=as.numeric(m4$deviance)),
        "IRTC/tests/testthat/fixtures/ref_gpcm2pl.rds")
cat("2PL REFERENCES WRITTEN\n")

cat("REFERENCES WRITTEN\n")
cat("TAM version used:", as.character(packageVersion("TAM")), "\n")
