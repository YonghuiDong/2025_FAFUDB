# This script is to make MS-DIAL database compatible with Progenesis QI

library(MsBackendMsp)
##(1) Read msp files ===========================================================
files <- list.files("Data/MSDIAL/", pattern = ".msp", full.names = T, recursive = T)
sp <- Spectra(files[2], source = MsBackendMsp(), expoerName = T)
sp$`Compound ID` <- 1:322191
export(sp, backend = MsBackendMsp(), file = "ResultFinal/MSDIAL/Public_P.msp")

##(2) Prepare CSV file =========================================================
library(MSbox)
QIPublic <- data.frame(`Compound ID` = sp$`Compound ID`, 
                      Formula = sp$formula,
                      NM = NA,
                      PrecursorMZ = sp$precursorMz,
                      `Retention Time (min)` = sp$rtime,
                      Description = sp$name
                      )


QIPublic$Formula <- gsub("[+-]$", "", QIPublic$Formula)
QIPublic$Formula <- sub("^\\[(.*)\\]$", "\\1", QIPublic$Formul)

QIPublic$NM <- mass(QIPublic$Formula, caseSensitive = T)

write.csv(QIPublic, file = "ResultFinal/MSDIAL/QIPublic_P.csv", row.names = F)

