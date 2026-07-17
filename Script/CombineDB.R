library(MsBackendMsp)
files <- list.files("ResultFinal/CombinedDB/pos2/", pattern = ".msp", full.names = T, recursive = T)
sp <- Spectra(object = files, source = MsBackendMsp(), expoerName = T)
sp$Compound.ID <- NULL
sp$DATABASE_ID <- 1:10759
sp$`Compound ID` <- 1:10759
export(sp, backend = MsBackendMsp(), file = "ResultFinal/CombinedDB/FafuDB_Final/FafuDBPos_Final.msp")


# negtive ion mode
library(MsBackendMsp)
files <- list.files("ResultFinal/CombinedDB/neg2/", pattern = ".msp", full.names = T, recursive = T)
sp <- Spectra(object = files, source = MsBackendMsp(), expoerName = T)
sp$Compound.ID <- NULL
sp$DATABASE_ID <- 1:5625
sp$`Compound ID` <- 1:5625
export(sp, backend = MsBackendMsp(), file = "ResultFinal/CombinedDB/FafuDB_Final/FafuDBNeg_Final.msp")
