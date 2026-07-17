library(MsBackendMsp)

##(1) Read msp files ===========================================================
files <- list.files("Data/Pos/3500_P/", pattern = ".msp", full.names = T, recursive = T)
sp <- Spectra(files, source = MsBackendMsp(), expoerName = T)
spectraVariables(sp)

##(1.2) ========================================================================
sp$intensity <- lapply(sp$intensity, function(x) {x <- round(x/max(x)*100, 2)})
#sp <- filterIntensity(sp, intensity = c(2, Inf))

## Data Origin, this is used to store the raw data name so that we can check the corresponding raw data in case needed.
sp$dataOrigin <- paste0("3500_P/", basename(sp$dataOrigin))

##(2) Add RT, same format as MS-DIAL
sp$rtime <- as.numeric(gsub("\\_.*", "", sp$Comment))

##(3) Format precursor m/z
sp$precursorMz <- as.numeric(sp$PrecursorMZ)

##(4) Save msp file
export(sp, backend = MsBackendMsp(), file = "Result/3500/3500_P.msp")


#############################
#Note:
# Naming is very important. I found that the original name generated from QI does not work in MSDIAL.
#############################


#(2) Prepare csv table in order to add additional information ==================

StoreID <- sub("-pos\\.msp$", "", basename(sp$dataOrigin))
DF <- data.frame(precursorMz = sp$precursorMz, RT = sp$rtime, dataOrigin = sp$dataOrigin, StoreID = StoreID)
write.csv(DF, file = "Result/3500/3500_P.csv", row.names = F)

#(3) Match and get the metaData ================================================
library(tidyr)
library(dplyr)
library(readr)

##(3.1) Read and clean original dataframe which contains most metaData
OriginalDF <- read_csv("Data/Pos/3500_P/3500P_Original.csv") 
OriginalDF <- separate_rows(OriginalDF, RT, sep = "/") |>
  mutate(RT = as.numeric(RT)) |>
  mutate(MeasuredMZPos = as.numeric(MeasuredMZPos))

##(3.2) Read and clean msp extracted data frame
DBDF <- read_csv("Result/3500/3500_P.csv")

##(3.3) Search DBDF in OriginalDF
DBDFMatch <-  data.frame(DBDF, matrix(NA, nrow = nrow(DBDF), ncol = ncol(OriginalDF)))
names(DBDFMatch)[5:ncol(DBDFMatch)] <- colnames(OriginalDF)


for (i in 1:dim(DBDFMatch)[1]){
  OriDF <- filter(OriginalDF, Store == DBDFMatch$StoreID[i])
  for (j in 1:dim(OriDF)[1]){
    ## Consider [M+H], [M+Na], [M+K], [2M+Na], [2M+K], [2M+H], [M] adducts
    if(isTRUE(abs(DBDFMatch$precursorMz[i] - OriDF$TheoreticalMZPos[j]) <= 0.02 | 
              abs(DBDFMatch$precursorMz[i] - (OriDF$TheoreticalMZPos[j] + 21.981945)) <= 0.02 | 
              abs(DBDFMatch$precursorMz[i] - (OriDF$TheoreticalMZPos[j] + 37.955883)) <= 0.02 |
              abs(DBDFMatch$precursorMz[i] - (2*OriDF$TheoreticalMZPos[j] + 20.97412)) <= 0.02 |
              abs(DBDFMatch$precursorMz[i] - (2*OriDF$TheoreticalMZPos[j] + 36.948058)) <= 0.02 |
              abs(DBDFMatch$precursorMz[i] - (2*OriDF$TheoreticalMZPos[j] - 1.007825)) <= 0.02 |
              abs(DBDFMatch$precursorMz[i] - (OriDF$TheoreticalMZPos[j] - 1.007825)) <= 0.02) & 
       isTRUE(abs(DBDFMatch$RT[i] - OriDF$RT[j]) <= 0.5)){
      print(j)
      DBDFMatch[i, 5:ncol(DBDFMatch)] <- OriDF[j, ]
    } 
  }
}

write.csv(DBDFMatch, "Result/3500/3500Match_P.csv", row.names = F)



#(4) ====================================== Check and add additional information
library(readr)
library(MsBackendMsp)
library(MSbox)
metaData <- read_csv("Result/3500/3500Match_P.csv")
sp <- Spectra(object = "Result/3500/3500_P.msp", source = MsBackendMsp(), expoerName = T)
which(as.numeric(sp$PrecursorMZ) != metaData$precursorMz) # check if they are in the same order
##(4.1) RT
#sp$RETENTIONTIME <- sp$rtime
##(4.2) Formula
sp$FORMULA <- metaData$Formula
##(4.3) Data Origin
sp$dataOrigin <- paste0("3500P_", metaData$StoreID)
##(4.4) Data Name
sp$Name <- paste0("(1)NAME_", metaData$Name, "(2)CAS_", metaData$CAS, "_", "(3)File_", sp$dataOrigin)
##(4.4) Data Name
sp$DATABASE_ID <- 1:nrow(metaData)
sp$`Compound ID` <- 1:nrow(metaData)

##(4.5 Export)
export(sp, backend = MsBackendMsp(), file = "ResultFinal/3500_P/3500P_Final.msp")

sp2 <- Spectra(object = "ResultFinal/3500_P/3500P_Final.msp", source = MsBackendMsp(), expoerName = T) # to check if i can read it
##(4.6)
formula <- read_csv("Result/3500/formula.csv")
QI3500P <- data.frame(`Compound ID` = sp$`DATABASE_ID`, 
                      Formula = sp$FORMULA,
                      `Neutral Mass` = mass(formula$Formula, caseSensitive = T), 
                      `for2` = formula$`M/Z`,
                      `Retention Time (min)` = sp$rtime,
                      Description = sp$Name
                      )

library(openxlsx)
# Latin letters are not recognized in csv, so I need to save it as xlsx
write.xlsx(QI3500P, file = "ResultFinal/3500_P/QI3500P_Final2.xlsx")

