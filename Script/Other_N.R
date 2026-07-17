library(MsBackendMsp)

##(1) Read msp files ===========================================================
files <- list.files("Data/Other_N//", pattern = ".msp", full.names = T, recursive = T)
sp <- Spectra(files, source = MsBackendMsp(), expoerName = T)
spectraVariables(sp)

## Data Origin, this is used to store the raw data name so that we can check the corresponding raw data in case needed.
sp$dataOrigin

##(2) Add RT, same format as MS-DIAL
sp$rtime <- as.numeric(gsub("\\_.*", "", sp$Comment))

##(3) Format precursor m/z
sp$precursorMz <- as.numeric(sp$PrecursorMZ)

##(4) Save msp file
export(sp, backend = MsBackendMsp(), file = "Result/Other/Other_N.msp")

#(2) Prepare csv table in order to add additional information ==================

StoreID <- gsub(".+\\\\(.+)n\\..*", "\\1", sp$dataOrigin)
DF <- data.frame(precursorMz = sp$precursorMz, RT = sp$rtime, dataOrigin = sp$dataOrigin, StoreID = StoreID)
write.csv(DF, file = "Result/Other/Other_N.csv", row.names = F)

#(3) Match and get the metaData ================================================
library(readxl)
library(tidyr)
library(dplyr)

##(3.1) Read and clean original data frame which contains most metaData
OriginalDF <- read_csv("Data/Other_N/Other_N.csv") 


##(3.2) Read and clean msp extracted data frame
DBDF <- read_csv("Result/Other/Other_N.csv")

##(3.3) Search DBDF in OriginalDF
DBDFMatch <-  data.frame(DBDF, matrix(NA, nrow = nrow(DBDF), ncol = ncol(OriginalDF)))
names(DBDFMatch)[5:ncol(DBDFMatch)] <- colnames(OriginalDF)


for (i in 1:dim(DBDFMatch)[1]){
  OriDF <- filter(OriginalDF, StoreID == DBDFMatch$StoreID[i])
  for (j in 1:dim(OriDF)[1]){
    ## Consider Formic acid adduct
    if(isTRUE(abs(DBDFMatch$precursorMz[i] - OriDF$CalculatedMZNeg[j]) <= 0.02 | abs(DBDFMatch$precursorMz[i] - (OriDF$CalculatedMZNeg[j] +  46.00548)) <= 0.02) & isTRUE(abs(DBDFMatch$RT[i] - OriDF$RT[j]) <= 0.5)){
      print(j)
      DBDFMatch[i, 5:ncol(DBDFMatch)] <- OriDF[j, ]
    } 
  }
}

write.csv(DBDFMatch, "Result/Other/OtherMatch_N.csv", row.names = F)

#(4) ====================================== Check and add additional information
library(MsBackendMsp)
metaData <- read_csv("Result/Other/OtherMatch_N.csv")
sp <- Spectra(object = "Result/Other/Other_N.msp", source = MsBackendMsp(), expoerName = T)
which(as.numeric(sp$PrecursorMZ) != metaData$precursorMz)
##(4.1) RT
sp$rtime <- as.numeric(gsub("\\_.*", "", sp$Comment))
sp$RETENTIONTIME <- sp$rtime
##(4.2) Formula
sp$FORMULA <- metaData$Formula
##(4.3) Data Origin
sp$dataOrigin <- paste0("Other_", metaData$StoreID)
##(4.4) Data Name
sp$Name <- paste0("(1)NAME_", metaData$Name, "_", "(2)CLASS_", metaData$`Metabolite Class`, "_", "(3)File_", sp$dataOrigin)
##(4.4) Data Name
sp$DATABASE_ID <- 1:34
sp$`Compound ID` <- 1:34

##(4.5 Export)
export(sp, backend = MsBackendMsp(), file = "ResultFinal/Other_N/Other_N.msp")

##(4.6)
QIOtherN <- data.frame(`Compound ID` = sp$`DATABASE_ID`, 
                      Formula = sp$FORMULA,
                      `Neutral Mass` = mass(sp$FORMULA, caseSensitive = T), 
                      `Retention Time (min)` = sp$RETENTIONTIME,
                      Description = sp$Name
)
write.csv(QIOtherN, file = "ResultFinal/Other_N/QIOtherN.csv", row.names = F)


