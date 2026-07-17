library(MsBackendMsp)

##(1) Read msp files ===========================================================
files <- list.files("Data/1100_N/", pattern = ".msp", full.names = T, recursive = T)
sp <- Spectra(files, source = MsBackendMsp(), expoerName = T)
spectraVariables(sp)

##(1.2) ========================================================================
sp$intensity <- lapply(sp$intensity, function(x) {x <- round(x/max(x)*100, 2)})
#sp <- filterIntensity(sp, intensity = c(2, Inf))

## Data Origin, this is used to store the raw data name so that we can check the corresponding raw data in case needed.
sp$dataOrigin

##(2) Add RT, same format as MS-DIAL
sp$rtime <- as.numeric(gsub("\\_.*", "", sp$Comment))

##(3) Format precursor m/z
sp$precursorMz <- as.numeric(sp$PrecursorMZ)

##(4) Save msp file
export(sp, backend = MsBackendMsp(), file = "Result/1100/1100_N.msp")


#############################
#Note:
# Naming is very important. I found that the original name generated from QI does not work in MSDIAL.
#############################


#(2) Prepare csv table in order to add additional information ==================

StoreID <- gsub(".+\\\\([^\\\\]+)-n.*", "\\1", sp$dataOrigin)
DF <- data.frame(precursorMz = sp$precursorMz, RT = sp$rtime, dataOrigin = sp$dataOrigin, StoreID = StoreID)
write.csv(DF, file = "Result/1100/1100_N.csv", row.names = F)

#(3) Match and get the metaData ================================================
library(readxl)
library(tidyr)
library(dplyr)
library(readr)

##(3.1) Read and clean original data frame which contains most metaData
OriginalDF <- read_csv("Data/1100_N/1100NOriginal.csv") 

################################################################################
# Match RT and SoreID to the complete table
Part <- read_csv("Data/1100_N/Part.csv") 
inx <- which(OriginalDF$Mol_ID %in% Part$Mol_ID)
OriginalDF$RT[inx] <- Part$RT
OriginalDF$Store[inx] <- Part$StoreID
OriginalDF$MeasuredMZNeg[inx] <- Part$MeasuredMZNeg
write.csv(OriginalDF, file = "Data/1100_N/1100NOriginal.csv", row.names = F)
################################################################################

OriginalDF <- separate_rows(OriginalDF, RT, sep = "/") |>
  mutate(RT = as.numeric(RT)) |>
  mutate(MeasuredMZNeg = as.numeric(MeasuredMZNeg))


##(3.2) Read and clean msp extracted data frame
DBDF <- read_csv("Result/1100/1100_N.csv")

##(3.3) Search DBDF in OriginalDF
DBDFMatch <-  data.frame(DBDF, matrix(NA, nrow = nrow(DBDF), ncol = ncol(OriginalDF)))
names(DBDFMatch)[5:ncol(DBDFMatch)] <- colnames(OriginalDF)


for (i in 1:dim(DBDFMatch)[1]){
  OriDF <- filter(OriginalDF, Store == DBDFMatch$StoreID[i])
  for (j in 1:dim(OriDF)[1]){
    ## Consider Formic acid adduct
    if(isTRUE(abs(DBDFMatch$precursorMz[i] - OriDF$MeasuredMZNeg[j]) <= 0.02 | abs(DBDFMatch$precursorMz[i] - (OriDF$MeasuredMZNeg[j] +  46.00548)) <= 0.02) & isTRUE(abs(DBDFMatch$RT[i] - OriDF$RT[j]) <= 0.5)){
      print(j)
      DBDFMatch[i, 5:ncol(DBDFMatch)] <- OriDF[j, ]
    } 
  }
}

write.csv(DBDFMatch, "Result/1100/1100Match_N.csv", row.names = F)



#(4) ====================================== Check and add additional information
library(readxl)
library(MsBackendMsp)
metaData <- read_xlsx("Result/1100/1100Match_N.xlsx")
sp <- Spectra(object = "Result/1100/1100_N.msp", source = MsBackendMsp(), expoerName = T)
which(as.numeric(sp$PrecursorMZ) != metaData$precursorMz)
##(4.1) RT
sp$rtime <- as.numeric(gsub("\\_.*", "", sp$Comment))
sp$RETENTIONTIME <- sp$rtime
##(4.2) Formula
sp$FORMULA <- metaData$Formula
##(4.3) Data Origin
sp$dataOrigin <- paste0("1100N_", metaData$StoreID)
##(4.4) Data Name
sp$Name <- paste0("(1)NAME_", metaData$Name, "_", "(2)CLASS_", metaData$Class, "_",  "(3)ID_", metaData$Ordernumber, "_", "(4)File_", sp$dataOrigin)
##(4.4) Data Name
sp$DATABASE_ID <- 1:934
sp$`Compound ID` <- 1:934

##(4.5 Export)
export(sp, backend = MsBackendMsp(), file = "ResultFinal/1100_N/1100_N.msp")

##(4.6)
QI1100N <- data.frame(`Compound ID` = sp$`DATABASE_ID`, 
                      Formula = sp$FORMULA,
                      `Neutral Mass` = mass(sp$FORMULA, caseSensitive = T), 
                      `Retention Time (min)` = sp$RETENTIONTIME,
                      Description = sp$Name
                      )
write.csv(QI1100N, file = "ResultFinal/1100_N/QI1100N.csv", row.names = F)

