library(MsBackendMsp)

##(1) Read msp files
files <- list.files("Data", pattern = ".msp", full.names = T, recursive = T)
sp <- Spectra(files, source = MsBackendMsp(), expoerName = T)
spectraVariables(sp)

## () Data Origin, this is used to store the raw data name so that we can check the corresponding raw data in case needed.
sp$dataOrigin

##(2) Add RT, same format as MS-DIAL
sp$rtime <- as.numeric(gsub("\\_.*", "", sp$Comment))

##(3) Format precursor m/z
sp$precursorMz <- as.numeric(sp$PrecursorMZ)

##(4) Calculate neutral mass (for QI)
library(MSbox)
sp$Neutral_Mass <- MSbox::mass("")

##(5) Save msp file
export(sp, backend = MsBackendMsp(), file = "Result/3450_N.msp")


#############################
#Note:
# Naming is very important. I found that the original name generated from QI does not work in MSDIAL.
#############################


#(2) ================== prepare csv table in order to add additional information

DF <- data.frame(precursorMz = sp$precursorMz, RT = sp$rtime, dataOrigin = sp$dataOrigin)
write.csv(DF, file = "Result/3450_N.csv", row.names = F)

#(3) ================================================ Match and get the metaData
library(readr)
library(tidyr)
library(dplyr)

##(3.1) Read and clean original data frame which contains most metaData
OriginalDF <- read_csv("Data/3540_Original_Dong.csv") 
OriginalDF <- separate_rows(OriginalDF, RT, sep = "/") |>
  mutate(RT = as.numeric(RT)) |>
  mutate(measuredMZ = as.numeric(measuredMZ))

##(3.2) Read and clean msp extracted data frame
DBDF <- read_csv("Result/3450_N.csv") |>
  mutate(StoreID = sub(".+\\\\([^\\\\]+)_.*$", "\\1", dataOrigin))

##(3.3) Search DBDF in OriginalDF
DBDFMatch <-  data.frame(DBDF, matrix(NA, nrow = nrow(DBDF), ncol = ncol(OriginalDF)))
names(DBDFMatch)[5:ncol(DBDFMatch)] <- colnames(OriginalDF)


for (i in 1:dim(DBDFMatch)[1]){
  OriDF <- filter(OriginalDF, StoreID == DBDFMatch$StoreID[i])
  for (j in 1:dim(OriDF)[1]){
    if(isTRUE(abs(DBDFMatch$precursorMz[i] - OriDF$measuredMZ[j]) <= 0.02) & isTRUE(abs(DBDFMatch$RT[i] - OriDF$RT[j]) <= 0.5)){
      print(j)
      DBDFMatch[i, 5:ncol(DBDFMatch)] <- OriDF[j, ]
    } 
  }
}

write.csv(DBDFMatch, "Result/3450_match.csv", row.names = F)



#(4) ====================================== Check and add additional information
library(readxl)
library(MsBackendMsp)
metaData <- read_xlsx("Result/3450/3450_match.xlsx")
sp <- Spectra(object = "Result/3450_N.msp", source = MsBackendMsp(), expoerName = T)
##(4.1) RT
sp$rtime <- as.numeric(gsub("\\_.*", "", sp$Comment))
sp$RETENTIONTIME <- sp$rtime
##(4.2) Formula
sp$FORMULA <- metaData$Formula
##(4.3) Data Origin
sp$dataOrigin <- paste0("3450N_", metaData$StoreID)
##(4.4) Data Name
sp$Name <- paste0("(1)NAME_", metaData$Name, "_", "(2)CLASS_", metaData$StructureClass, "_", "(3)SUBCLASS_", metaData$Note, "_", "(4)ID_", metaData$Ordernumber, "_", "(5)File_", sp$dataOrigin)
##(4.4) Data Name
sp$`Compound ID` <- 1:2651
sp$DATABASE_ID <- 1:2651

##(4.5 Export)
export(sp, backend = MsBackendMsp(), file = "ResultFinal/3450_N/3450_N.msp")

##(4.6)
QI3450N <- data.frame(`Compound ID` = sp$`DATABASE_ID`, 
                      Formula = sp$FORMULA,
                      `Neutral Mass` = mass(sp$FORMULA, caseSensitive = T),
                      `Retention Time (min)` = sp$RETENTIONTIME,
                      Description = sp$Name
                      )
write.csv(QI3450N, file = "ResultFinal/3450_N/QI3450N.csv", row.names = F)



