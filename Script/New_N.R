library(MsBackendMsp)

##(1) Read msp files ===========================================================
files <- list.files("Data/Neg/New_N/", pattern = ".msp", full.names = T, recursive = T)
sp <- Spectra(files, source = MsBackendMsp(), expoerName = T)
spectraVariables(sp)

##(1.2) ========================================================================
sp$intensity <- lapply(sp$intensity, function(x) {x <- round(x/max(x)*100, 2)})
#sp <- filterIntensity(sp, intensity = c(2, Inf))

## Data Origin, this is used to store the raw data name so that we can check the corresponding raw data in case needed.
sp$dataOrigin <- paste0("New_N/", basename(sp$dataOrigin))

##(2) Add RT, same format as MS-DIAL
sp$rtime <- as.numeric(gsub("\\_.*", "", sp$Comment))

##(3) Format precursor m/z
sp$precursorMz <- as.numeric(sp$PrecursorMZ)

##(4) Save msp file
export(sp, backend = MsBackendMsp(), file = "Result/New/New_N.msp")


#############################
#Note:
# Naming is very important. I found that the original name generated from QI does not work in MSDIAL.
#############################


#(2) Prepare csv table in order to add additional information ==================

StoreID <- sub("_neg\\.msp$", "", basename(sp$dataOrigin))
DF <- data.frame(precursorMz = sp$precursorMz, RT = sp$rtime, dataOrigin = sp$dataOrigin, StoreID = StoreID)
write.csv(DF, file = "Result/New/New_N.csv", row.names = F)

#(3) Match and get the metaData ================================================
library(tidyr)
library(dplyr)
library(readr)

##(3.1) Read and clean original dataframe which contains most metaData
OriginalDF <- read_csv("Data/Neg/New_N/NewN_Original.csv") 
OriginalDF <- separate_rows(OriginalDF, RT, sep = "/") |>
  mutate(RT = as.numeric(RT)) |>
  mutate(MeasuredMZPos = as.numeric(MeasuredMZPos))

##(3.2) Read and clean msp extracted data frame
DBDF <- read_csv("Result/New/New_N.csv")

##(3.3) Search DBDF in OriginalDF
DBDFMatch <-  data.frame(DBDF, matrix(NA, nrow = nrow(DBDF), ncol = ncol(OriginalDF)))
names(DBDFMatch)[5:ncol(DBDFMatch)] <- colnames(OriginalDF)

for (i in 1:dim(DBDFMatch)[1]){
  OriDF <- filter(OriginalDF, StoreID == DBDFMatch$StoreID[i])
  for (j in 1:dim(OriDF)[1]){
    ## Consider Formic acid adduct
    if(isTRUE(abs(DBDFMatch$precursorMz[i] - OriDF$MeasuredMZNeg[j]) <= 0.02 | 
              abs(DBDFMatch$precursorMz[i] - (OriDF$MeasuredMZNeg[j] +  46.00548)) <= 0.02 | 
              abs(DBDFMatch$precursorMz[i] - (2*OriDF$MeasuredMZNeg[j] + 1.007825)) <= 0.02) & 
       isTRUE(abs(DBDFMatch$RT[i] - OriDF$RT[j]) <= 0.5)){
      print(j)
      DBDFMatch[i, 5:ncol(DBDFMatch)] <- OriDF[j, ]
    } 
  }
}

write.csv(DBDFMatch, "Result/New/NewMatch_N.csv", row.names = F)



#(4) ====================================== Check and add additional information
library(readr)
library(MsBackendMsp)
library(MSbox)
metaData <- read_csv("Result/New/NewMatch_N.csv")
sp <- Spectra(object = "Result/New/New_N.msp", source = MsBackendMsp(), expoerName = T)
which(as.numeric(sp$PrecursorMZ) != metaData$precursorMz) # check if they are in the same order
##(4.1) RT
#sp$RETENTIONTIME <- sp$rtime
##(4.2) Formula
sp$FORMULA <- metaData$Formula
##(4.3) Data Origin
sp$dataOrigin <- paste0("NewN_", metaData$StoreID)
##(4.4) Data Name
sp$Name <- paste0("(1)NAME_", metaData$Name, "(2)CAS_", metaData$CAS, "_", "(3)File_", sp$dataOrigin)
##(4.4) Data Name
sp$DATABASE_ID <- 1:nrow(metaData)
sp$`Compound ID` <- 1:nrow(metaData)

##(4.5 Export)
export(sp, backend = MsBackendMsp(), file = "ResultFinal/New_N/NewN_Final.msp")

sp2 <- Spectra(object = "ResultFinal/New_N/NewN_Final.msp", source = MsBackendMsp(), expoerName = T) # to check if i can read it
##(4.6)
QINewN <- data.frame(`Compound ID` = sp$`DATABASE_ID`, 
                      Formula = sp$FORMULA,
                      `Neutral Mass` = mass(sp$FORMULA, caseSensitive = T), 
                      `Retention Time (min)` = sp$rtime,
                      Description = sp$Name
                      )

library(openxlsx)
# Latin letters are not recognized in csv, so I need to save it as xlsx
write.xlsx(QINewN, file = "ResultFinal/New_N/NewN_Final.xlsx")

