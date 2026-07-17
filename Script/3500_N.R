library(MsBackendMsp)

##(1) Read msp files
files <- list.files("Data/3500_N/", pattern = ".msp", full.names = T, recursive = T)
sp <- Spectra(files, source = MsBackendMsp(), expoerName = T)
spectraVariables(sp)

## Data Origin, this is used to store the raw data name so that we can check the corresponding raw data in case needed.
sp$dataOrigin

##(2) Add RT, same format as MS-DIAL
sp$rtime <- as.numeric(gsub("\\_.*", "", sp$Comment))

##(3) Format precursor m/z
sp$precursorMz <- as.numeric(sp$PrecursorMZ)

##(4) Save msp file
export(sp, backend = MsBackendMsp(), file = "Result/3550/3550_N.msp")


#############################
#Note:
# Naming is very important. I found that the original name generated from QI does not work in MSDIAL.
#############################


#(2) ================== prepare csv table in order to add additional information

StoreID <- gsub(".+\\\\([^\\\\]+)-n.*", "\\1", sp$dataOrigin)
DF <- data.frame(precursorMz = sp$precursorMz, RT = sp$rtime, dataOrigin = sp$dataOrigin, StoreID = StoreID)
write.csv(DF, file = "Result/3550/3550_N.csv", row.names = F)

#(3) ================================================ Match and get the metaData
library(readr)
library(tidyr)
library(dplyr)

##(3.1) Read and clean original data frame which contains most metaData
OriginalDF <- read_csv("Data/3500_N/3500Original.csv") 

################################################################################
## Calculate theoreticsl m/z at negative ion mode
OriginalDF$TheoreticalMZNeg2 = NA
for (i in 1:dim(OriginalDF)[1]){
  print(i)
  if(!grepl("\\+", OriginalDF$Formula[i]) & !is.na(OriginalDF$Formula[i])){
    OriginalDF$TheoreticalMZNeg2[i] = MSbox::mz(OriginalDF$Formula[i], caseSensitive = T, -1) - MSbox::mass("H1")
  }
}
write.csv(OriginalDF, file = "Data/3500_N/3500Original.csv", row.names = F)
################################################################################


OriginalDF <- separate_rows(OriginalDF, RT, sep = "/") |>
  mutate(RT = as.numeric(RT)) |>
  mutate(TheoreticalMZNeg2 = as.numeric(TheoreticalMZNeg2))


##(3.2) Read and clean msp extracted data frame
DBDF <- read_csv("Result/3550/3550_N.csv")

##(3.3) Search DBDF in OriginalDF
DBDFMatch <-  data.frame(DBDF, matrix(NA, nrow = nrow(DBDF), ncol = ncol(OriginalDF)))
names(DBDFMatch)[5:ncol(DBDFMatch)] <- colnames(OriginalDF)


for (i in 1:dim(DBDFMatch)[1]){
  OriDF <- filter(OriginalDF, StoreID == DBDFMatch$StoreID[i])
  for (j in 1:dim(OriDF)[1]){
    ## Consider Formic acid adduct
    if(isTRUE(abs(DBDFMatch$precursorMz[i] - OriDF$TheoreticalMZNeg2[j]) <= 0.02 | abs(DBDFMatch$precursorMz[i] - (OriDF$TheoreticalMZNeg2[j] +  46.00548)) <= 0.02) & isTRUE(abs(DBDFMatch$RT[i] - OriDF$RT[j]) <= 0.5)){
      print(j)
      DBDFMatch[i, 5:ncol(DBDFMatch)] <- OriDF[j, ]
    } 
  }
}

write.csv(DBDFMatch, "Result/3550/3550_match2.csv", row.names = F)



#(4) ====================================== Check and add additional information
library(readxl)
library(MsBackendMsp)
metaData <- read_xlsx("Result/3500/3500_match.xlsx")
sp <- Spectra(object = "Result/3500/3500_N.msp", source = MsBackendMsp(), expoerName = T)
which(as.numeric(sp$PrecursorMZ) != metaData$precursorMz)
##(4.1) RT
#sp$RETENTIONTIME <- sp$rtime
##(4.2) Formula
sp$FORMULA <- metaData$Formula
##(4.3) Data Origin
sp$dataOrigin <- paste0("3500N_", metaData$StoreID2)
##(4.4) Data Name
sp$Name <- paste0("(1)NAME_", metaData$Name, "_", "(2)CLASS_", metaData$Class, "_", "(3)SUBCLASS_", metaData$Subclass, "_", "(4)ID_", metaData$BBP, "(5)CAS_", metaData$CAS, "_", "(6)File_", sp$dataOrigin)
##(4.4) Data Name
sp$DATABASE_ID <- 1:1991
sp$`Compound ID` <- 1:1991

##(4.5 Export)
export(sp, backend = MsBackendMsp(), file = "ResultFinal/3500_N/3500_N.msp")
sp2 <- Spectra(object = "ResultFinal/3500_N/3500_N.msp", source = MsBackendMsp(), expoerName = T) # to check if i can read it

##(4.6)
QI3500N <- data.frame(`Compound ID` = sp$`DATABASE_ID`, 
                      Formula = sp$FORMULA,
                      `Neutral Mass` = mass(sp$FORMULA, caseSensitive = T), 
                      `Retention Time (min)` = sp$rtime,
                      Description = sp$Name
                      )
write.csv(QI3500N, file = "ResultFinal/3500_N/QI3500N.csv", row.names = F)
library(openxlsx)
# Latin letters are not recognized in csv, so I need to save it as xlsx
write.xlsx(QI3500N, file = "ResultFinal/3500_N/QI3500N.xlsx")



#(5) Match SDF file ============================================================
library(ChemmineR)
sdfset <- read.SDFset("Data/3500_N/3500.sdf")
write.SDFsplit(x=sdfset, filetag="myfile", nmol=1)
