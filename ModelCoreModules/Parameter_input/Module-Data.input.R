############################################################################################
## DATA INPUT
## 1. directly load in fixed parameters (1-dim and multi-dim) and calibrated free parameters
## 2. CAE parameters
## Update: August 2026
###########################################################################################

## Read in data from excel file ##
myFile.name <- c("Data_files/DM/Evidence-Inputs-Master")

if (exists("myFile.name.replace", envir = .GlobalEnv)) {
  myFile.name <- get("myFile.name.replace", envir = .GlobalEnv)
}

WB <- openxlsx::loadWorkbook(paste0(myFile.name, ".xlsx"))

par_info <- read.xlsx(WB, sheet = "parameter_info") # first tab "parameter_info" for parameter info, e.g. name, dimension
vlist <- list() # initialize intermediate vlist (as a list) to save inputs
length(vlist) <- nrow(par_info) # number of input parameters
names(vlist) <- par_info$parameter # name of input parameters
vparameters <- vlist # initialize vparameters - parameter list used in model

# read in target - served as inputs for some parameters
source("ModelCoreModules/Parameter_input/Par_targets.R") #  Need to move up here since diag18.obs is needed for initial pop
# read in fixed parameters
source("ModelCoreModules/Parameter_input/Par_fix.R")
# read in initial population
source("ModelCoreModules/Parameter_input/Par_pop.R")
# read in calibrated free parameters
source("ModelCoreModules/Parameter_input/Par_cali.R")


vparameters <- vparameters[-which(sapply(vparameters, is.null))]
