
Jurisdictions<- c("MAR")
# Jurisdictions<- c("MAR","SFA", "LOR", "SAC", "SDI", "DUV","TAM","BMP", "ORF", "ATL", "COO","MIN", "EBR", "ORL", "BAL", "SUF","WAY", "CLA", "NYC", "NJE", "MEC","CUY", "FRA", "HAM","PHI","SHE", "BEX","DFW","HAR", "TRV", "KIN", "DCM")
# dir <- "fix_scen2_reduced-nsg_job4949390_combined_156a386_2000-2000"
dir <- "Final_test_1234_3f741c6_100-100"

for (b in seq_along(Jurisdictions)) {
  
  CITY = Jurisdictions[b]
  paste("Model run for", CITY)
  message("Processing  ", Jurisdictions[b])
################### Start Copy step 3,4,5 from calibration-demo-multichain-mcmc #####

#Step 3: Importing LEM related packages
# Importing baseline environment
source("ModelCoreModules/Parameter_input/LoadBaselineWorkspace.R")

#  Load vparameters
# source("ModelCoreModules/Parameter_input/_targets.R") #Update Target as needed - Part of par_pop.R 
source("ModelCoreModules/Parameter_input/Module-Data.input.R")

# Load calibration related functions
source("Calibration/2_Workflow/util.R")
source("Calibration/2_Workflow/run_metropolis_hasting.R")
source("Calibration/2_Workflow/objective_fn.R")

# Load additional data not covered by current code
source("Calibration/2_Workflow/util_intervention.R")
source("Calibration/4_Visualization/plots.R")

########################################
#Step 4: Calibation parameter pre-processing
#This step select the free parameters to calibration. 
calib_param <- c("prop.HIV.aware","noG","nsG","s" ,"ass.eO" ,"ass.eS","psi" ,"phi1_" ,"alpha1_","mix.prob.YO", "mu_adj","d", "uio", "uis","v2","v3","T1_O","O_T")
#c("prop.HIV.aware","noG","nsG","s" ,"ass.eO" ,"ass.eS","psi" ,"phi1_" ,"alpha1_","mix.prob.YO", "mu_adj","d", "uio", "uis","v2","v3","T1_O","O_T")
param_info <- add_param(names = calib_param, par_info = par_info, WB = WB, CITY = CITY) 

# update newly loaded parameters
calpar <- param_info$calpar
calpar.info <- param_info$calpar.info

# Update vparameters with service updates (on psi) & intervention
vparameters <- add_intervention_to_param(vparameters, "No interventions")

########################################
#Step 5:
num_targets = sum(sapply(calib.target, length)) #Reduce hard-code, original 72





calibration_results_multiple <- readRDS(
  paste0(
    "Calibration/3_Results/calib_",
    dir, "_", Jurisdictions[b], ".rds"
  )
)


posterior_samples <- calibration_results_multiple$posterior_samples
# posterior_samples <- calibration_results_multiple$posterior_samples_combine
target_result<- run_model_with_sample(posterior_samples, calpar.info, vparameters, 
                                      vlist, calib.target, valid.target, 
                                      mode = "target", num_targets = num_targets) # Default verbal = TRUE

outa3 <-target_result$outa
message("Complete  ", Jurisdictions[b])
saveRDS(outa3, paste0("Capstone/Results/outa_list_NEW_",Jurisdictions[b],".rds"))

#### Compare
# outa1<-calibration_results_multiple$outa
outa2 <- outa_list <- readRDS(paste0("Capstone/Results/outa_list_", Jurisdictions, ".rds"))
outa3 <- readRDS(paste0("Capstone/Results/outa_list_NEW_MAR.rds"))
# Compare all elements (ignoring minor numerical precision differences)
isTRUE(all.equal(outa2, outa3))
####
}
