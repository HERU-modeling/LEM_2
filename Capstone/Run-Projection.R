
rm(list = ls())

library(foreach)
library(doParallel)

myFile.name.replace <- c("Data_files/DM/Evidence-Inputs-Master_Service_Reduction")
capstone_scenario <- c("house_2027")
  # Possible capstone_scenario: c("SQ"),c("grant_disrupt"), c("medic_restr"), c("pred_budget"), c("house_2027")

######### 1. Set up ############
# #Step 2: Choosing city
# CITY <- "MEC" # MIA1, NYC1 for original, KIN, BAL, PHI
# 
# 
# #Step 3: Importing LEM related packages
# # Importing baseline environment
source("ModelCoreModules/Parameter_input/LoadBaselineWorkspace.R")
# 
# #  Load vparameters
# source("ModelCoreModules/Parameter_input/Par_targets.R") #Update Target as needed - Part of par_pop.R 
# source("ModelCoreModules/Parameter_input/Module-Data.input.R")
# 
# # Load calibration related functions
# source("Calibration/2_Workflow/util.R")
# source("Calibration/2_Workflow/run_metropolis_hasting.R")
# source("Calibration/2_Workflow/objective_fn.R")
# 
# # Load additional data not covered by current code
# source("Calibration/2_Workflow/util_intervention.R")
# source("Calibration/4_Visualization/plots.R")
# 
# 
# #Step 4: Calibation parameter pre-processing
# #This step select the free parameters to calibration. 
# calib_param <- c("prop.HIV.aware","noG","nsG","s" ,"ass.eO" ,"ass.eS","psi" ,"phi1_" ,"alpha1_","mix.prob.YO", "mu_adj","d", "uio", "uis","v2","v3","T1_O","O_T")#
# #calib_param <- calibration_results_multiple$calib_param
# param_info <- add_param(names = calib_param, par_info = par_info, WB = WB, CITY = CITY) 
# 
# # update newly loaded parameters
# calpar <- param_info$calpar
# calpar.info <- param_info$calpar.info
# 
# # Update vparameters with service updates (on psi) & intervention
# vparameters <- add_intervention_to_param(vparameters, "No interventions")
# 
# #Step 5:
# num_targets = sum(sapply(calib.target, length)) #Reduce hard-code, original 72
# calib_name = "Seed"
# num_mh_iter = 10
# num_resamples = 5
# git_commit <- system("git rev-parse --short HEAD", intern = TRUE)
# 
# #########Read-in save results####
# #calibration_results_multiple1 <- readRDS(paste0("Calibration/3_Results/calib_All_10000-5000-jun23_MEC.rds"))
# #calibration_results_multiple <- readRDS(paste0("Calibration/3_Results/calib_fix_scen2_reduced-nsg_job4949390_combined_156a386_2000-2000_MEC.rds"))
# get_calpar_info <- readRDS(paste0("Calibration/3_Results/calib_All_10000-5000-jun23_MEC.rds"))
# calib_param <- get_calpar_info$calib_param
# #Re-Run toget meta data
# param_info <- add_param(names = calib_param, par_info = par_info, WB = WB, CITY = CITY) 
# calpar <- param_info$calpar
# calpar.info <- param_info$calpar.info
# 
# #calib.par <- calibration_results_multiple$posterior_samples_combined[1,]
# 
# 
# # Attain inputs for objective function
# names.gp   = as.vector(vparameters$names.gp)
# names18    = as.vector(vparameters$names18)
# n.gp       = length(vparameters$names.gp)
# state.name = vparameters$state.name


################### Replace original value with new sampled value #####	
#vlist = fixed.list
#vparameters = fixed
source("Capstone/Function-Utility.R")
Jurisdictions <- c("MAR","SFA", "LOR", "SAC", "SDI", "DUV","TAM","BMP", "ORF", "ATL", "COO","MIN", "EBR", "ORL", "BAL", "SUF","WAY", "CLA")
#c("CLA", "NYC", "NJE", "MEC","CUY", "FRA", "HAM")
  # all.cities
#"MAR","SFA", "LOR", "SAC", "SDI", "DUV","TAM","BMP", "ORF", "ATL", "COO","MIN", "EBR", "ORL", "BAL", "SUF","WAY", "CLA",  
#"NYC", "NJE", "MEC","CUY", "FRA", "HAM","PHI","SHE", "BEX","DFW","HAR", "TRV", "KIN", "DCM"

dir <- "fix_scen2_reduced-nsg_job4949390_combined_156a386_2000-2000"
# dir <- "Final_test_1234_3f741c6_100-100"

plots_inc <- vector("list", length(Jurisdictions))
plots_ir  <- vector("list", length(Jurisdictions))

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
  # source("Calibration/2_Workflow/run_metropolis_hasting.R")
  # source("Calibration/2_Workflow/objective_fn.R")
  
  # Load additional data not covered by current code
  source("Calibration/2_Workflow/util_intervention.R")
  # source("Calibration/4_Visualization/plots.R")
  
  ########################################
  #Step 4: Calibation parameter pre-processing
  #This step select the free parameters to calibration. 
  calib_param <- c("prop.HIV.aware","noG","nsG","s" ,"ass.eO" ,"ass.eS","psi" ,"phi1_" ,"alpha1_","mix.prob.YO", "mu_adj","d", "uio", "uis","v2","v3","T1_O","O_T")

  param_info <- add_param(names = calib_param, par_info = par_info, WB = WB, CITY = CITY) 
  
  # update newly loaded parameters
  calpar <- param_info$calpar
  calpar.info <- param_info$calpar.info
  
  # Update vparameters with service updates (on psi) & intervention
  vparameters <- add_intervention_to_param(vparameters, "No interventions")
  
#browser()  
  ########################################  
  #Load Jurisdiction-specific results 
  calibration_results_multiple <- readRDS(
    paste0(
      "Calibration/3_Results/calib_",
      dir, "_", Jurisdictions[b], ".rds"
    )
  )
# calibration_results_multiple$posterior_samples_combined <- calibration_results_multiple$posterior_samples
    
posterior_samples_combined <- calibration_results_multiple$posterior_samples_combined  
# idx <- which(rowSums(posterior_samples_combined[-1, ] !=
#                        posterior_samples_combined[-nrow(posterior_samples_combined), ]) == 60) + 1
#Note: Get the same reuslt with: run_model_with_sample() function --> This reduce unused parameters & alow parallel computerization 

# Initialize empty 4D array
  outa_list <- array(
    NA_real_,
    dim = dim(calibration_results_multiple$outa)#c(length(idx),348,24,30) #c(10,348,24,30) #dim(calibration_results_multiple$outa)
  )
  
  names.gp   = as.vector(vparameters$names.gp)
  names18    = as.vector(vparameters$names18)
  n.gp       = length(vparameters$names.gp)
  state.name = vparameters$state.name
 # browser()
 #  calib.par <- posterior_samples_combined[1, ]
 #  # Note: Non-function version of load_calib_results are in Objective --> to-do: Update it if recalibrate
 #  update_par <- load_calib_result(calib.par) 
 #  x    <- update_par$x
 #  par3 <- update_par$par3 #par3[c("prop.HIV.aware", "noG", "nsG","s","ass.eO","ass.eS", "psi.m","phi1","alpha1","mix.prob.YO","mu_adj","d","uio","uis","v2","v3","T1_O","O_T")]
 #  
 #  # Run the model with new sampled values
 #  out_euler <- euler(x, vt, ode_model, par3)[, -1]
 #  outa <- array(
 #    out_euler[-1, ],
 #    dim = c(n, length(state.name), n.gp)
 #  )
 #  dimnames(outa)[[2]] <- state.name
 #  dimnames(outa)[[3]] <- names.gp
 #  # Return result
 #  outa
 #  browser()
  
  ########################################  
  # Set up parallel processing
  seed = 1111
  n_cores <- parallel::detectCores() - 1
  cl <- parallel::makeCluster(n_cores)
  parallel::clusterSetRNGStream(cl, iseed = seed)
  registerDoParallel(cl)
  
  # Run parallel simulations
  outa_results <- foreach(
    a = 1:nrow(calibration_results_multiple$outa), #nrow(calibration_results_multiple$outa)
    .packages = c("openxlsx"),
    .export = c("load_calib_result", "euler", "ode_model","vlist")
  ) %dopar% {
    message("Processing ", a, " of ", nrow(posterior_samples_combined)) #" of ", nrow(posterior_samples_combined)
    calib.par <- posterior_samples_combined[a, ]
    # Note: Non-function version of load_calib_results are in Objective --> to-do: Update it if recalibrate
    update_par <- load_calib_result(calib.par) 
    x    <- update_par$x
    par3 <- update_par$par3 #par3[c("prop.HIV.aware", "noG", "nsG","s","ass.eO","ass.eS", "psi.m","phi1","alpha1","mix.prob.YO","mu_adj","d","uio","uis","v2","v3","T1_O","O_T")]
   
    # Run the model with new sampled values
    out_euler <- euler(x, vt, ode_model, par3)[, -1]
    outa <- array(
      out_euler[-1, ],
      dim = c(n, length(state.name), n.gp)
    )
    dimnames(outa)[[2]] <- state.name
    dimnames(outa)[[3]] <- names.gp
    # Return result
    outa
#browser()    
  }
  # Combine results into a 4-dimensional array
  for (a in 1:nrow(calibration_results_multiple$outa)) { #nrow(calibration_results_multiple$outa)
    outa_list[a, , , ] <- outa_results[[a]]
  }
  # Stop parallel processing
  parallel::stopCluster(cl)


#browser()
message("Complete  ", Jurisdictions[b])
saveRDS(outa_list, paste0("Capstone/Results/outa_list_",capstone_scenario,"_",Jurisdictions[b],".rds"))

}
