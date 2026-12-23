# Function 3: Load calibration results
# If "Single" Use Function 2  -> 1 Single vlist
# If "Sample" Use function 3  -> List of vlist
# Output: Either 1 Single vlist
rm(list = ls())

library(foreach)
library(doParallel)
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
Jurisdictions <- c("MAR")
  # all.cities
#"MAR","SFA", "LOR", "SAC", "SDI", "DUV","TAM","BMP", "ORF", "ATL", "COO","MIN", "EBR", "ORL", "BAL", "SUF","WAY", "CLA",  
#"NYC", "NJE", "MEC","CUY", "FRA", "HAM","PHI","SHE", "BEX","DFW","HAR", "TRV", "KIN", "DCM"

#dir <- "fix_scen2_reduced-nsg_job4949390_combined_156a386_2000-2000"
dir <- "Final_test_1234_3f741c6_100-100"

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
  
#browser()  
  ########################################  
  #Load Jurisdiction-specific results 
  calibration_results_multiple <- readRDS(
    paste0(
      "Calibration/3_Results/calib_",
      dir, "_", Jurisdictions[b], ".rds"
    )
  )
calibration_results_multiple$posterior_samples_combined <- calibration_results_multiple$posterior_samples
    
posterior_samples_combined <- calibration_results_multiple$posterior_samples_combined  
idx <- which(rowSums(posterior_samples_combined[-1, ] !=
                       posterior_samples_combined[-nrow(posterior_samples_combined), ]) == 60) + 1

# Initialize empty 4D array
  outa_list <- array(
    NA_real_,
    dim = dim(calibration_results_multiple$outa)#c(length(idx),348,24,30) #c(10,348,24,30) #dim(calibration_results_multiple$outa)
  )
  
  names.gp   = as.vector(vparameters$names.gp)
  names18    = as.vector(vparameters$names18)
  n.gp       = length(vparameters$names.gp)
  state.name = vparameters$state.name
  
# #browser()
#Loop
# #for(a in 101:200){ #nrow(posterior_samples_combined)
#   for(i in seq_along(idx)){
#     a <- (idx)[i]  
# message("Processing  ", a," of ",nrow(posterior_samples_combined))
# calib.par <- posterior_samples_combined[a,]
# par3 <- load_calib_result(calib.par)
# # Run the model with new sampled values
# out_euler <- euler(x, vt, ode_model, par3)[ ,-1]
# outa = array(out_euler[-1, ], dim = c(n, length(state.name), n.gp))
# dimnames(outa)[[2]] = state.name
# dimnames(outa)[[3]] = names.gp
# # Save outa into the 4th-dimensional structure
# #outa_list[a, , , ] <- outa
# outa_list[i,,,] <- outa
# #browser()
# }
  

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
    par3 <- load_calib_result(calib.par)
    # Run the model with new sampled values
    out_euler <- euler(x, vt, ode_model, par3)[, -1]
    outa <- array(
      out_euler[-1, ],
      dim = c(n, length(state.name), n.gp)
    )
    # dimnames(outa)[[2]] <- state.name
    # dimnames(outa)[[3]] <- names.gp
    # Return result
    outa
  }
  # Combine results into a 4-dimensional array
  for (a in 1:nrow(calibration_results_multiple$outa)) { #nrow(calibration_results_multiple$outa)
    outa_list[a, , , ] <- outa_results[[a]]
  }
  # Stop parallel processing
  parallel::stopCluster(cl)


# # Batch settings
# batch_size <- 10
# n_runs <- nrow(calibration_results_multiple$outa)
# # Run simulations in batches
# for (start in seq(1, n_runs, by = batch_size)) {
#   end <- min(start + batch_size - 1, n_runs)
#   message("Processing batch: ", start, " to ", end, " of ", n_runs)
#   outa_results <- foreach(
#     a = start:end,
#     .packages = c("openxlsx"),
#     .export = c("load_calib_result", "euler", "ode_model")
#   ) %dopar% {
#     calib.par <- posterior_samples_combined[a, ]
#     par3 <- load_calib_result(calib.par)
#     # Run the model with new sampled values
#     out_euler <- euler(x, vt, ode_model, par3)[, -1]
#     outa <- array(
#       out_euler[-1, ],
#       dim = c(n, length(state.name), n.gp)
#     )
#     # Return result
#     outa
#   }
#   # Save results into existing 4D array
#   for (i in seq_along(outa_results)) {
#     outa_list[start + i - 1, , , ] <- outa_results[[i]]
#   }
#   # Clear batch results from memory
#   rm(outa_results)
#   gc()
# }
# # Stop parallel processing
# parallel::stopCluster(cl)
# registerDoSEQ()


#browser()
message("Complete  ", Jurisdictions[b])
saveRDS(outa_list, paste0("Capstone/Results/outa_list_",Jurisdictions[b],".rds"))
  
# source("Capstone/Function-Plots.R")
# 
# ################ [Run this] Figure : Incidence &  Rate by races (w,b,h) - Multiple City ###############
# 
# outa        = outa_list = outa_list_LOR #outa_list
# 
# # Incidence index mapping
# inc_inds <- c(
#   White = gp.gn$white,
#   Black = gp.gn$black,
#   Hisp  = gp.gn$hisp
# )
# #browser()	
# # Compute totals
# inc_totals <- lapply(
#   inc_inds,
#   compute_inc_total,
#   outa        = outa_list,
#   end_yr_ind  = end_yr_ind,
#   start_yr_ind = 12
# )
# # Combine 10 W, 10 B, 10 H strata into 1 W, 1B, 1H
# inc_totals <- list(
#   black = Reduce(`+`, inc_totals[grep("^Black", names(inc_totals))]),
#   hisp  = Reduce(`+`, inc_totals[grep("^Hisp",  names(inc_totals))]),
#   white = Reduce(`+`, inc_totals[grep("^White", names(inc_totals))])
# ) #inc_sum <- Reduce(`+`, inc_totals) -> will give the same value for calculate from sources & races (& risks)
# inc_all = inc_totals$white +	inc_totals$black +	inc_totals$hisp
# 
# inc_array <- abind::abind(inc_totals, along = 3)
# #browser()
# g_inc <- plot_median_quantile(inc_array, dashed_year = 2025, strata_labels = c("Black","Hispanic","White/Other"), y_label = "Number of new infections", legend_title = "Race/Ethnicity",
#                               color_values = c("White/Other" = "#F8766D",	"Black" = "#619CFF","Hispanic" = "#00BA38"	)) + ggtitle(Jurisdictions[b]) #+ ggtitle(Jurisdiction_names[j])
# plots_inc[[b]] <- g_inc
# 
# #Population sums
# pop_sum_white   <- apply(	outa[ , end_yr_ind, 1:16, gp.gn$white],	c(1,2),	sum) # Per Xiao, denominator for inc is All pop
# pop_sum_black   <- apply(	outa[ , end_yr_ind, 1:16, gp.gn$black],	c(1,2),	sum)
# pop_sum_hisp    <- apply(	outa[ , end_yr_ind, 1:16, gp.gn$hisp ],	c(1,2),	sum)
# pop_sum_all     <- apply(	outa[ , end_yr_ind, 1:16,  ],	c(1,2),	sum)
# 
# 
# ##IRs
# IR_sum_white        <- inc_totals$white        / pop_sum_white      * 100000
# IR_sum_black        <- inc_totals$black        / pop_sum_black      * 100000
# IR_sum_hisp         <- inc_totals$hisp         / pop_sum_hisp       * 100000
# IR_sum_all          <- inc_all                 / pop_sum_all        * 100000
# 
# IR_array <- abind::abind(IR_sum_black,IR_sum_hisp,IR_sum_white, along = 3)
# 
# g_ir <- plot_median_quantile(IR_array,skip_time = 0,y_limit = 150 ,dashed_year = 2025 ,strata_labels = c("Black","Hispanic","White/Other"), y_label = "Rate of new HIV incidence per 100,000", legend_title = "Race/Ethnicity",
#                              color_values = c("White/Other" = "#F8766D",	"Black" = "#619CFF","Hispanic" = "#00BA38"	)) + ggtitle(Jurisdictions[b]) #+ ggtitle(Jurisdiction_names[j])
# 
# plots_ir[[b]] <- g_ir
# }
# for (b in seq_along(plots_inc)) {
#   ggsave(
#     filename = paste0(
#       "Capstone/Plots/Individual/nInc_separate_race_",
#       Jurisdictions[b],
#       ".jpg"
#     ),
#     plot = plots_inc[[b]],
#     width = 5,
#     height = 4,
#     dpi = 300
#   )
# }
# for (b in seq_along(plots_ir)) {
#   ggsave(
#     filename = paste0(
#       "Capstone/Plots/Individual/IR_separate_race_",
#       Jurisdictions[b],
#       ".jpg"
#     ),
#     plot = plots_ir[[b]],
#     width = 5,
#     height = 4,
#     dpi = 300
#   )
}
