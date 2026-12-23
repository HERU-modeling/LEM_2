rm(list = ls())
source("Capstone/Function-Plots.R")
Jurisdictions <- c("MAR","LOR")
CITY <- "MAR"
# all.cities
source("ModelCoreModules/Parameter_input/LoadBaselineWorkspace.R")
# #  Load vparameters
source("ModelCoreModules/Parameter_input/Par_targets.R") #Update Target as needed - Part of par_pop.R
source("ModelCoreModules/Parameter_input/Module-Data.input.R")

plots_inc <- vector("list", length(Jurisdictions))
plots_ir  <- vector("list", length(Jurisdictions))

table <- matrix(NA, nrow = length(Jurisdictions), ncol = 15)
colnames(table) <- c("Median_2017_num","Median_2025_num", "Median_2045_num",
                     "Median_2017_r","Median_2025_r","Median_2045_r",
                     "Median_2017_r_W","Median_2025_r_W","Median_2045_r_W",
                     "Median_2017_r_B","Median_2025_r_B","Median_2045_r_B",
                     "Median_2017_r_H","Median_2025_r_H","Median_2045_r_H")
#rownames(table) <- Jurisdiction_names
years_idx <- c(
  "2017 Estimates" = 1,
  "2025 Estimates" = 9,
  "2045 Estimates" = 29)

for (b in seq_along(Jurisdictions)) {
  
  CITY = Jurisdictions[b]
  paste("Model run for", CITY)
################ [Run this] Figure : Incidence &  Rate by races (w,b,h) - Multiple City ###############
#   x1 <-  readRDS("Capstone/Results/outa_list_MAR_1_100.rds")
#   x2 <-  readRDS("Capstone/Results/outa_list_MAR_101_200.rds")
#   x3 <-  readRDS("Capstone/Results/outa_list_MAR_1101_1200.rds")
#   library(abind)
# outa   = outa_list <- abind(x1, x2, x3, along = 1)  
  
# outa <- outa_list <- readRDS(paste0("Capstone/Results/outa_list_", CITY, ".rds"))
outa <- outa_list <- readRDS(paste0("Capstone/Results/outa_list_", CITY, "_SQ.rds"))
  
# Incidence index mapping
inc_inds <- c(
  White = gp.gn$white,
  Black = gp.gn$black,
  Hisp  = gp.gn$hisp
)
#browser()
# Compute totals
inc_totals <- lapply(
  inc_inds,
  compute_inc_total,
  outa        = outa_list,
  end_yr_ind  = end_yr_ind,
  start_yr_ind = 12
)
# Combine 10 W, 10 B, 10 H strata into 1 W, 1B, 1H
inc_totals <- list(
  black = Reduce(`+`, inc_totals[grep("^Black", names(inc_totals))]),
  hisp  = Reduce(`+`, inc_totals[grep("^Hisp",  names(inc_totals))]),
  white = Reduce(`+`, inc_totals[grep("^White", names(inc_totals))])
) #inc_sum <- Reduce(`+`, inc_totals) -> will give the same value for calculate from sources & races (& risks)
inc_all = inc_totals$white +	inc_totals$black +	inc_totals$hisp

inc_array <- abind::abind(inc_totals, along = 3)
#browser()
g_inc <- plot_median_quantile(inc_array, dashed_year = 2025, strata_labels = c("Black","Hispanic","White/Other"), y_label = "Number of new infections", legend_title = "Race/Ethnicity",
                              color_values = c("White/Other" = "#F8766D",	"Black" = "#619CFF","Hispanic" = "#00BA38"	)) + ggtitle(Jurisdictions[b]) #+ ggtitle(Jurisdiction_names[j])
plots_inc[[b]] <- g_inc

#Population sums
pop_sum_white   <- apply(	outa[ , end_yr_ind, 1:16, gp.gn$white],	c(1,2),	sum) # Per Xiao, denominator for inc is All pop
pop_sum_black   <- apply(	outa[ , end_yr_ind, 1:16, gp.gn$black],	c(1,2),	sum)
pop_sum_hisp    <- apply(	outa[ , end_yr_ind, 1:16, gp.gn$hisp ],	c(1,2),	sum)
pop_sum_all     <- apply(	outa[ , end_yr_ind, 1:16,  ],	c(1,2),	sum)


##IRs
IR_sum_white        <- inc_totals$white        / pop_sum_white      * 100000
IR_sum_black        <- inc_totals$black        / pop_sum_black      * 100000
IR_sum_hisp         <- inc_totals$hisp         / pop_sum_hisp       * 100000
IR_sum_all          <- inc_all                 / pop_sum_all        * 100000

IR_array <- abind::abind(IR_sum_black,IR_sum_hisp,IR_sum_white, along = 3)

g_ir <- plot_median_quantile(IR_array,skip_time = 0,y_limit = 150 ,dashed_year = 2025 ,strata_labels = c("Black","Hispanic","White/Other"), y_label = "Rate of new HIV incidence per 100,000", legend_title = "Race/Ethnicity",
                             color_values = c("White/Other" = "#F8766D",	"Black" = "#619CFF","Hispanic" = "#00BA38"	)) + ggtitle(Jurisdictions[b]) #+ ggtitle(Jurisdiction_names[j])

plots_ir[[b]] <- g_ir

## Diagnostic Table
table[b,c(1:3)] <- apply( inc_all[,years_idx],2, median)
table[b,c(4:6)] <- apply( IR_sum_all[,years_idx],2, median)
table[b,c(7:9)]  <- apply(IR_sum_white[,years_idx],2, median)
table[b,c(10:12)]  <- apply(IR_sum_black[,years_idx],2, median)
table[b,c(13:15)] <- apply( IR_sum_hisp[,years_idx],2, median)
}
for (b in seq_along(plots_inc)) {
  ggsave(
    filename = paste0(
      "Capstone/Plots/Individual/nInc_separate_race_",
      Jurisdictions[b],
      ".jpg"
    ),
    plot = plots_inc[[b]],
    width = 5,
    height = 4,
    dpi = 300
  )
}
for (b in seq_along(plots_ir)) {
  ggsave(
    filename = paste0(
      "Capstone/Plots/Individual/IR_separate_race_",
      Jurisdictions[b],
      ".jpg"
    ),
    plot = plots_ir[[b]],
    width = 5,
    height = 4,
    dpi = 300
  )
}
