rm(list=ls())

###########################
# 0 # file/folder paths and package loading
# the folder saving the input and output files
input.wd="C:/Users/孔博宁/Desktop/韧性影响验证/input" 
output.wd="C:/Users/孔博宁/Desktop/韧性影响验证/output"
# the folder save simulation functions
code.wd="C:/Users/孔博宁/Desktop/韧性影响验证/scripts" 
# the folder saving tools.r
tool.code.wd="C:/Users/孔博宁/Desktop/韧性影响验证/Tools" 

source(paste0(tool.code.wd,"/tools.r"))
source(paste0(tool.code.wd,"/simulation_algorithm.r"))
library(ape)
library(phytools)
library(vegan)
library(iCAMP)
library(sads)
library(future.apply)
library(openxlsx)
wd=iwd(output.wd)

Nk=20000
J=Nk*1000
theta=5000
spnumi=100
enf=0.95
sig2=0.015
topn=100
minder=0.3
sample_num = 1000

######################
# Load species pool
load(paste0(output.wd,"/baseline.rda"))
load(paste0(output.wd,"/simulation_pool.rda"))
op = opens$openv

if(file.exists(paste0("MZSM.meta.J", J/1000/1000, "M.theta", theta, ".rda")))
{
  MZSM.meta=lazyopen(paste0("MZSM.meta.J",J/1000/1000,"M.theta", theta, ".rda"))
}else{
  MZSM.meta=sads::rmzsm(n=length(op), J=Nk*1000, theta=theta)
  save(MZSM.meta,file=paste0("MZSM.meta.J", J/1000/1000, "M.theta", theta, ".rda"))
}

comm.sel <- select(op,Nk,spnumi,sample_num = 1000,tool.code.wd,enf=enf,sig2=sig2)
sel_index <- resiliece_assessment(comm.sel, Nk, op,
                                   spar = 0.6,
                                   n_fine = 5000,
                                   prefer_lower_barrier = TRUE)

comm.comp <- compet(op,Nk,sample_num = 1000,tool.code.wd,enf=0.95,sig2=0.015,topn=3,minder=0.3)
sel_index <- resiliece_assessment(comm.comp, Nk, op,
                                  spar = 0.6,
                                  n_fine = 5000,
                                  prefer_lower_barrier = TRUE)

workers <- max(1, parallel::detectCores() - 1)
plan(multisession, workers = workers)

merge_indexes = list()

for (i in 1:19){
  print(i)
  a.sel = 0.05*i
  a.drift = 1 - a.sel
  
  set.seed(123)
  
  res_list <- future_lapply(
    X = 1:1000,
    FUN = function(k) {
      comm <- sel_drift.sim(a.sel, a.drift, sel = "sel", enf = 0.95)
      merge_index <- resiliece_assessment(
        comm, Nk, op,
        spar = 0.6,
        n_fine = 5000,
        prefer_lower_barrier = TRUE
      )
      list(
        depth    = merge_index$depth,
        absorb   = merge_index$absorption_total,
        recovery = merge_index$recovery
      )
    },
    future.seed = TRUE
  )
  
  index_list <- data.frame(
    depth    = vapply(res_list, `[[`, numeric(1), "depth"),
    absorb   = vapply(res_list, `[[`, numeric(1), "absorb"),
    recovery = vapply(res_list, `[[`, numeric(1), "recovery")
  )
  
  index_stat <- list(
    index_list  = index_list,
    avg_depth   = mean(index_list$depth,    na.rm = TRUE),
    sd_depth    = sd(index_list$depth,      na.rm = TRUE),
    avg_absorb  = mean(index_list$absorb,   na.rm = TRUE),
    sd_absorb   = sd(index_list$absorb,     na.rm = TRUE),
    avg_recovery= mean(index_list$recovery, na.rm = TRUE),
    sd_recovery = sd(index_list$recovery,   na.rm = TRUE)
  )
  
  merge_indexes[[i]] <- index_stat
}

plan(sequential)
save(merge_indexes,file="sel_indexes_record.rda")

depth_dataspot <- absorb_dataspot <- recovery_dataspot <- data.frame(matrix(0, 1000, 19))
colnames(depth_dataspot) <- colnames(absorb_dataspot) <- colnames(recovery_dataspot) <- 
  paste(rep('sel_'), as.character(c(1:19)*0.05), sep  = '')
for (i in 1:19){
  depth_dataspot[, i] <- merge_indexes[[i]]$index_list$depth
  absorb_dataspot[, i] <- merge_indexes[[i]]$index_list$absorb
  recovery_dataspot[, i] <- merge_indexes[[i]]$index_list$recovery
}

depth = data.frame(
  sel_prop = c(1:19)*0.05,
  avg_depths = vapply(merge_indexes, `[[`, numeric(1), "avg_depth"),
  sd_depths = vapply(merge_indexes, `[[`, numeric(1), "sd_depth")
)
absorb = data.frame(
  sel_prop = c(1:19)*0.05,
  avg_absorb = vapply(merge_indexes, `[[`, numeric(1), "avg_absorb"),
  sd_absorb = vapply(merge_indexes, `[[`, numeric(1), "sd_absorb")
)
recovery = data.frame(
  sel_prop = c(1:19)*0.05,
  avg_recovery = vapply(merge_indexes, `[[`, numeric(1), "avg_recovery"),
  sd_recovery = vapply(merge_indexes, `[[`, numeric(1), "sd_recovery")
)

sel_data <- list()
sel_data[[1]] <- depth_dataspot
sel_data[[2]] <- depth
sel_data[[3]] <- absorb_dataspot
sel_data[[4]] <- absorb
sel_data[[5]] <- recovery_dataspot
sel_data[[6]] <- recovery
names(sel_data) <- c('depth_spot', 'depth_curve',
                      'absorb_spot', 'absorb_curve',
                      'recovery_spot', 'recovery_curve')
write.xlsx(sel_data, 'sel_impact.xlsx')


workers <- max(1, parallel::detectCores() - 1)
plan(multisession, workers = workers)

merge_indexes = list()

for (i in 1:19){
  print(i)
  a.sel = 0.05*i
  a.drift = 1 - a.sel
  
  set.seed(123)
  
  res_list <- future_lapply(
    X = 1:1000,
    FUN = function(k) {
      comm <- sel_drift.sim(a.sel, a.drift, sel = "comp", enf = 0.95)
      merge_index <- resiliece_assessment(
        comm, Nk, op,
        spar = 0.6,
        n_fine = 5000,
        prefer_lower_barrier = TRUE
      )
      list(
        depth    = merge_index$depth,
        absorb   = merge_index$absorption_total,
        recovery = merge_index$recovery
      )
    },
    future.seed = TRUE
  )
  
  index_list <- data.frame(
    depth    = vapply(res_list, `[[`, numeric(1), "depth"),
    absorb   = vapply(res_list, `[[`, numeric(1), "absorb"),
    recovery = vapply(res_list, `[[`, numeric(1), "recovery")
  )
  
  index_stat <- list(
    index_list  = index_list,
    avg_depth   = mean(index_list$depth,    na.rm = TRUE),
    sd_depth    = sd(index_list$depth,      na.rm = TRUE),
    avg_absorb  = mean(index_list$absorb,   na.rm = TRUE),
    sd_absorb   = sd(index_list$absorb,     na.rm = TRUE),
    avg_recovery= mean(index_list$recovery, na.rm = TRUE),
    sd_recovery = sd(index_list$recovery,   na.rm = TRUE)
  )
  
  merge_indexes[[i]] <- index_stat
}

plan(sequential)
save(merge_indexes,file="comp_indexes_record.rda")

depth_dataspot <- absorb_dataspot <- recovery_dataspot <- data.frame(matrix(0, 1000, 19))
colnames(depth_dataspot) <- colnames(absorb_dataspot) <- colnames(recovery_dataspot) <- 
  paste(rep('sel_'), as.character(c(1:19)*0.05), sep  = '')
for (i in 1:19){
  depth_dataspot[, i] <- merge_indexes[[i]]$index_list$depth
  absorb_dataspot[, i] <- merge_indexes[[i]]$index_list$absorb
  recovery_dataspot[, i] <- merge_indexes[[i]]$index_list$recovery
}

depth = data.frame(
  sel_prop = c(1:19)*0.05,
  avg_depths = vapply(merge_indexes, `[[`, numeric(1), "avg_depth"),
  sd_depths = vapply(merge_indexes, `[[`, numeric(1), "sd_depth")
)
absorb = data.frame(
  sel_prop = c(1:19)*0.05,
  avg_absorb = vapply(merge_indexes, `[[`, numeric(1), "avg_absorb"),
  sd_absorb = vapply(merge_indexes, `[[`, numeric(1), "sd_absorb")
)
recovery = data.frame(
  sel_prop = c(1:19)*0.05,
  avg_recovery = vapply(merge_indexes, `[[`, numeric(1), "avg_recovery"),
  sd_recovery = vapply(merge_indexes, `[[`, numeric(1), "sd_recovery")
)

sel_data <- list()
sel_data[[1]] <- depth_dataspot
sel_data[[2]] <- depth
sel_data[[3]] <- absorb_dataspot
sel_data[[4]] <- absorb
sel_data[[5]] <- recovery_dataspot
sel_data[[6]] <- recovery
names(sel_data) <- c('depth_spot', 'depth_curve',
                     'absorb_spot', 'absorb_curve',
                     'recovery_spot', 'recovery_curve')
write.xlsx(sel_data, 'comp_impact.xlsx')