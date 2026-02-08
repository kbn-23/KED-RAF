rm(list=ls())

###########################
# 0 # file/folder paths and package loading
# the folder saving the input and output files
input.wd="C:/Users/28292/Desktop/韧性影响验证/input" 
output.wd="C:/Users/28292/Desktop/韧性影响验证/output"
# the folder save simulation functions
code.wd="C:/Users/28292/Desktop/韧性影响验证/scripts" 
# the folder saving tools.r
tool.code.wd="C:/Users/28292/Desktop/韧性影响验证/Tools" 

source(paste0(tool.code.wd,"/tools.r"))
source(paste0(tool.code.wd,"/simulation_algorithm.r"))
library(ape)
library(phytools)
library(vegan)
library(iCAMP)
library(sads)
wd=iwd(output.wd)
set.seed(1)

Nk=20000
J=Nk*1000
theta=5000
spnumi=100
m1=0.5
m2=0.01
sample_num = 1000

######################
# Load species pool
load(paste0(output.wd,"/simulation_pool.rda"))
op = opens$openv

if(file.exists(paste0("MZSM.meta.J", J/1000/1000, "M.theta", theta, ".rda")))
{
  MZSM.meta=lazyopen(paste0("MZSM.meta.J",J/1000/1000,"M.theta", theta, ".rda"))
}else{
  MZSM.meta=sads::rmzsm(n=length(op), J=Nk*1000, theta=theta)
  save(MZSM.meta,file=paste0("MZSM.meta.J", J/1000/1000, "M.theta", theta, ".rda"))
}

comm = drift.ZSM.sloan(op, Nk, spnumi=spnumi, meta.ab=MZSM.meta, sample_num = sample_num, m1=m1, m2=m2)
baseline_index <- resiliece_assessment(comm, Nk, op,
                                       spar = 0.6,
                                       n_fine = 5000,
                                       prefer_lower_barrier = TRUE)
baseline <- list(baseline_model = comm, baseline_index = baseline_index)
save(
  baseline, 
  file=paste0(output.wd, "/baseline.rda")
  )

