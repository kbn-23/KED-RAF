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
source(paste0(tool.code.wd,"/BM.ACDC.r"))
library(ape)
library(phytools)
library(vegan)
library(iCAMP)
library(sads)
wd=iwd(output.wd)
set.seed(1)

###########################################################
# 1 # Treatment for phylogenetic tree
# 1.1 # tree
sp_num = 1000
tree <- pbtree(n = sp_num, scale = 1)
tree$tip.label <- paste0("sp_", seq_len(sp_num))
# tree$tip.label=paste0("OTU",tree$tip.label)
drt=iCAMP::tree.droot(tree,nworker = 4)
# check max distance to root
(drt.max=max(drt$distRoot))
# correct the distance to root, to range within 1.
tree$edge.length=tree$edge.length/drt.max

pd = iCAMP::pdist.big(tree = tree, wd = wd, output = TRUE, nworker = 4)
tree.save=list(tree=tree,pd=pd)
save(tree.save,file=paste0(output.wd, "/tree.pd.rda"))

# 1.2 # OPEN, optimum environment, the key trait calculated by Brownian model
set.seed(1)
BMt=BM.ACDC(tree = tree,mean.trait = 0.5,sig2 = 0.25^2,
            bounds = c(0,1),g=NULL,rand.num = 1,
            nworker = 4,code.wd = code.wd)

enop=BMt$trait
enopv=enop[,1];names(enopv)=rownames(enop)
treen=BMt$tree.new
hist(enop[,1],breaks = 50)
(Kvalue=phytools::phylosig(tree, x=enopv, method="K", test=FALSE, nsim=1000))
opens = list(openv = enopv, K=Kvalue)

save(opens, file=paste0(output.wd,"/simulation_pool.rda"))

# End #