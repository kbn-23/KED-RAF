resiliece_assessment <- function(comm, Nk, op,
                                 spar = 0.6,
                                 n_fine = 5000,
                                 prefer_lower_barrier = TRUE) {
  comm.weight <- comm/Nk
  avg_open <- comm.weight %*% op
  
  logit <- function(x) log(x/(1-x))
  inv_logit <- function(y) 1/(1+exp(-y))
  clamp01 <- function(x, eps=1e-12) pmin(pmax(x, eps), 1-eps)
  
  eps = 1e-12
  y_pad = 1
  x1 <- clamp01(avg_open, eps)
  y <- logit(x1)
  # define common grid in y; here based on data range (+ pad)
  y_from <- min(y) - y_pad
  y_to   <- max(y) + y_pad
  dy <- density(y, bw = "SJ", kernel="gaussian", n=n_fine, from=y_from, to=y_to)
  # transform grid back to x
  xg <- inv_logit(dy$x)
  # pdf transform: pX(x) = pY(logit(x)) * |d/dx logit(x)| = pY(y) * 1/(x(1-x))
  px <- dy$y / (xg * (1 - xg))
  # normalize numerically to integrate to ~1 in x (optional but helps numeric stability)
  # integrate via trapezoid
  trapz <- function(x, y) sum((x[-1]-x[-length(x)]) * (y[-1] + y[-length(y)]) / 2)
  Z <- trapz(xg, px)
  if (is.finite(Z) && Z > 0) px <- px / Z
  
  xbar <- as.vector(avg_open)
  Ez2 <- as.vector(comm.weight %*% (op^2))
  sig2 <- median(pmax(Ez2 - xbar^2, 0)/Nk, na.rm = FALSE)
  
  eps <- 1e-300
  U <- -(sig2/2) * log(pmax(px, eps))
  Ug <- as.numeric(U)
  
  # smooth spline for stable extrema + 2nd derivative
  fitU <- smooth.spline(xg, Ug, spar = spar)
  
  xf <- seq(min(xg), max(xg), length.out = n_fine)
  Uf <- as.numeric(predict(fitU, xf)$y)
  d1 <- as.numeric(predict(fitU, xf, deriv = 1)$y)
  
  # find local maxima/minima via sign-change of first derivative
  sgn <- sign(d1)
  sgn[sgn == 0] <- NA
  
  imax <- which(sgn[-1] < 0 & sgn[-length(sgn)] > 0) + 0  # + -> - : max
  imin <- which(sgn[-1] > 0 & sgn[-length(sgn)] < 0) + 0  # - -> + : min
  
  # If no local minima found, fall back to global min on grid
  if (length(imin) == 0) {
    i0 <- which.min(Uf)
    x0 <- xf[i0]; U0 <- Uf[i0]
    depth <- max(Uf) - U0
    absorption_total <- NA_real_
    recovery <- abs(as.numeric(predict(fitU, x0, deriv = 2)$y))
    
    return(list(
      x_min = x0, U_min = U0,
      depth = depth,
      absorption_left = NA_real_,
      absorption_right = NA_real_,
      absorption_total = absorption_total,
      recovery = recovery,
      used_fallback_global_max = TRUE,
      note = "No local minima detected; used global maximum for depth."
    ))
  }
  
  x_min <- xf[imin]; U_min <- Uf[imin]
  
  # Evaluate each well (each local minimum): compute depth using nearest local maxima if possible,
  # otherwise fallback to global max. Then choose the DEEPEST well.
  global_max <- max(Uf)
  global_max_x <- xf[which.max(Uf)]
  
  well_stats <- lapply(seq_along(imin), function(k) {
    x0 <- x_min[k]
    U0 <- U_min[k]
    
    left_max  <- which(xf[imax] < x0)
    right_max <- which(xf[imax] > x0)
    
    fallback <- FALSE
    xl <- xr <- Ul <- Ur <- xb <- Ub <- NA_real_
    
    if (length(left_max) > 0 && length(right_max) > 0) {
      # nearest maxima on each side
      il <- left_max[which.max(xf[imax][left_max])]
      ir <- right_max[which.min(xf[imax][right_max])]
      
      xl <- xf[imax][il]; Ul <- Uf[imax][il]
      xr <- xf[imax][ir]; Ur <- Uf[imax][ir]
      
      # barrier height for depth:
      # choose lower barrier (easier escape) by default; optionally choose higher barrier
      if (prefer_lower_barrier) {
        if (Ul <= Ur) { xb <- xl; Ub <- Ul } else { xb <- xr; Ub <- Ur }
      } else {
        if (Ul >= Ur) { xb <- xl; Ub <- Ul } else { xb <- xr; Ub <- Ur }
      }
    } else {
      # fallback: use global max for depth
      fallback <- TRUE
      xb <- global_max_x
      Ub <- global_max
    }
    
    depth <- Ub - U0
    
    # "disturbance absorption": mean of absolute distances to left/right nearest maxima.
    # If one side missing, return NA (you asked for mean of both sides).
    # boundary x values of the evaluation grid
    x_left_boundary  <- min(xf)
    x_right_boundary <- max(xf)
    
    # if local max missing on a side, use boundary as absorption boundary
    xl_abs <- if (!is.na(xl)) xl else x_left_boundary
    xr_abs <- if (!is.na(xr)) xr else x_right_boundary
    
    absorption_left  <- abs(x0 - xl_abs)
    absorption_right <- abs(xr_abs - x0)
    absorption_total  <- absorption_left + absorption_right
    
    recovery <- abs(as.numeric(predict(fitU, x0, deriv = 2)$y))
    
    list(
      x_min = x0, U_min = U0,
      x_left_max = xl, U_left_max = Ul,
      x_right_max = xr, U_right_max = Ur,
      x_barrier = xb, U_barrier = Ub,
      depth = depth,
      absorption_left = absorption_left,
      absorption_right = absorption_right,
      absorption_total = absorption_total,
      recovery = recovery,
      used_fallback_global_max = fallback
    )
  })
  
  # choose deepest well (max depth); if tie, choose lower U_min (deeper bottom)
  depths <- vapply(well_stats, `[[`, numeric(1), "depth")
  idx <- which(depths == max(depths))
  if (length(idx) > 1) {
    umins <- vapply(well_stats[idx], `[[`, numeric(1), "U_min")
    idx <- idx[which.min(umins)]
  } else {
    idx <- idx[1]
  }
  
  out <- well_stats[[idx]]
  out$note <- if (out$used_fallback_global_max) {
    "Selected deepest well; depth used global maximum because one side lacked a local maximum."
  } else {
    "Selected deepest well; depth used nearest local maxima on both sides."
  }
  
  # attach objects useful for debugging/plotting
  out$xf <- xf
  out$Uf <- Uf
  out$imax_x <- xf[imax]
  out$imax_U <- Uf[imax]
  out$imin_x <- x_min
  out$imin_U <- U_min
  out$fitU <- fitU
  
  out
}



drift.ZSM.sloan <- function(op, Nk, spnumi=100, meta.ab, sample_num = 1000,
                            m1=0.5, m2=0.01, sig2.W=4){
  disp.sloan<-function(n,Nk,m1,m2=NULL,pi1,pi2=NULL,spnumi)
  {
    if(is.null(m2))
    {
      yis=sapply(1:length(pi1),function(i){rgamma(n,Nk*m1*pi1[i])})
    }else{
      yis=sapply(1:length(pi1),function(i){rgamma(n,Nk*(m1*pi1[i]+m2*pi2[i]))})
    }
    yis=matrix(yis,nr=n,nc=length(pi1))
    xis=yis/rowSums(yis)
    t(sapply(1:nrow(xis),
             function(i)
             {
               outi=rep(0,ncol(xis))
               idi=sample(1:ncol(xis),spnumi,replace = FALSE,prob = xis[i,])
               outi[idi]=1
               rdi=sample(idi,Nk-spnumi,replace = TRUE,prob = xis[i,idi])
               tabi=table(rdi)
               outi[as.numeric(names(tabi))]=outi[as.numeric(names(tabi))]+as.vector(tabi)
               outi
             }))
  }
  
  pi1 = meta.ab/sum(meta.ab)
  pool = disp.sloan(n=1,Nk=Nk,m1=m1,pi1=pi1,spnumi = spnumi)[1,]
  pi2 = pool/sum(pool)
  
  comm = disp.sloan(n = 1000, Nk=Nk, m1=m1, m2=m2, pi1 = pi1, pi2 = pi2, spnumi = spnumi)
  rownames(comm) = paste(rep('sample', sample_num), c(1:sample_num))
  colnames(comm) = names(op)
  
  return(comm)
}



dispersal.ZSM.sloan<-function(op, Nk, spnumi=100, meta.ab, sample_num = 1000,
                              m1=0.01, m2=0.99, fix.rich=TRUE){
  disp.sloan<-function(n,Nk,m1,m2=NULL,pi1,pi2=NULL,spnumi,fix.rich=TRUE)
  {
    if(is.null(m2))
    {
      yis=sapply(1:length(pi1),function(i){rgamma(n,Nk*m1*pi1[i])})
    }else{
      yis=sapply(1:length(pi1),function(i){rgamma(n,Nk*(m1*pi1[i]+m2*pi2[i]))})
    }
    yis=matrix(yis,nr=n,nc=length(pi1))
    xis=yis/rowSums(yis)
    t(sapply(1:nrow(xis),
             function(i)
             {
               outi=rep(0,ncol(xis))
               if(fix.rich)
               {
                 idi=sample(1:ncol(xis),spnumi,replace = FALSE,prob = xis[i,])
                 outi[idi]=1
                 rdi=sample(idi,Nk-spnumi,replace = TRUE,prob = xis[i,idi])
               }else{
                 rdi=sample(1:ncol(xis),Nk,replace = TRUE, prob = xis[i,])
               }
               tabi=table(rdi)
               outi[as.numeric(names(tabi))]=outi[as.numeric(names(tabi))]+as.vector(tabi)
               outi
             }))
  }
  
  pi1=meta.ab/sum(meta.ab)
  pool=disp.sloan(n=1,Nk=Nk,m1=m1,pi1=pi1,spnumi = spnumi,fix.rich=fix.rich)[1,]
  pi2=pool/sum(pool)
  
  comm=matrix(0, nr=sample_num, nc=length(op))
  comm[1,]=pool
  comm[2:sample_num,]=disp.sloan(n=sample_num-1, Nk=Nk, m1=m1, m2=m2,
                                 pi1=pi1, pi2=pi2, spnumi=spnumi,fix.rich=fix.rich)
  rownames(comm) = paste(rep('sample', sample_num), c(1:sample_num))
  colnames(comm) = names(op)
  
  return(comm)
}



select<-function(op,Nk,spnumi,sample_num = 1000,tool.code.wd,enf=0.95,sig2=0.015)
{
  fit=exp(-((op-enf)^2)/(2*sig2))
  com.rand<-function(sampn,spnumi,Nk,fits)
  {
    t(sapply(1:sampn,
             function(i)
             {
               out=rep(0,length(fits))
               idi=sample(1:length(fits),spnumi,replace = FALSE,prob = fits)
               out[idi]=1
               randi=sample(idi,Nk-spnumi,replace=TRUE,prob=fits[idi])
               tabi=table(randi)
               out[as.numeric(names(tabi))]=out[as.numeric(names(tabi))]+as.vector(tabi)
               out
             }))
  }
  
  comm=com.rand(sampn=sample_num,spnumi = spnumi,Nk=Nk,fits=fit)
  rownames(comm)=paste(rep('sample', sample_num), c(1:sample_num))
  colnames(comm)=names(op)

  comm
}



select.enhance<-function(op,Nk,spnumi=100,sample_num = 1000,
                         enf=0.95,sig2=0.015,disp.a=0.05,disp.h=0.2)
{
  fit=exp(-((op-enf)^2)/(2*sig2))
  
  com.rand<-function(sampn,spnumi,Nk,fits)
  {
    t(sapply(1:sampn,
             function(i)
             {
               out=rep(0,length(fits))
               idi=sample(1:length(fits),spnumi,replace = FALSE,prob = fits)
               out[idi]=1
               randi=sample(idi,Nk-spnumi,replace=TRUE,prob=fits[idi])
               tabi=table(randi)
               out[as.numeric(names(tabi))]=out[as.numeric(names(tabi))]+as.vector(tabi)
               out
             }))
  }
  pool=com.rand(sampn=1,spnumi=spnumi,Nk=Nk,fits=fit)
  fit.adj=fit+disp.a*(pool[1,]^disp.h)
  
  comm=com.rand(sampn=sample_num,spnumi = spnumi,Nk=Nk,fits=fit.adj)
  rownames(comm)=paste(rep('sample', sample_num), c(1:sample_num))
  colnames(comm)=names(op)
  
  comm
}


compet<-function(op,Nk,sample_num = 1000,tool.code.wd,enf=0.95,sig2=0.015,topn=100,minder=0.3){
  bsop<-function(opi,fsp,dopi)
  {
    which.maxn<-function(v)
    {
      out=which(v==max(v))
      if(length(out)>1){out=sample(out,1)}
      out
    }
    fsp2=rownames(dopi)[which.maxn(dopi[,fsp])]
    outsp=c(fsp,fsp2)
    absp=0.5^(seq(from=0,to=length(outsp)-1))
    rmsp=names(opi)[which(!(names(opi) %in% outsp))]
    while(length(rmsp)>0)
    {
      dopim=dopi[outsp,rmsp,drop=FALSE]
      outsp=c(outsp,rmsp[which.maxn(colSums((dopim^2)*absp))])
      absp=0.5^(seq(from=0,to=length(outsp)-1))
      rmsp=names(opi)[which(!(names(opi) %in% outsp))]
    }
    names(absp)=outsp
    absp[match(names(opi),outsp)]
  }
  topi<-function(fit,...)
  {
    outi=sort(fit,decreasing = TRUE)[1:topn]
    outi[which(outi>=(outi[1]-minder))]
  }
  
  fit=exp(-((op-enf)^2)/(2*sig2))
  top=topi(fit)
  fit.fspi=sample(top,size=sample_num,replace = TRUE)
  fspis=names(fit.fspi)
  fspi.lev=unique(fspis)
  
  dopi=as.matrix(dist(op))
  abim=sapply(fspi.lev,bsop,opi = op,dopi = dopi)
  abi=(t(abim[,match(fspis,fspi.lev)]))*fit.fspi
  rownames(abi)=paste(rep('sample', sample_num), c(1:sample_num))

  source(paste0(tool.code.wd,"/int.round.r"))
  comm=t(sapply(1:nrow(abi),function(i){int.round(abi[i,],sum.exp = Nk)}))
  rownames(comm)=paste(rep('sample', sample_num), c(1:sample_num))
  comm
}



comp.enhance<-function(op,Nk,sample_num = 1000,spnumi = 100,topn=100,minder=0.3,
                       enf=0.95,sig2=0.015,disp.a=0.05,disp.h=0.25)
{
  pool=compet(op=op,Nk=Nk,sample_num = 1,
              tool.code.wd,enf=enf,sig2=sig2,topn=topn,minder=minder)
  fit=exp(-((op-enf)^2)/(2*sig2))
  fit.adj=fit+disp.a*(pool[1,]^disp.h)
  op.adj=sqrt(2*sig2*log(fit.adj))+enf
  
  comm=compet(op=op.adj,Nk=Nk,sample_num = sample_num,
              tool.code.wd,enf=enf,sig2=sig2,topn=topn,minder=minder)
  rownames(comm)=paste(rep('sample', sample_num), c(1:sample_num))
  colnames(comm)=names(op)
  
  comm
}



disp_drift.sim <- function(a.disp, a.drift, sel, enf = 0.95, ...){
  if (sel == 'rand'){
    id.disp=sample(1:length(op),length(op)*a.disp)
    meta.disp=MZSM.meta[id.disp]
    meta.drift=MZSM.meta[-id.disp]
    op.disp=op[id.disp]
    op.drift=op[-id.disp]
  }else if (sel == 'dir'){
    op_en <- abs(op - enf)
    id.disp=order(op_en)[seq_len(length(op)*a.disp)]
    meta.disp=MZSM.meta[id.disp]
    meta.drift=MZSM.meta[-id.disp]
    op.disp=op[id.disp]
    op.drift=op[-id.disp]
  }
  
  Nk.disp=Nk*a.disp
  Nk.drift=Nk*a.drift
  spnumi.disp=spnumi*a.disp
  spnumi.drift=spnumi*a.drift
  
  m1=0.01
  m2=0.99
  comm.disp=dispersal.ZSM.sloan(op=op.disp,Nk=Nk.disp,spnumi=spnumi.disp, meta.ab=meta.disp,
                                sample_num=sample_num, m1=m1, m2=m2, fix.rich = TRUE)
  
  comm.drift=drift.ZSM.sloan(op=op.drift, Nk=Nk.drift, spnumi=spnumi.drift, meta.ab=meta.drift,
                             sample_num=sample_num, m1=0.5, m2=0.01)
  
  comm=cbind(comm.disp,comm.drift)
  comm <- comm[, names(op), drop = FALSE]
}



sel_drift.sim <- function(a.sel, a.drift, sel, enf = 0.95, ...){
  id.drift=sample(1:length(op),length(op)*a.drift)
  meta.sel=MZSM.meta[-id.drift]
  meta.drift=MZSM.meta[id.drift]
  op.sel=op[-id.drift]
  op.drift=op[id.drift]
  
  Nk.sel=Nk*a.sel
  Nk.drift=Nk*a.drift
  spnumi.drift=spnumi*a.drift
  spnumi.sel=spnumi*a.sel
  
  if (sel == 'sel'){
    comm.sel=select(op=op.sel,Nk=Nk.sel,spnumi=spnumi.sel,sample_num = 1000,tool.code.wd,enf=enf,sig2=sig2)
  }else if (sel == 'comp'){
    comm.sel=compet(op=op.sel,Nk=Nk.sel,sample_num = 1000,
                    tool.code.wd,enf=enf,sig2=sig2,topn=topn,minder=minder)
  }else if (sel == 'enh'){
    comm.sel=comp.enhance(op=op.sel,Nk=Nk.sel,sample_num = 1000,spnumi = spnumi.sel,topn=topn,minder=minder,
                          enf=enf,sig2=sig2,disp.a=disp.a,disp.h=disp.h)
  }
  
  comm.drift=drift.ZSM.sloan(op=op.drift, Nk=Nk.drift, spnumi=spnumi.drift, meta.ab=meta.drift,
                             sample_num=sample_num, m1=0.5, m2=0.01)
  
  comm=cbind(comm.sel,comm.drift)
  comm <- comm[, names(op), drop = FALSE]
}



