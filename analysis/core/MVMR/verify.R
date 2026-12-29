# Cross-check with R and WSpiller/MVMR. Run from MVMR folder with Rscript verify.R
# Alternatively pass a directory containing the three official R source files.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)>0){
  for(f in c("ivw_mvmr.R","strength_mvmr.R","pleiotropy_mvmr.R")) source(file.path(args[1],f))
}else{library(MVMR)}
m=read.csv('results/summary.csv',fileEncoding='UTF-8-BOM',check.names=FALSE,stringsAsFactors=FALSE)
m=m[m$omit=='none',]
r=list()
for(i in seq_len(nrow(m))){
  a=m[i,]
  d=read.delim(file.path('results',paste0('fit_',a$model,'_',a$outcome,'.tsv')))
  dat=with(d,data.frame(SNP=rsid, betaYG=by, sebetaYG=sy,betaX1=bx,betaX2=bm,sebetaX1=sx,sebetaX2=sm))
  class(dat)=c('mvmr_format','data.frame')
  invisible(capture.output({
    f=suppressWarnings(strength_mvmr(dat,0))
    v=ivw_mvmr(dat)
    q=suppressWarnings(pleiotropy_mvmr(dat,0))
  }))
  u=lm(by~bx+bm-1,weights=1/sy^2,data=d)
  se=sqrt(diag(summary(u)$cov.unscaled))*max(1,summary(u)$sigma)
  z=c(unlist(f),v[,1],se,q$Qstat,q$Qpval,deviance(u))
  target=as.numeric(unlist(a[1,c('F_PDFF','F_BMI','pdff_beta','bmi_beta','pdff_se','bmi_se','QA','QA_p','Q')]))
  delta=max(abs(z-target))
  stopifnot(is.finite(delta),delta<1e-8)
  r[[i]]=data.frame(model=a$model,outcome=a$outcome,F_PDFF=z[1],F_BMI=z[2],PDFF=z[3],BMI=z[4],SE_PDFF=se[1],SE_BMI=se[2],QA=q$Qstat,max_absolute_error=delta)
}
write.csv(do.call(rbind,r),'results/R_verification.csv',row.names=FALSE)
print(max(do.call(rbind,r)$max_absolute_error))
