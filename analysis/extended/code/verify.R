# Cross-check harmonised MVMR matrices using WSpiller/MVMR 0.4.9 and base R.
# Rscript verify.R <fit_file.tsv|fit_directory> <results.csv> [official_R_source_dir|-] [error_cor.csv]
# One row per independent SNP in each fit_*.tsv file. No imputation or dropping missing rows.
# Required: bx,sx,bm,sm,by,sy. Optional: rsid,bs,ss,bt,st (SBP or T2D or both).
# If specified, error_cor.csv must have row/column labels PDFF,BMI,SBP,T2D for included
# exposures and contain correlations of exposure GWAS estimation errors, accounting for
# sample overlap. Biological trait correlations by themselves are not generally sufficient.
# All fits use the same zero error covariance assumption unless a matrix is provided.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<2 || length(args)>4) stop("Usage: Rscript verify.R <fit_file.tsv|fit_directory> <results.csv> [official_R_source_dir|-] [error_cor.csv]")
options(digits=16)
if(length(args)>=3 && args[3]!="-") {
    for(f in c("ivw_mvmr.R","strength_mvmr.R","pleiotropy_mvmr.R")) source(file.path(args[3],f))
} else {
    suppressPackageStartupMessages(library(MVMR))
}
files <- if(dir.exists(args[1])) sort(list.files(args[1], pattern="^fit_.*[.]tsv$", full.names=TRUE)) else args[1]
if(!length(files))stop("No fit_*.tsv files in input directory.")
have_cov <- length(args)==4 && args[4]!="-"
if(have_cov) {
    Corr <- as.matrix(read.csv(args[4],row.names=1,check.names=FALSE,fileEncoding="UTF-8-BOM"))
    storage.mode(Corr) <- "double"
    stopifnot(!anyDuplicated(colnames(Corr)),!anyDuplicated(rownames(Corr)))
} else {
    message("Assuming gencov=0. This does not correct for GWAS sample overlap.")
}
check_file <- function(file) {
    d <- read.delim(file, check.names=FALSE, stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
    if(anyDuplicated(names(d)))stop("Duplicated column names in ",file)
    suffix <- c(PDFF="x",BMI="m",SBP="s",T2D="t")
    bx <- paste0("b",suffix) %in% names(d)
    sx <- paste0("s",suffix) %in% names(d)
    if(any(bx!=sx) || !all(bx[1:2]) || !all(c("by","sy")%in%names(d)))stop("Missing required columns in ",file)
    suffix <- suffix[bx]
    lab <- names(suffix)
    B <- as.matrix(d[paste0("b",suffix)])
    SE <- as.matrix(d[paste0("s",suffix)])
    Y <- d$by; SY <- d$sy
    n <- nrow(B); k <- ncol(B); df <- n-k
    id <- if("rsid"%in%names(d))d$rsid else seq_len(n)
    if(anyNA(id) || anyDuplicated(id) || df<=0 || !all(is.finite(c(B,SE,Y,SY))) || min(SE,SY)<=0 || qr(B)$rank!=k) stop("Invalid SNP rows, standard errors, N, or exposure rank in ",file)
    R <- if(have_cov) Corr[lab,lab,drop=FALSE] else diag(k)
    if(!isSymmetric(R) || any(!is.finite(R)) || max(abs(diag(R)-1))>1e-8 || min(eigen(R,symmetric=TRUE)$values)<=1e-10)stop("Invalid GWAS error correlation matrix")
    G <- if(have_cov) lapply(seq_len(n),function(j) R*tcrossprod(SE[j,])) else 0
    dat <- data.frame(SNP=id,betaYG=Y,sebetaYG=SY,B,SE,check.names=FALSE)
    names(dat)[4:ncol(dat)] <- c(paste0("betaX",seq_len(k)),paste0("sebetaX",seq_len(k)))
    class(dat) <- c("mvmr_format","data.frame")
    invisible(capture.output({
        fs <- suppressWarnings(strength_mvmr(dat,gencov=G))
        iv <- ivw_mvmr(dat)
        valid <- suppressWarnings(pleiotropy_mvmr(dat,gencov=G))
    }))
    Fpkg <- as.numeric(unlist(fs))
    # Independent F with the exact regressions and denominator in strength_mvmr.
    Fmanual <- vapply(seq_len(k), function(j){
        a <- numeric(k)
        a[j] <- -1
        a[-j] <- qr.solve(B[,-j,drop=FALSE],B[,j])
        v <- sweep(SE,2,a,"*")
        sum(drop(B%*%a)^2/rowSums((v%*%R)*v))/(df+1)
    },numeric(1))
    fit <- lm(Y~B-1,weights=1/SY^2)
    b <- unname(coef(fit))
    inv <- unname(summary(fit)$cov.unscaled)
    q <- deviance(fit)
    se <- sqrt(diag(inv)*max(1,q/df))
    u <- sweep(SE,2,b,"*")
    qa <- sum(residuals(fit)^2/(SY^2+rowSums((u%*%R)*u)))
    delta <- max(abs(c(b-iv[,1],Fmanual-Fpkg,qa-valid$Qstat,pchisq(qa,df,lower.tail=FALSE)-valid$Qpval)))
    if(!is.finite(delta)||delta>1e-7)stop("MVMR cross-check failed for ",file," max error ",delta)
    # HC3 for the precision-weighted, no-intercept regression.
    h <- hatvalues(fit)
    if(any(1-h<=1e-10))stop("Undefined HC3 for ",file)
    scores <- B * (residuals(fit)/(SY^2*(1-h)))
    hc3 <- sqrt(diag(inv%*%crossprod(scores)%*%inv))
    data.frame(file=basename(file),exposure=lab,N_SNP=n,K=k,
               cov_mode=if(have_cov)"error_correlation" else "gencov_zero",
               F_cond=Fpkg,F_df=df+1,F_below10=Fpkg<10,
               beta=b,SE_mre=se,P_z=2*pnorm(-abs(b/se)),
               HC3_SE=hc3,HC3_P=2*pnorm(-abs(b/hc3)),
               Q_IVW=q,P_Q_IVW=pchisq(q,df,lower.tail=FALSE),
               Q_A=valid$Qstat,P_Q_A=valid$Qpval,Q_df=df,
               max_internal_error=delta,row.names=NULL)
}
all_results <- do.call(rbind,lapply(files,check_file))
write.csv(all_results,args[2],row.names=FALSE)
cat("Checked",length(files),"fit(s) across",nrow(all_results),"exposure rows. Maximum internal discrepancy:",max(all_results$max_internal_error),"\n")
