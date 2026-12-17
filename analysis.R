# =====================================================================
# Meta-analytic dataset and replication code: dynamic capabilities and
# organizational performance in public-sector studies
# Reproduces Tables 3-4, subgroup estimates, sensitivity analyses and Figure 2.
# Requires: R >= 4.3, metafor (>= 4.4). Input: effect_sizes_long.csv (repository root). Run from the repository root; outputs are written to output/
# =====================================================================
suppressMessages(library(metafor))
dir.create("output", showWarnings=FALSE)
L <- read.csv(if (file.exists(file.path("data","effect_sizes_long.csv"))) file.path("data","effect_sizes_long.csv") else "effect_sizes_long.csv", stringsAsFactors=FALSE)
L$z <- atanh(L$value)
agg <- aggregate(z ~ study+year+country+n+coef_type+dc_type+outcome_domain+outcome_measure+language, data=L, FUN=mean)
agg$r <- tanh(agg$z)
# beta-to-r (Peterson & Brown 2005): r = beta + .05*lambda, lambda=1 if beta>=0
agg$r_pb <- ifelse(agg$coef_type=="E", agg$r + 0.05, agg$r)
agg$family <- ifelse(agg$coef_type=="E","Partial (beta)","Zero-order (r)")
d <- escalc("ZCOR", ri=r, ni=n, data=agg, slab=study)
dpb <- escalc("ZCOR", ri=r_pb, ni=n, data=agg, slab=study)
out <- list()
fit <- function(dd, lab, method="REML", test="z"){
  if(nrow(dd)<2){ ci <- tanh(dd$yi + c(-1,1)*1.96*sqrt(dd$vi)); return(data.frame(analysis=lab,k=1,r=tanh(dd$yi),lo=ci[1],hi=ci[2],pi_lo=NA,pi_hi=NA,tau2=NA,I2=NA,Q=NA,Qp=NA))}
  m <- rma(yi,vi,data=dd,method=method,test=test)
  p <- predict(m, transf=transf.ztor)
  data.frame(analysis=lab,k=m$k,r=p$pred,lo=p$ci.lb,hi=p$ci.ub,pi_lo=p$pi.lb,pi_hi=p$pi.ub,tau2=m$tau2,I2=m$I2,Q=m$QE,Qp=m$QEp)
}
res <- rbind(
 fit(d[d$coef_type=="A",],"A observed r | REML Wald"),
 fit(d[d$coef_type=="A",],"A observed r | REML HKSJ",test="knha"),
 fit(d[d$coef_type=="B",],"B CB-SEM r"),
 fit(d[d$coef_type=="C",],"C PLS r | REML Wald"),
 fit(d[d$coef_type=="C",],"C PLS r | REML HKSJ",test="knha"),
 fit(d[d$coef_type=="C",],"C PLS r | DL Wald",method="DL"),
 fit(d[d$coef_type=="C",],"C PLS r | PM Wald",method="PM"),
 fit(d[d$coef_type=="E",],"E beta | REML Wald"),
 fit(d[d$coef_type=="E",],"E beta | REML HKSJ",test="knha"),
 fit(d[d$coef_type=="E",],"E beta | DL Wald",method="DL"),
 fit(d[d$coef_type=="E",],"E beta | PM Wald",method="PM"),
 fit(dpb[dpb$coef_type=="E",],"E beta->r Peterson-Brown | REML Wald"),
 fit(d[d$coef_type %in% c("A","B","C"),],"Zero-order family A+B+C | REML Wald"),
 fit(d[d$coef_type %in% c("A","B","C"),],"Zero-order family A+B+C | REML HKSJ",test="knha"),
 fit(d[d$coef_type %in% c("A","B"),],"A+B (no PLS) | REML Wald"),
 fit(d[d$coef_type %in% c("A","B"),],"A+B (no PLS) | REML HKSJ",test="knha"),
 fit(dpb,"All 14, betas converted (P&B) | REML Wald"),
 fit(dpb,"All 14, betas converted (P&B) | REML HKSJ",test="knha"),
 fit(d,"All 14 unconverted (reference) | REML Wald"),
 fit(d[d$outcome_measure=="Perceived" & d$coef_type=="E",],"E without objective-outcome study (Seabra)")
)
res[,3:7] <- round(res[,3:7],3); res$tau2<-round(res$tau2,4); res$I2<-round(res$I2,1); res$Q<-round(res$Q,2); res$Qp<-signif(res$Qp,3)
write.csv(res,file.path("output","results_main.csv"),row.names=FALSE); print(res, row.names=FALSE)
# leave-one-out
for (ct in c("C","E")) { m <- rma(yi,vi,data=d[d$coef_type==ct,]); l <- leave1out(m, transf=transf.ztor); cat("\nLOO",ct,"\n"); print(data.frame(study=d$study[d$coef_type==ct], r=round(l$estimate,3), lo=round(l$ci.lb,3), hi=round(l$ci.ub,3), I2=round(l$I2,1)))}
m14 <- rma(yi,vi,data=dpb); l<-leave1out(m14,transf=transf.ztor); cat("\nLOO all14 P&B\n"); print(data.frame(study=dpb$study, r=round(l$estimate,3), lo=round(l$ci.lb,3),hi=round(l$ci.ub,3)))
# moderators (exploratory), on P&B converted metric and unconverted
cat("\n==== Meta-regressions (REML, HKSJ) ====\n")
mods <- list(
 family = ~ family,
 dc_type = ~ dc_type,
 outcome_domain = ~ outcome_domain,
 family_plus_dctype = ~ family + dc_type,
 family_plus_domain = ~ family + outcome_domain,
 coef4 = ~ coef_type)
mr <- data.frame()
for (nm in names(mods)) for (dat in c("raw","pb")) {
  dd <- if(dat=="raw") d else dpb
  m <- rma(yi,vi,mods=mods[[nm]],data=dd,test="knha")
  cat("\n--",nm,dat,"--\n"); print(round(coef(summary(m)),3)); cat(sprintf("QM F(%d,%d)=%.2f p=%.3f  R2=%.1f%%  tau2=%.4f I2=%.1f\n", m$QMdf[1], m$QMdf[2], m$QM, m$QMp, m$R2, m$tau2, m$I2))
  mr <- rbind(mr, data.frame(model=nm, metric=dat, F=round(m$QM,2), df1=m$QMdf[1], df2=m$QMdf[2], p=round(m$QMp,3), R2=round(m$R2,1), tau2_res=round(m$tau2,4), I2_res=round(m$I2,1)))
}
write.csv(mr,file.path("output","results_metareg.csv"),row.names=FALSE)
# subgroup estimates by dc_type and domain (P&B metric)
cat("\n==== Subgroups (P&B metric, REML HKSJ) ====\n")
sg <- rbind(
 do.call(rbind, lapply(split(dpb, dpb$dc_type), function(x) fit(x, paste("DC type:", x$dc_type[1]), test=if(nrow(x)>1)"knha" else "z"))),
 do.call(rbind, lapply(split(dpb, dpb$outcome_domain), function(x) fit(x, paste("Outcome:", x$outcome_domain[1]), test="knha"))))
sg[,3:7] <- round(sg[,3:7],3); sg$I2<-round(sg$I2,1); print(sg,row.names=FALSE); write.csv(sg,file.path("output","results_subgroups.csv"),row.names=FALSE)
cat("\nCrosstab coef_type x dc_type\n"); print(table(d$coef_type,d$dc_type)); print(table(d$coef_type,d$outcome_domain))
# small-study: Egger on P&B all 14 (low power)
m <- rma(yi,vi,data=dpb); print(regtest(m)); print(rank <- ranktest(m))
write.csv(agg[,c("study","year","country","n","coef_type","family","dc_type","outcome_domain","outcome_measure","language","r","r_pb")],file.path("output","effects_study_level.csv"),row.names=FALSE)

## ---- Additional sensitivity analyses ----
a <- read.csv(file.path("output","effects_study_level.csv"))  # written above
a$r_pb <- ifelse(a$coef_type=="E", a$r+.05, a$r)
f <- function(r,n,lab,test="z"){ d<-escalc("ZCOR",ri=r,ni=n); m<-rma(yi,vi,data=d,test=test); p<-predict(m,transf=transf.ztor); cat(sprintf("%-55s k=%d r=%.3f [%.3f, %.3f] PI [%.3f, %.3f] I2=%.1f\n",lab,m$k,p$pred,p$ci.lb,p$ci.ub,p$pi.lb,p$pi.ub,m$I2))}
A <- a[a$coef_type=="A",]
f(c(A$r,0.259),c(A$n,313),"A + Widianto (single organisation)")
f(c(a$r_pb,0.324,0.521+.05),c(a$n,430,230),"All 14 (P&B) + 2 individual-level studies")
f(c(a$r_pb[a$outcome_measure=="Perceived"]),a$n[a$outcome_measure=="Perceived"],"All perceived-outcome studies (P&B), excl. Seabra")
# conversion variant: Bowman? use beta as r (no +.05) is the raw; also +0.10 upper bound
f(ifelse(a$coef_type=="E",a$r+.10,a$r),a$n,"All 14, betas + 0.10 (upper-bound conversion)")

## ---- Figure 2: forest plot by coefficient type ----
a <- read.csv(file.path("output","effects_study_level.csv"))
a <- a[order(match(a$coef_type,c("A","B","C","E")), -a$r),]
a$lab <- paste0(a$study," (",a$year,")"); d <- escalc("ZCOR", ri=r, ni=n, data=a)
grp <- c(A="A. Observed Pearson correlations", B="B. CB-SEM latent correlation", C="C. PLS construct-score correlations", E="E. Standardised structural coefficients (beta)")
# row layout
rows <- c(); cur <- 40; heads <- c(); subs <- c()
for (g in c("A","B","C","E")) { k <- sum(d$coef_type==g); heads[g] <- cur; rr <- (cur-1):(cur-k); rows <- c(rows, rr); subs[g] <- cur-k-1; cur <- cur-k-3 }
tiff(file.path("output","Figure_2_Forest_by_coefficient_type.tif"), width=2400, height=2700, res=300, compression="lzw")
par(mar=c(4,0,1,0), cex=0.62, font=1)
forest(d$yi, d$vi, slab=d$lab, rows=rows, ylim=c(cur+1, 43), xlim=c(-1.6,2.1), alim=c(-0.2,1.2), at=atanh(c(-0.2,0,0.2,0.4,0.6,0.8)), atransf=transf.ztor,
       ilab=cbind(d$n), ilab.xpos=-0.35, header=c("Study","r / beta [95% CI]"), xlab="Correlation scale (r); betas shown untransformed", refline=0, efac=0.6)
text(-0.35, 42, "N", font=2)
for (g in c("A","B","C","E")) {
  text(-1.6, heads[g], grp[g], pos=4, font=2)
  sub <- d[d$coef_type==g,]
  if (nrow(sub)>1) { m <- rma(yi,vi,data=sub); addpoly(m, row=subs[g], atransf=transf.ztor, mlab=sprintf("RE subtotal (REML): k = %d, I2 = %.0f%%", m$k, m$I2), col="grey40") }
}
dev.off()

## ---- Benchmark comparison: public-sector zero-order estimates vs private-sector benchmark ----
## Benchmark: corrected mean correlation rc = .296 (Fainshmidt et al., 2016, Journal of Management Studies)
bench <- atanh(0.296)
for (s in list(c("A","B","C"), c("A","B"))) {
  dd <- d[d$coef_type %in% s,]; dd$yb <- dd$yi - bench
  m  <- rma(yb, vi, data=dd); mh <- rma(yb, vi, data=dd, test="knha")
  cat(sprintf("Benchmark test %-6s k=%d  diff z=%.3f [%.3f, %.3f] p=%.4f | HKSJ p=%.4f\n",
      paste(s,collapse="+"), m$k, m$b, m$ci.lb, m$ci.ub, m$pval, mh$pval))
}
