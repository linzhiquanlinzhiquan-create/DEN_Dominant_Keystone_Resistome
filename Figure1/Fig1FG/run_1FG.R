# Figure 1F-G: global bacterial MAGs grouped by dominance.
# Run Rscript --vanilla run_1FG.R [fresh_output_folder]
suppressPackageStartupMessages({library(ape);library(phylolm)})
args <- commandArgs(trailingOnly=TRUE)
filearg <- sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1])
base <- dirname(normalizePath(filearg))
dest <- if(length(args)) args[1] else file.path(base,"recomputed")
if(dir.exists(dest))stop("Use a new output directory to avoid overwriting results.")
dir.create(dest, recursive=TRUE)
out <- function(x,f) write.csv(x,file.path(dest,f),row.names=FALSE)
d <- read.csv(file.path(base,"S2_bacteria_6281.csv"),stringsAsFactors=FALSE)
tree <- read.tree(file.path(base,"gcMeta_6281_midpoint_rooted.nwk"))
stopifnot(nrow(d)==6281, !anyDuplicated(d$Genome), setequal(d$Genome,tree$tip.label),
          all((d$Group=="Dominant")== (d$Ecological_role %in% c("Dom","DK"))),
          sum(d$Group=="Dominant")==59, sum(d$Group=="Non-dominant")==6222,
          all(is.finite(d$Completeness)),all(d$Genome_size>0))
rownames(d) <- d$Genome
d <- d[tree$tip.label,,drop=FALSE]
stopifnot(identical(rownames(d), tree$tip.label))
d$ARG_density <- d$ARG_count/(d$Genome_size/1e6)
d$log_ARG_density <- log1p(d$ARG_density)
d$log10_Genome_size <- log10(d$Genome_size)
d$DomStatus <- factor(d$Group, levels=c("Non-dominant","Dominant"))
run_wilcox <- function(v){
  x <- d[d$Group=="Dominant",v]
  y <- d[d$Group=="Non-dominant",v]
  stopifnot(all(is.finite(c(x,y))))
  w <- wilcox.test(x,y,alternative="two.sided",exact=FALSE,correct=TRUE)
  u <- unname(w$statistic)
  data.frame(metric=v,n_left=length(x),n_right=length(y),median_left=median(x),
     median_right=median(y),mean_left=mean(x),mean_right=mean(y),U=u,
     r_rb=2*u/(length(x)*length(y))-1,P_raw=w$p.value)
}
f <- rbind(run_wilcox("ARG_count"),run_wilcox("ARG_density"))
f$P_BH <- p.adjust(f$P_raw,"BH")
out(f,"Fig1F_statistics.csv")
print(f,digits=9)
fit_models <- function(dat){
  lapply(list(log_ARG_density ~ DomStatus+Completeness,
              log_ARG_density ~ DomStatus+Completeness+log10_Genome_size),
         function(frm) phylolm(frm,data=dat,phy=tree,model="lambda"))
}
extract <- function(fits,all_terms=FALSE) do.call(rbind,lapply(seq_along(fits),function(i){
  fit <- fits[[i]]
  cf <- as.data.frame(summary(fit)$coefficients)
  cf$Term <- rownames(cf)
  if(!all_terms)cf <- cf[startsWith(cf$Term,"DomStatus"),,drop=FALSE]
  estimate <- cf[[1]]; se <- cf[[2]]
  data.frame(model_order=i,model_label=c("PL+CP","PL+CP+GS")[i],
     Model=c("ARG_density_primary","ARG_density_genome_size_sensitivity")[i],
     Term=cf$Term,Estimate=estimate,StdErr=se,CI95_low=estimate-1.96*se,
     CI95_high=estimate+1.96*se,p.value=cf[[4]],N=nrow(d),Lambda=fit$optpar,AIC=fit$aic)
}))
fits <- fit_models(d)
g <- extract(fits)
g$contrast <- "Dominant vs Non-dominant"
g$n_Dominant <- 59; g$n_Non_dominant <- 6222
out(g,"Fig1G_PGLS_plot_data.csv")
out(extract(fits,TRUE),"Fig1G_PGLS_all_terms.csv")
print(g,digits=10)
writeLines(capture.output(sessionInfo()),file.path(dest,"R_session.txt"))

