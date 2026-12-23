# Run in a clean installed-package session:
# Rscript --vanilla tests/test-input-compatibility.R
# A source-mode harness may inject the public functions before source().
if (!exists("getNetwork",mode="function")) {
  getNetwork <- NetMoss2::getNetwork
  netBuild <- NetMoss2::netBuild
  netROC <- NetMoss2::netROC
  NetzGO <- NetMoss2::NetzGO
}
test_input_compatibility <- function() {
  start <- getwd(); root <- tempfile("netmoss-io-")
  dir.create(root); root <- normalizePath(root,winslash="/")
  on.exit({setwd(start);unlink(root,recursive=TRUE)},add=TRUE)
  setwd(root)
  near <- function(a,b) stopifnot(isTRUE(all.equal(a,b,tolerance=1e-8)))
  fails <- function(expr,pattern) {
    e <- tryCatch({force(expr);NULL},error=identity)
    if(!inherits(e,"error")||!grepl(pattern,conditionMessage(e),ignore.case=TRUE)) stop("Expected error ",pattern,"; got ",if(is.null(e)) "success" else conditionMessage(e))
  }
  say <- function(t) cat("PASS: ",t,"\n",sep="")
  mat <- function(prefix,reverse=FALSE) {
    a <- 10:21; b <- if(reverse)c(36,35,32,29,28,27,24,21,20,19,16,13) else c(10,13,14,15,18,21,22,23,26,29,30,31)
    m <- rbind(a,b,100-a-b,rep(3,length(a)))
    dimnames(m) <- list(c("001","Taxon [B]","C. species","constant"),paste0(prefix,seq_along(a)))
    m
  }
  d <- mat("case-"); h <- mat("control-",TRUE)
  adj <- function(m,r) {
    x <- diag(nrow(m)); dimnames(x) <- list(rownames(m),rownames(m))
    x[1,2] <- x[2,1] <- r
    x
  }
  dn <- adj(d,.2); hn <- adj(h,-.4)
  df <- function(m) data.frame(Taxon=rownames(m),m,check.names=FALSE)
  wr <- function(m,p) utils::write.table(m,p,sep="\t",quote=FALSE,col.names=NA)
  readnet <- function(p) as.matrix(utils::read.delim(p,row.names=1,check.names=FALSE))
  # Use explicit rownames; explicit first ID column named Taxon; preserve exact IDs.
  x <- getNetwork(d,df(h),dn[,rev(colnames(dn))],hn)
  near(x[[1]],dn);near(x[[2]],hn)
  stopifnot(identical(as.character(x[[3]]$X),rownames(d)),identical(names(x[[3]])[-1],colnames(d)))
  # A legitimate numeric sample can have values exactly equal to numeric
  # taxon IDs; it remains a sample rather than a guessed ID column.
  nmat <- matrix(c(1,2,3,4,5,6),nrow=3,dimnames=list(as.character(1:3),c("X","n2")))
  nnet <- diag(3); dimnames(nnet) <- list(rownames(nmat),rownames(nmat))
  nctrl <- nmat; colnames(nctrl) <- c("hc1","hc2")
  nz <- getNetwork(nmat,nctrl,nnet,nnet)
  stopifnot(ncol(nz[[3]])==3L,identical(names(nz[[3]])[-1],colnames(nmat)),identical(as.numeric(nz[[3]][,2]),as.numeric(nmat[,1])))
  fails(getNetwork(list(first=d),h,list(second=dn),hn),"explicit study IDs")
  say("matrix/data.frame inputs and name-based row/column alignment")
  # File formats, BOM, CRLF, quoted CSV, gzipped TSV, blank legacy header.
  wr(d,"case.tsv")
  utils::write.csv(df(h),"control.csv",row.names=FALSE)
  utils::write.csv(data.frame(Taxon=rownames(dn),dn,check.names=FALSE),"case-network.csv",row.names=FALSE)
  con <- gzfile("control-network.tsv.gz","wt")
  utils::write.table(hn,con,sep="\t",quote=FALSE,col.names=NA);close(con)
  # UTF-8 BOM with CRLF and a non-syntactic first ID header.
  l <- readLines("case.tsv",warn=FALSE)
  writeBin(charToRaw(paste0("\ufeff",paste(l,collapse="\r\n"),"\r\n")),"case BOM.tsv")
  y <- getNetwork("case BOM.tsv","control.csv","case-network.csv","control-network.tsv.gz")
  near(y[[1]],dn);near(y[[2]],hn);near(y[[3]],x[[3]])
  # UTF-8 paths and identifiers without nonportable non-ASCII source bytes.
  du <- d; hu <- h; nu <- dn; nh <- hn
  u <- "\u7269\u79cd"
  rownames(du)[1] <- rownames(hu)[1] <- u
  rownames(nu)[1] <- colnames(nu)[1] <- rownames(nh)[1] <- colnames(nh)[1] <- u
  colnames(du)[1] <- "\u6837\u672c-1"
  dir.create("\u6570\u636e")
  uf <- file.path("\u6570\u636e","case.tsv")
  wr(du,uf)
  unicode_result <- getNetwork(uf,hu,nu,nh)
  stopifnot(identical(rownames(unicode_result[[1]])[1],u),
            identical(names(unicode_result[[3]])[2],colnames(du)[1]))
  say("TSV, CSV, BOM+CRLF, gzip, mixed input forms, UTF-8 names")
  # Unique make.names repair for existing bundled RDA objects.
  san <- dn;colnames(san) <- make.names(colnames(san))
  near(suppressWarnings(getNetwork(d,h,san,hn))[[1]],dn)
  dup <- df(d);dup[2,1] <- dup[1,1];fails(getNetwork(dup,h,dn,hn),"duplicate identifiers")
  bad <- d;bad[1,1] <- NA;fails(netBuild(bad,h,"pearson"),"missing")
  bad <- d;bad[1,1] <- -1;fails(netBuild(bad,h,"pearson"),"negative")
  bad <- d;colnames(bad)[2] <- colnames(bad)[1];fails(netBuild(bad,h,"pearson"),"duplicate identifiers")
  bad <- dn;colnames(bad)[1] <- "NOT A TAXON";fails(getNetwork(d,h,bad,hn),"do not match")
  bad <- dn;bad[1,2] <- .3;fails(getNetwork(d,h,bad,hn),"asymmetric")
  bad <- dn;bad[1,2] <- 0
  z <- suppressWarnings(getNetwork(d,h,bad,hn,symmetry="conservative"))[[1]]
  stopifnot(z[1,2]==0,z[2,1]==0)
  say("strict validation, explicit conservative legacy asymmetry, recoverable sanitized names")
  # Pearson fixes and constant taxa. Relative paths must leave cwd unchanged.
  suppressWarnings(netBuild(d,df(h),"pearson"))
  a <- readnet("d_net.txt");b <- readnet("h_net.txt")
  stopifnot(a[1,2]>.99,b[1,2]< -.99,all(a==t(a)),all(b==t(b)),all(a["constant",-4]==0))
  say("Pearson group isolation, symmetric mask, constant taxon")
  dir.create("case inputs");dir.create("control inputs")
  d2 <- mat("case2-"); h2 <- mat("control2-",TRUE)
  wr(d,"case inputs/Z study.txt");wr(d2,"case inputs/A study.tsv");wr(h,"control inputs/H study.txt")
  writeLines("ignore","case inputs/README.md")
  old <- getwd()
  out <- suppressWarnings(netBuild("case inputs","control inputs","pearson"))
  stopifnot(identical(getwd(),old),length(out$case)==2L,length(out$control)==1L)
  g <- getNetwork("case inputs","control inputs","net_case_dir","net_control_dir")
  stopifnot(identical(getwd(),old),ncol(g[[3]])==25L,ncol(g[[4]])==13L)
  # Same file name and sample count, modified values: reject stale network.
  changed <- d; changed[1,1] <- changed[1,1]+1
  wr(changed,"case inputs/Z study.txt")
  fails(getNetwork("case inputs","control inputs","net_case_dir","net_control_dir"),"contents differ")
  wr(d,"case inputs/Z study.txt")
  # Network itself must also match the manifest.
  nfile <- out$case[1]; original <- readBin(nfile,"raw",n=file.info(nfile)$size)
  cat("\n",file=nfile,append=TRUE)
  fails(getNetwork("case inputs","control inputs","net_case_dir","net_control_dir"),"network files differ")
  writeBin(original,nfile)
  say("relative directories, spaces, manifest, unequal cohort counts, cwd")
  wr(dn,"net_case_dir/stale.txt")
  fails(suppressWarnings(netBuild("case inputs","control inputs","pearson")),"stale")
  unlink("net_case_dir/stale.txt")
  fails(suppressWarnings(netBuild("case inputs","control inputs","pearson",overwrite=FALSE)),"output exists")
  say("no silent stale output reuse or overwrite when disabled")
  d2 <- mat("case2-")[,1:6,drop=FALSE]
  dnet2 <- adj(d2,.7)
  g <- getNetwork(list(first=d,second=d2),h,list(second=dnet2,first=dn),hn)
  r <- ((ncol(d)-1)/(1-.2^2)*.2+(ncol(d2)-1)/(1-.7^2)*.7)/((ncol(d)-1)/(1-.2^2)+(ncol(d2)-1)/(1-.7^2))
  stopifnot(abs(g[[1]][1,2]-r)<1e-12,ncol(g[[3]])==ncol(d)+ncol(d2)+1)
  fails(getNetwork(list(first=d,second=d),h,list(second=dnet2,first=dn),hn),"duplicate identifiers")
  fails(getNetwork(list(first=d,second=d2),h,list(other=dnet2,first=dn),hn),"cannot match")
  say("all-study weighted pooling, names not positions, actual sample counts")
  dnet2[1,2] <- dnet2[2,1] <- 1
  g <- suppressWarnings(getNetwork(list(first=d,second=d2),h,list(second=dnet2,first=dn),hn))
  stopifnot(is.finite(g[[1]][1,2]),g[[1]][1,2]==1)
  say("finite limiting weights for perfect correlations")
  short <- dn[1:2,1:2,drop=FALSE]
  dn3 <- dn; dn3[1,3] <- dn3[3,1] <- .6
  avail <- getNetwork(list(first=d,second=d2),h,list(first=dn3,second=short),hn,missing_edges="available")
  legacy <- getNetwork(list(first=d,second=d2),h,list(first=dn3,second=short),hn,missing_edges="zero")
  stopifnot(abs(avail[[1]][1,3] - .6)<1e-12,legacy[[1]][1,3]<.6)
  say("available-pair alternative does not treat absent taxa as measured zeros")
  # ROC is trained with unsanitized marker IDs; no preattached psych or RF.
  md <- data.frame(sample_id=c(colnames(d),colnames(h)),type=rep(c("case","control"),each=12),study="s1")
  marks <- data.frame(taxon_names=rownames(d)[1:3],NetMoss_Score=c(.8,.7,.6))
  write.table(md,"meta.tsv",sep="\t",row.names=FALSE,quote=FALSE)
  md2 <- md;md2$type[1] <- "healthy"
  fails(netROC(d,h,marks,md2,plot.roc=FALSE,train.num=1,ntree=10,cv_repeats=1),"conflicts")
  roc <- netROC(d,h,marks,"meta.tsv",plot.roc=FALSE,train.num=2,ntree=50,cv_repeats=1,seed=42)
  stopifnot(is.list(roc),length(roc)==2,nrow(roc[[1]])>0,is.finite(attr(roc,"auc")),
            all(attr(roc,"heldout_predictions")$actual %in% 0:1))
  fac <- factor(as.character(marks$taxon_names[1:2]))
  r2 <- netROC(d,h,fac,md,plot.roc=FALSE,train.num=1,ntree=30,cv_repeats=1,seed=42)
  stopifnot(is.finite(attr(r2,"auc")))
  say("ROC metadata consistency, exact marker IDs, factor marker input and repeated holdout")
  # Singleton modules and constant distance matrices do not crash.
  cm <- diag(3);dimnames(cm) <- list(letters[1:3],letters[1:3])
  sc <- suppressWarnings(NetzGO(cm,cm,1-cm,1-cm,c(1,10,10),c(1,10,10)))
  stopifnot(is.data.frame(sc),all(c("taxon_names","NetMoss_Score","p.val","p.adj") %in% names(sc)))
  say("singleton module and no-score return")
}
test_input_compatibility()
