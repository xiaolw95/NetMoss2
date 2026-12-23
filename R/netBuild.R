#' @title Building microbial networks
#' @description This is a function to build microbial networks using abundance matrix.
#'
#' @param case_dir string.The directory of diseased data set or a single diseased file.
#' @param control_dir string.The directory of healthy data set or a single healthy file.
#' @param method string. The method chosen to build microbial networks which can be "sparcc" or "pearson".
#'
#' @param p_adjust Pearson multiple-testing correction (default Holm, applied symmetrically).
#' @param overwrite Replace existing output files (default TRUE). Unexpected stale network files are rejected.
#' @return Invisibly returns a list of case and control output file paths; files are written to disk.
#' @export
#' @importFrom utils write.table
#'
#' @examples
#' data(testData)
#' case_dir = mydata[[1]]
#' control_dir = mydata[[2]]
#' netBuild(case_dir = case_dir,
#'      control_dir = control_dir,
#'      method = "pearson")
#'
#'
netBuild <- function(case_dir, control_dir, method="sparcc",
                     p_adjust="holm", overwrite=TRUE) {
  method <- match.arg(tolower(method),c("sparcc","pearson"))
  p_adjust <- match.arg(p_adjust,stats::p.adjust.methods)
  if (method=="sparcc" && !requireNamespace("rsparcc",quietly=TRUE))
    stop("SparCC requires rsparcc; install with remotes::install_github('MPBA/r-sparcc') or choose method='pearson'.",call.=FALSE)
  if (!is.logical(overwrite)||length(overwrite)!=1L||is.na(overwrite)) stop("overwrite must be TRUE or FALSE")
  case <- .nm_input(case_dir,"case abundance")
  ctrl <- .nm_input(control_dir,"control abundance")
  # Validate all inputs before creating any output.
  build <- function(m,label) {
    if (ncol(m)<3L) .nm_stop(label,"network building requires at least 3 samples")
    if (any(colSums(m)==0)) .nm_stop(label,"zero-total sample; remove it explicitly before network building")
    keep <- if (method=="pearson") apply(m,1L,stats::sd)>0 else rowSums(m)>0
    if (any(!keep)) warning(label,": excluding ",sum(!keep)," constant/all-zero taxa from estimation; retaining isolated nodes in output",call.=FALSE)
    if (sum(keep) < (if(method=="sparcc") 3L else 2L)) .nm_stop(label,"too few estimable taxa for the selected method")
    aa <- t(m[keep,,drop=FALSE])
    if (method=="pearson") {
      z <- psych::corr.test(aa,method="pearson",adjust=p_adjust,ci=FALSE)
      out <- z$r
      # psych returns raw p below and adjusted p above the diagonal.
      # Use the adjusted test symmetrically, not an asymmetric mask.
      pp <- pmax(z$p,t(z$p))
      if (any(!is.finite(out)) || any(!is.finite(pp))) .nm_stop(label,"non-finite Pearson result")
      out[pp>0.05] <- 0
    } else {
      z <- rsparcc::sparcc(aa)
      out <- z$CORR
    }
    dimnames(out) <- list(colnames(aa),colnames(aa))
    out <- .nm_matrix(out,label,"network",symmetry="error")
    .nm_align(out,rownames(m))
  }
  d <- lapply(seq_along(case$mats),function(i) build(case$mats[[i]],paste("case",case$ids[i])))
  h <- lapply(seq_along(ctrl$mats),function(i) build(ctrl$mats[[i]],paste("control",ctrl$ids[i])))
  plan <- function(x,group) {
    prefix <- if(group=="case") "d" else "h"
    multiple <- !is.null(x$dir)||length(x$mats)>1L
    out <- if (multiple) file.path(if(is.null(x$dir)) getwd() else dirname(x$dir),paste0("net_",group,"_dir")) else getwd()
    names <- if (multiple) paste0(prefix,"_study_net",seq_along(x$mats),".txt") else paste0(prefix,"_net.txt")
    target <- file.path(out,names)
    manifest <- if (multiple) file.path(out,"netmoss_manifest.tsv") else NULL
    if (multiple && dir.exists(out)) {
      existing <- list.files(out,all.files=FALSE)
      extras <- setdiff(existing[grepl("\\.(txt|tsv|tab|csv)(\\.gz)?$",existing,ignore.case=TRUE)],c(names,"netmoss_manifest.tsv"))
      if (length(extras)) .nm_stop(out,paste("stale/unexpected tables; move them to a backup first:",paste(extras,collapse=", ")))
    }
    if (!overwrite && any(file.exists(c(target,manifest)))) .nm_stop(out,"output exists; choose a clean directory or overwrite=TRUE")
    if (any(normalizePath(target,winslash="/",mustWork=FALSE) %in% stats::na.omit(c(case$paths,ctrl$paths)))) .nm_stop(out,"output would overwrite an input")
    list(dir=out,files=target,manifest=manifest,manifest_data=data.frame(study_id=x$ids,network_file=names,n_samples=vapply(x$mats,ncol,integer(1)),input_md5=.nm_file_hash(x$paths),stringsAsFactors=FALSE))
  }
  dp <- plan(case,"case"); hp <- plan(ctrl,"control")
  if (anyDuplicated(c(dp$files,hp$files,dp$manifest,hp$manifest))) stop("Conflicting output paths")
  emit <- function(mats,p) {
    if (!dir.exists(p$dir) && !dir.create(p$dir,recursive=TRUE)) .nm_stop(p$dir,"cannot create output directory")
    # Stage each write in the same directory so rename is local. On Windows
    # existing file replacement may fail; copy only after complete staging.
    write <- function(x,f,rownames) {
      tmp <- tempfile(".netmoss-",tmpdir=p$dir)
      on.exit(unlink(tmp),add=TRUE)
      utils::write.table(x,tmp,sep="\t",quote=TRUE,qmethod="double",row.names=rownames,col.names=if(rownames) NA else TRUE)
      if (!file.copy(tmp,f,overwrite=overwrite)) .nm_stop(f,"cannot write output")
    }
    for(i in seq_along(mats)) write(mats[[i]],p$files[i],TRUE)
    if(!is.null(p$manifest)) {
      p$manifest_data$network_md5 <- .nm_file_hash(p$files)
      write(p$manifest_data,p$manifest,FALSE)
    }
  }
  emit(d,dp); emit(h,hp)
  message("case networks saved in ",dp$dir)
  message("control networks saved in ",hp$dir)
  invisible(list(case=dp$files,control=hp$files))
}
