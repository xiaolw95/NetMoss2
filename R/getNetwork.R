#' @title Integrating Networks.
#' @description This is a function to integrate data set from different studies based on network.
#'
#' @param case_dir string.The directory of diseased data set or a single diseased file.
#' @param control_dir string.The directory of healthy data set or a single healthy file.
#' @param net_case_dir string.The directory of network correlation of diseased data set or a single diseased network file.
#' @param net_control_dir string.The directory of network correlation of healthy data set or a single healthy network file.
#'
#' @param pair_by Match networks to abundance studies by ID (auto) or explicitly verified position.
#' @param symmetry Reject asymmetric input networks (error) or use conservative legacy mask conversion.
#' @param missing_edges Zero-pad missing taxa (legacy zero) or pool only studies with the two taxa (available).
#' @return integrated diseased and healthy networks.
#' @export
#' @importFrom utils file_test read.table write.table
#'
#' @examples
#' data(testData)
#' netAll = getNetwork(case_dir = mydata[[1]],
#'      control_dir = mydata[[2]],
#'      net_case_dir = mydata[[3]],
#'      net_control_dir = mydata[[4]])
#'
# Inverse-variance weights used in the published workflow:
# w=(n-1)/(1-r^2); the perfect-edge limit is weighted by n-1.
.nm_pool <- function(mats,counts,taxa,missing_edges,label,present_taxa=lapply(mats,rownames)) {
  if (length(mats)==1L) return(.nm_align(mats[[1L]],taxa))
  if (any(counts<2L)) .nm_stop(label,"each study needs at least two samples for integration")
  numerator <- denominator <- perfect_num <- perfect_den <- matrix(0,length(taxa),length(taxa))
  for (k in seq_along(mats)) {
    m <- .nm_align(mats[[k]],taxa)
    present <- outer(taxa %in% present_taxa[[k]],taxa %in% present_taxa[[k]],"&")
    if(missing_edges=="zero") present[,] <- TRUE
    diag(present) <- FALSE
    perfect <- present & abs(m)>=1-1e-12
    regular <- present & !perfect
    w <- matrix(0,nrow(m),ncol(m)); w[regular] <- (counts[k]-1)/(1-m[regular]^2)
    numerator <- numerator+w*m; denominator <- denominator+w
    perfect_num[perfect] <- perfect_num[perfect]+(counts[k]-1)*m[perfect]
    perfect_den[perfect] <- perfect_den[perfect]+counts[k]-1
  }
  pooled <- matrix(0,length(taxa),length(taxa),dimnames=list(taxa,taxa))
  ok <- denominator>0; pooled[ok] <- numerator[ok]/denominator[ok]
  exact <- perfect_den>0; pooled[exact] <- perfect_num[exact]/perfect_den[exact]
  if (any(exact)) warning(label,": perfect correlations use the limiting inverse-variance weights",call.=FALSE)
  diag(pooled) <- 1
  pooled
}
getNetwork <- function(case_dir,control_dir,net_case_dir,net_control_dir,
                       pair_by=c("auto","position"),symmetry=c("error","conservative"),
                       missing_edges=c("zero","available")) {
  pair_by <- match.arg(pair_by); symmetry <- match.arg(symmetry); missing_edges <- match.arg(missing_edges)
  a <- .nm_input(case_dir,"case abundance")
  b <- .nm_input(control_dir,"control abundance")
  dn <- .nm_input(net_case_dir,"case network","network",symmetry)
  hn <- .nm_input(net_control_dir,"control network","network",symmetry)
  d_manifest <- .nm_manifest(a,dn); if(!is.null(d_manifest)) dn <- d_manifest
  h_manifest <- .nm_manifest(b,hn); if(!is.null(h_manifest)) hn <- h_manifest
  align_studies <- function(ab,net,label) {
    ix <- .nm_pair(ab,net,label,pair_by)
    mats <- net$mats[ix]; counts <- vapply(ab$mats,ncol,integer(1))
    if(!is.null(net$sample_counts) && (anyNA(net$sample_counts[ix]) || any(net$sample_counts[ix]!=counts)))
      .nm_stop(label,"sample counts differ from the network manifest")
    if(!is.null(net$input_md5)) {
      expected <- net$input_md5[ix]; actual <- .nm_file_hash(ab$paths)
      comparable <- !is.na(expected)&nzchar(expected)&nzchar(actual)
      if(any(expected[comparable]!=actual[comparable]))
        .nm_stop(label,"abundance file contents differ from the network manifest; rebuild networks")
    }
    for(i in seq_along(mats)) {
      absent <- setdiff(rownames(mats[[i]]),rownames(ab$mats[[i]]))
      if(length(absent)) {
        edge <- mats[[i]]; diag(edge) <- 0
        if (any(abs(edge[absent,,drop=FALSE])>1e-8))
          .nm_stop(paste(label,ab$ids[i]),"network has non-isolated taxa absent from its abundance table")
        warning(label,": accepting ",length(absent)," pre-padded isolated taxa in ",ab$ids[i],call.=FALSE)
      }
      if (!is.null(ab$paths[i]) && !length(intersect(rownames(mats[[i]]),rownames(ab$mats[[i]]))))
        .nm_stop(paste(label,ab$ids[i]),"no shared taxa")
    }
    list(mats=mats,counts=counts,present=lapply(seq_along(mats),function(i) intersect(rownames(mats[[i]]),rownames(ab$mats[[i]]))))
  }
  d <- align_studies(a,dn,"case abundance/network")
  h <- align_studies(b,hn,"control abundance/network")
  taxa <- unique(unlist(lapply(c(d$mats,h$mats),rownames),use.names=FALSE))
  if(length(taxa)<2L) stop("At least two network taxa are required")
  d_ab <- .nm_join_abundance(a$mats,"case")
  h_ab <- .nm_join_abundance(b$mats,"control")
  # Cohort sample IDs should be globally unique; avoid accidental collisions.
  .nm_ids(c(colnames(d_ab),colnames(h_ab)),"case/control sample IDs")
  alltax <- union(rownames(d_ab),rownames(h_ab))
  pad <- function(m) {
    ans <- matrix(0,length(alltax),ncol(m),dimnames=list(alltax,colnames(m)))
    ans[rownames(m),] <- m
    .nm_abundance_df(ans)
  }
  list(.nm_pool(d$mats,d$counts,taxa,missing_edges,"case",d$present),
       .nm_pool(h$mats,h$counts,taxa,missing_edges,"control",h$present),
       pad(d_ab),pad(h_ab))
}
