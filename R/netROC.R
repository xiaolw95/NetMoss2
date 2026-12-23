#' @title Plot the combined ROC
#' @description This is a function to plot ROC of combined study.
#'
#' @param case_dir string.The directory of diseased data set or a single diseased file.
#' @param control_dir string.The directory of healthy data set or a single healthy file.
#' @param marker the combined markers identified by NetMoss.
#' @param metadata the metadata of all input studies.
#' @param plot.roc logical.If TURE then the combined ROC will be plotted.
#' @param train.num numerical. training times for the module. 20 was set by default.
#'
#' @param pair_by Study matching when no metadata study column is available.
#' @param seed Optional random seed for reproducibility.
#' @param ntree Number of trees per forest.
#' @param cv_repeats Number of cross-validation repetitions for marker subset selection.
#' @return a TPR and FPR table of the combined study.
#' @export
#' @importFrom grDevices dev.off pdf
#'
#' @examples
#' data(testData)
#' taxa <- intersect(as.character(mydata[[1]][[1]]), as.character(mydata[[2]][[1]]))
#' marker <- head(taxa, 3)
#' myROC <- netROC(mydata[[1]], mydata[[2]], marker, mydata[[5]],
#'                 plot.roc = FALSE, train.num = 2, ntree = 50,
#'                 cv_repeats = 1, seed = 42)
#'
.nm_metadata <- function(metadata) {
  if(is.character(metadata)&&length(metadata)==1L) metadata <- .nm_table(metadata)
  if(!is.data.frame(metadata)) stop("metadata must be a data.frame or table file")
  if(!"sample_id" %in% names(metadata)) {
    if(.row_names_info(metadata,1L)<0L) stop("metadata requires sample_id or explicit sample rownames")
    metadata$sample_id <- rownames(metadata)
  }
  if(!"type" %in% names(metadata)) stop("metadata requires type")
  metadata$sample_id <- .nm_ids(metadata$sample_id,"metadata sample IDs")
  labels <- tolower(trimws(as.character(metadata$type)))
  labels[labels=="case"] <- "disease"; labels[labels=="control"] <- "healthy"
  if(anyNA(labels)||any(!labels %in% c("disease","healthy")))
    stop("metadata type must be disease/healthy (or case/control)")
  metadata$type <- labels
  rownames(metadata) <- metadata$sample_id
  metadata
}
.nm_markers <- function(marker) {
  if (is.factor(marker)) marker <- as.character(marker)
  if(is.character(marker) && length(marker)==1L && file.exists(marker)) marker <- .nm_table(marker)
  if(is.character(marker)) return(data.frame(Name=.nm_ids(marker,"marker IDs"),NetMoss_Score=NA_real_,stringsAsFactors=FALSE))
  if(!is.data.frame(marker)) stop("marker must be a data.frame, taxon vector, or table file")
  ids <- if("taxon_names" %in% names(marker)) marker$taxon_names else if("Name" %in% names(marker)) marker$Name else if(.row_names_info(marker,1L)>0L) rownames(marker) else stop("marker requires taxon_names, Name or explicit rownames")
  scores <- if("NetMoss_Score" %in% names(marker)) suppressWarnings(as.numeric(as.character(marker$NetMoss_Score))) else rep(NA_real_,length(ids))
  data.frame(Name=.nm_ids(ids,"marker IDs"),NetMoss_Score=scores,stringsAsFactors=FALSE)
}
.nm_roc_inputs <- function(case_dir,control_dir,marker,metadata,pair_by="auto") {
  d <- .nm_input(case_dir,"ROC case abundance"); h <- .nm_input(control_dir,"ROC control abundance")
  meta <- .nm_metadata(metadata); markers <- .nm_markers(marker)
  d_sample <- unlist(lapply(d$mats,colnames),use.names=FALSE)
  h_sample <- unlist(lapply(h$mats,colnames),use.names=FALSE)
  .nm_ids(c(d_sample,h_sample),"ROC sample IDs")
  if(!all(c(d_sample,h_sample) %in% meta$sample_id)) stop("metadata missing sample IDs: ",paste(utils::head(setdiff(c(d_sample,h_sample),meta$sample_id),6),collapse=", "))
  if(any(meta[d_sample,"type"]!="disease")||any(meta[h_sample,"type"]!="healthy")) stop("metadata type conflicts with the case/control abundance inputs")
  if(length(d$mats)>1L || length(h$mats)>1L) {
    if("study" %in% names(meta)) {
      keys <- function(x) vapply(x,function(m) {
        a <- unique(as.character(meta[colnames(m),"study"]))
        if(length(a)!=1L||anyNA(a)||!nzchar(a)) stop("Each input table must map to one metadata study")
        a
      },character(1))
      d$ids <- .nm_ids(keys(d$mats),"case metadata studies")
      h$ids <- .nm_ids(keys(h$mats),"control metadata studies")
      d$named <- h$named <- TRUE
    }
  }
  ix <- .nm_pair(d,h,"ROC case/control studies",pair_by)
  studies <- lapply(seq_along(d$mats),function(i) {
    m <- .nm_join_abundance(list(d$mats[[i]],h$mats[[ix[i]]]),"ROC study")
    keep <- colSums(m)>0
    if(any(!keep)) warning("Dropping ",sum(!keep)," zero-total samples from ROC study ",d$ids[i],call.=FALSE)
    m <- m[,keep,drop=FALSE]
    use <- intersect(markers$Name,rownames(m))
    if(!length(use)) stop("No requested markers in study ",d$ids[i])
    x <- t(m[use,,drop=FALSE])
    y <- factor(meta[rownames(x),"type"],levels=c("healthy","disease"))
    if(any(table(y)<4L)) stop("ROC needs at least four eligible samples in each class per study: ",d$ids[i])
    list(x=x,y=y,id=d$ids[i])
  })
  list(studies=studies,markers=markers)
}
netROC <- function(case_dir,control_dir,marker,metadata,plot.roc=TRUE,train.num=20,
                   pair_by=c("auto","position"),seed=NULL,ntree=1000L,cv_repeats=5L) {
  pair_by <- match.arg(pair_by)
  for(v in c(train.num,ntree,cv_repeats)) if(!is.finite(v)||v<1||v!=as.integer(v)) stop("train.num, ntree, cv_repeats must be positive integers")
  if(!is.null(seed)) set.seed(seed)
  prep <- .nm_roc_inputs(case_dir,control_dir,marker,metadata,pair_by)
  selected <- character(); predictions <- list()
  for (i in seq_along(prep$studies)) {
    s <- prep$studies[[i]]
    x <- s$x; y <- s$y
    per_repeat <- vector("list",train.num)
    for (j in seq_len(train.num)) {
      # Stratified holdout; feature ranking and subset selection use training data only.
      train <- unlist(lapply(levels(y),function(g) {
        ids <- which(y==g)
        sample(ids, max(2L,min(length(ids)-1L,floor(0.7*length(ids)))))
      }),use.names=FALSE)
      test <- setdiff(seq_len(nrow(x)),train)
      tr <- x[train,,drop=FALSE]; yt <- y[train]
      keep <- apply(tr,2L,stats::sd)>0
      if(!any(keep)) stop("All markers constant in a training split: ",s$id)
      tr <- tr[,keep,drop=FALSE]
      fit <- randomForest::randomForest(x=tr,y=yt,ntree=ntree,importance=TRUE)
      imp <- randomForest::importance(fit,type=1)
      rank <- rownames(imp)[order(imp[,1],decreasing=TRUE,na.last=TRUE)]
      if(ncol(tr)==1L) n <- 1L else {
        folds <- min(10L,min(table(yt)))
        cv <- replicate(cv_repeats,randomForest::rfcv(tr,yt,cv.fold=folds,step=1.5,ntree=ntree)$error.cv,simplify=FALSE)
        common <- Reduce(intersect,lapply(cv,names))
        if(!length(common)) stop("No common CV subset sizes")
        err <- vapply(common,function(k) mean(vapply(cv,function(z) unname(z[k]),numeric(1))),numeric(1))
        if(!any(is.finite(err))) stop("All CV errors non-finite")
        n <- min(as.integer(names(err)[which(err==min(err[is.finite(err)]))]))
      }
      ids <- utils::head(rank,n)
      fit <- randomForest::randomForest(x=tr[,ids,drop=FALSE],y=yt,ntree=ntree)
      prob <- stats::predict(fit,x[test,ids,drop=FALSE],type="prob")[,"disease"]
      if(any(!is.finite(prob))) stop("Non-finite holdout probabilities in study ",s$id)
      selected <- c(selected,ids)
      per_repeat[[j]] <- data.frame(sample_id=rownames(x)[test],study=s$id,
        actual=as.integer(y[test]=="disease"),prob=as.numeric(prob),stringsAsFactors=FALSE)
    }
    pred <- do.call(rbind,per_repeat)
    # Every repeat contributes. Average predictions only when each sample
    # was held out; do not choose the split with the best test-set AUC.
    averaged <- stats::aggregate(prob~sample_id+study+actual,data=pred,FUN=mean)
    averaged$weight <- 1/nrow(averaged)
    predictions[[i]] <- averaged
  }
  scored <- do.call(rbind,predictions)
  tp <- WeightedROC::WeightedROC(scored$prob,scored$actual,scored$weight)
  auc <- WeightedROC::WeightedAUC(tp)
  if(plot.roc) {
    p <- ggplot2::ggplot(tp,ggplot2::aes(FPR,TPR))+
      ggplot2::geom_path()+ggplot2::coord_equal()+
      ggplot2::annotate("text",x=.75,y=.15,label=paste("AUC =",round(auc,2)))+
      ggplot2::labs(x="False positive fraction",y="True positive fraction")+ggplot2::theme_bw()
    ggplot2::ggsave("NetMoss_ROC.pdf",p)
  }
  markers <- prep$markers[match(unique(selected),prep$markers$Name),,drop=FALSE]
  markers <- markers[order(markers$NetMoss_Score,decreasing=TRUE,na.last=TRUE),,drop=FALSE]
  ans <- list(tp[,c(3,1,2),drop=FALSE],markers)
  attr(ans,"heldout_predictions") <- scored
  attr(ans,"auc") <- auc
  attr(ans,"validation_note") <- "Repeated internal stratified holdout; equal total study weights; not independent external validation."
  ans
}
