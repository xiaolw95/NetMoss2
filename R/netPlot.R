#' @title Network plot.
#' @description This is a function to plot combined networks.
#'
#' @param result the result list of NetMoss.
#' @param num.top numeric. The number of top taxon to be highlighted in the paired networks.
#' @param num.score numeric. The number of taxon to be plotted in the NetMoss score barplot and point plot.
#' @param e.th numeric. The threshold of microbial correlations in the networks. Edges greater than this threshold are shown in the networks.
#' @param nodeSize numeric. The size of nodes in the networks.
#' @param nodeDize numeric. The size of nodes in the networks. The larger the value, the greater the difference in the size of the nodes.
#' @param edgeSize numeric. The size of edges in the networks.
#' @param edgeDize numeric. The size of edges in the networks. The larger the value, the greater the difference in the size of the edges
#' @param arrowSize numeric. The size of arrow in the networks.
#' @param my.layout the layout of network.
#' @param my.label logic. If TRUE then the label of the nodes will be plotted.
#'
#' @return case and control networks
#' @export
#' @importFrom grDevices dev.off pdf
#' @importFrom graphics legend par plot title
#'
#' @examples
#' data(testData)
#' nodes_result = NetMoss(case_dir = mydata[[1]],
#'      control_dir = mydata[[2]],
#'      net_case_dir = mydata[[3]],
#'      net_control_dir = mydata[[4]])
#' netPlot(nodes_result)
#'
#'
netPlot <- function(result,num.top=5,num.score=30,e.th=0.4,
                    nodeSize=2,nodeDize=1.2,edgeSize=0.2,edgeDize=0.3,
                    arrowSize=0,my.layout=igraph::layout_as_star,my.label=TRUE) {
  if (!is.list(result)||length(result)<5L) stop("result must be the five-part NetMoss result")
  nodes <- result[[1L]]
  if(!is.data.frame(nodes)||!all(c("taxon_names","NetMoss_Score","p.adj") %in% names(nodes))) stop("Invalid NetMoss score table")
  if(!nrow(nodes)) {warning("No NetMoss scores to plot",call.=FALSE);return(invisible(NULL))}
  for(v in c(num.top,num.score)) if(!is.finite(v)||v<1||v!=as.integer(v)) stop("num.top and num.score must be positive integers")
  if(!is.numeric(e.th)||length(e.th)!=1L||!is.finite(e.th)||e.th<0||e.th>1) stop("e.th must be between 0 and 1")
  .nm_ids(nodes$taxon_names,"score taxon IDs")
  d <- .nm_matrix(result[[4L]],"case abundance")
  h <- .nm_matrix(result[[5L]],"control abundance")
  dnet <- .nm_matrix(result[[2L]],"case network","network")
  hnet <- .nm_matrix(result[[3L]],"control network","network")
  taxa <- as.character(nodes$taxon_names)
  if(!all(taxa %in% rownames(d))||!all(taxa %in% rownames(h))||
     !all(taxa %in% rownames(dnet))||!all(taxa %in% rownames(hnet)))
    stop("Score taxa missing from abundance or network input")
  nodes <- nodes[order(nodes$NetMoss_Score,decreasing=TRUE),,drop=FALSE]
  top <- utils::head(as.character(nodes$taxon_names),num.top)
  pl <- utils::head(nodes,num.score)
  tx <- as.character(pl$taxon_names)
  pl$FC <- log2((rowMeans(d[tx,,drop=FALSE])+1)/(rowMeans(h[tx,,drop=FALSE])+1))
  pl$type <- ifelse(pl$FC<0,"Enriched in control","Enriched in case")
  pl$taxon_names <- factor(tx,levels=rev(tx))
  p1 <- ggplot2::ggplot(pl,ggplot2::aes(taxon_names,NetMoss_Score,color=p.adj))+
    ggplot2::scale_colour_distiller(palette="Spectral")+
    ggplot2::geom_col(width=.03,fill="black")+ggplot2::geom_point(size=4)+
    ggplot2::coord_flip()+ggplot2::theme_bw()+ggplot2::labs(y="NetMoss score",x=paste0("Top ",nrow(pl)," bacteria"))
  p2 <- ggplot2::ggplot(pl,ggplot2::aes(taxon_names,FC,color=type))+
    ggplot2::geom_point(size=4)+ggplot2::coord_flip()+ggplot2::theme_bw()+
    ggplot2::geom_hline(yintercept=0)+ggplot2::labs(x="",y="Log2(FC)")+
    ggplot2::theme(axis.text.y=ggplot2::element_blank(),axis.ticks.y=ggplot2::element_blank())
  pp <- ggpubr::ggarrange(p1,p2,ncol=2,nrow=1,widths=c(1,.5),align="h")
  ggplot2::ggsave("NetMoss_score.pdf",pp)
  make_graph <- function(m) {
    ij <- which(lower.tri(m)&abs(m)>e.th,arr.ind=TRUE)
    edges <- data.frame(from=rownames(m)[ij[,1]],to=colnames(m)[ij[,2]],value=m[ij],stringsAsFactors=FALSE)
    # Keep top taxa as isolated nodes even if no edges clear the threshold.
    ids <- unique(c(edges$from,edges$to,intersect(top,rownames(m))))
    weights <- nodes$NetMoss_Score[match(ids,nodes$taxon_names)]
    weights[!is.finite(weights)] <- 0
    verts <- data.frame(name=ids,score=weights,stringsAsFactors=FALSE)
    g <- igraph::graph_from_data_frame(edges,directed=FALSE,vertices=verts)
    igraph::V(g)$size <- nodeSize+nodeDize*10*abs(weights)
    igraph::V(g)$color <- ifelse(ids %in% top,"#e57265","#8f8f8f")
    igraph::V(g)$label.cex <- ifelse(ids %in% top,1,.2)
    igraph::E(g)$color <- ifelse(edges$value<0,"#78a0c4","#e57265")
    igraph::E(g)$width <- edgeSize+edgeDize*3*ifelse(edges$from %in% top|edges$to %in% top,1,.1)
    g
  }
  g1 <- make_graph(dnet); g2 <- make_graph(hnet)
  grDevices::pdf("NetMoss_network.pdf",width=12,height=6)
  on.exit(grDevices::dev.off(),add=TRUE)
  graphics::par(mfrow=c(1,2))
  draw <- function(g,title) plot(g,layout=my.layout,vertex.label=if(my.label) igraph::V(g)$name else NA,edge.arrow.size=arrowSize,main=title)
  draw(g1,"case network");draw(g2,"control network")
  invisible(list(case=g1,control=g2,score=pp))
}
