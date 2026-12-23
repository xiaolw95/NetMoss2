#' @title Calculating NetMoss Score
#' @description This is a function to calculate NetMoss score for each bacterium.
#'
#' @param control_mat a matrix of integrated healthy network.
#' @param case_mat a matrix of integrated diseased network.
#' @param control_dist a distance matrix among healthy models.
#' @param case_dist a distance matrix among diseased models.
#' @param control_mod module division of each microbe in healthy network.
#' @param case_mod module division of each microbe diseased network
#' @param scaled logical.If TURE then the NetMoss score are scaled.
#'
#' @return NetMoss score and module division results of each bacterium.
#' @export
#' @importFrom stats as.dist hclust p.adjust predict wilcox.test
#'
#' @examples
#' data(testData)
#' netAll = getNetwork(case_dir = mydata[[1]],
#'      control_dir = mydata[[2]],
#'      net_case_dir = mydata[[3]],
#'      net_control_dir = mydata[[4]])
#' modAll = divModule(netAll[[1]], netAll[[2]])
#' nodes_result = NetzGO(control_mat = netAll[[2]], case_mat = netAll[[1]],
#'     control_dist = modAll[[2]], case_dist = modAll[[1]],
#'     control_mod = as.numeric(modAll[[4]]), case_mod = as.numeric(modAll[[3]]))
#'
NetzGO <-
  function(control_mat,
           case_mat,
           control_dist,
           case_dist,
           control_mod,
           case_mod,
           scaled = TRUE) {
    taxa <- rownames(control_mat)
    if (!length(taxa) || !identical(taxa,rownames(case_mat)) ||
        !identical(taxa,colnames(control_mat)) || !identical(taxa,colnames(case_mat)))
      stop("Network matrices must be aligned by taxon before scoring")
    if (!identical(dim(control_mat),dim(control_dist)) || !identical(dim(case_mat),dim(case_dist)) ||
        length(control_mod)!=length(taxa) || length(case_mod)!=length(taxa) ||
        anyNA(control_mod) || anyNA(case_mod) || any(!is.finite(control_dist)) || any(!is.finite(case_dist)))
      stop("Invalid distance matrix or module assignment")
    for(m in list(control_dist,case_dist))
      if ((!is.null(rownames(m))&&!identical(rownames(m),taxa)) ||
          (!is.null(colnames(m))&&!identical(colnames(m),taxa)))
        stop("Distance matrix taxon order differs from network order")
    scale_safe <- function(x) {
      span <- max(x)-min(x)
      if (span==0) return(x*0)
      (x-min(x))/span
    }
    if (scaled) {
      message ("distance matrix scaled")
      control_dist_scaled <-
        scale_safe(control_dist)
      case_dist_scaled <-
        scale_safe(case_dist)
      control_dist <- control_dist_scaled
      case_dist <- case_dist_scaled
    }

    dynamicMods_inter <-
      paste("control_mod_", control_mod, "-", "case_mod_", case_mod, sep = "")
    dynamicMods_inter_names <- names(table(dynamicMods_inter))

    taxon_names <- rownames(control_mat)
    nodes <-
      data.frame(taxon_names, control_mod, case_mod, dynamicMods_inter)
    nodes$taxon_names <- as.character(nodes$taxon_names)
    nodes$control.degree <- rowSums(control_mat) - 1
    nodes$case.degree <- rowSums(case_mat) - 1

    dynamicMods_control_names <-
      as.numeric(names(table(control_mod)))
    dynamicMods_case_names <- as.numeric(names(table(case_mod)))

    nodes$control.mod.degree <- NA
    nodes$case.mod.degree <- NA
    for (i in dynamicMods_control_names) {
      row_num <- which(control_mod == i)
      col_num <- which(control_mod == i)
      nodes$control.mod.degree[row_num] <-
        rowSums(control_mat[row_num, col_num, drop=FALSE]) - 1 - rowSums(control_mat[row_num,-col_num, drop=FALSE])
    }

    for (i in dynamicMods_case_names) {
      row_num <- which(case_mod == i)
      col_num <- which(case_mod == i)
      nodes$case.mod.degree[row_num] <-
        rowSums(case_mat[row_num, col_num, drop=FALSE]) - 1 - rowSums(case_mat[row_num,-col_num, drop=FALSE])
    }

    nodes$diff.mod.degree <- scale_safe(nodes$case.mod.degree)-scale_safe(nodes$control.mod.degree)
    nodes$diff.mod.degree.abs <- abs(nodes$diff.mod.degree)

    control.nodes.to.mods.dist <-
      as.data.frame(matrix(
        nrow = length(taxon_names),
        ncol = length(dynamicMods_inter_names),
        NA
      ))
    rownames(control.nodes.to.mods.dist) <- taxon_names
    colnames(control.nodes.to.mods.dist) <- dynamicMods_inter_names
    case.nodes.to.mods.dist <- control.nodes.to.mods.dist

    nodes$netzgo <- 0
    for (i in dynamicMods_inter_names) {
      row_num <- which(dynamicMods_inter == i)
      for (j in row_num) {
        for (l in dynamicMods_inter_names) {
          col_num <- which(dynamicMods_inter == l)
          control.nodes.to.mods.dist[j, l] <-
            mean(control_dist[j, col_num])
          case.nodes.to.mods.dist[j, l] <-
            mean(case_dist[j, col_num])
        }
      }
    }
    diff.nodes.to.modes.dist <-
      case.nodes.to.mods.dist - control.nodes.to.mods.dist

    for (i in dynamicMods_inter_names) {
      target_num <- which(dynamicMods_inter == i)
      target_control_mod <- strsplit(i, "-")[[1]][1]
      target_case_mod <- strsplit(i, "-")[[1]][2]

      case_mod_names <-
        dynamicMods_inter_names[vapply(strsplit(dynamicMods_inter_names, "-", fixed=TRUE),function(x) x[1]==target_control_mod,logical(1))]
      case_mod_names <- setdiff(case_mod_names, i)
      control_mod_names <-
        dynamicMods_inter_names[vapply(strsplit(dynamicMods_inter_names, "-", fixed=TRUE),function(x) x[2]==target_case_mod,logical(1))]
      control_mod_names <- setdiff(control_mod_names, i)

      for (j in case_mod_names) {
        nodes$netzgo[target_num] <-
          nodes$netzgo[target_num] + diff.nodes.to.modes.dist[target_num, dynamicMods_inter_names %in% j]
      }
      for (k in control_mod_names) {
        nodes$netzgo[target_num] <-
          nodes$netzgo[target_num] - diff.nodes.to.modes.dist[target_num, dynamicMods_inter_names %in% k]
      }
    }
    nodes$netzgo.scale <- NA
    for (i in names(table(dynamicMods_inter))) {
      target_num <- which(nodes$dynamicMods_inter == i)
      for (j in target_num) {
        span <- max(nodes$netzgo[target_num])-min(nodes$netzgo[target_num])
        nodes$netzgo.scale[j] <- if(span>0) (nodes$netzgo[j]-min(nodes$netzgo[target_num]))/span else NA_real_
      }
    }
    if (length(which(is.na(nodes$netzgo.scale))) != 0)
    {
      nodes = nodes[-which(is.na(nodes$netzgo.scale)), ]
    }



    nodes = nodes[, c("taxon_names",
                      "netzgo.scale")]
    colnames(nodes) = c("taxon_names",
                        "NetMoss_Score")

    #####p value
    p.table = data.frame()
    for (i in 1:nrow(case_mat))
    {
      ttax = rownames(case_mat)[i]
      p.table[i, 1] = ttax
      p.table[i, 2] = wilcox.test(case_dist[i, ], control_dist[i, ])$p.value
    }

    colnames(p.table) = c("taxon_names", "pvalue")
    rownames(nodes) = nodes$taxon_names
    p.table$score = nodes[as.character(p.table$taxon_names), "NetMoss_Score"]

    p.table$p.adj = p.adjust(p.table$pvalue, method = "BH")
    rownames(p.table) = p.table$taxon_names

    nodes$p.val = p.table[as.character(nodes$taxon_names), "pvalue"]
    nodes$p.adj = p.table[as.character(nodes$taxon_names), "p.adj"]

    nodes = nodes[which(nodes$NetMoss_Score > 0),]

    if (nrow(nodes) == 0)
    {
      warning("No positive finite NetMoss scores identified",call.=FALSE)
      return(nodes)
    }else
    {
      return(nodes)
    }

  }
