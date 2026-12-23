#' @title Dividing Modules.
#' @description This is a function to divide integrated networks into different modules.
#'
#' @param case_union a matrix of integrated diseased network.
#' @param control_union a matrix of integrated healthy network.
#' @param deepSplit numerical. For method "hybrid", can be either logical or integer in the range 0 to 4. For method "tree", must be logical. In both cases, provides a rough control over sensitivity to cluster splitting. The higher the value (or if TRUE), the more and smaller clusters will be produced. For the "hybrid" method, a finer control can be achieved via maxCoreScatter and minGap below.
#' @param minModuleSize numerical. Minimum module size. Set to 20 by default.
#' @param soft_pow numerical. Soft power for module division. Set to 5 by default.
#'
#' @return divided modules.
#' @export
#' @importFrom WGCNA TOMsimilarity
#' @importFrom stats as.dist hclust
#'
#' @examples
#' data(testData)
#' netAll = getNetwork(case_dir = mydata[[1]],
#'      control_dir = mydata[[2]],
#'      net_case_dir = mydata[[3]],
#'      net_control_dir = mydata[[4]])
#' modAll = divModule(netAll[[1]], netAll[[2]])
#'
divModule <-
  function(case_union,
           control_union,
           deepSplit = 4,
           minModuleSize = 20,
           soft_pow = 5) {
    message ("dividing modules...")
    if (!is.matrix(case_union)||!is.matrix(control_union)||nrow(case_union)<2L ||
        !identical(dimnames(case_union),dimnames(control_union)) ||
        any(!is.finite(case_union)) || any(!is.finite(control_union)))
      stop("case_union and control_union must be aligned finite matrices")
    if (!is.numeric(soft_pow)||length(soft_pow)!=1L||!is.finite(soft_pow)||soft_pow<=0)
      stop("soft_pow must be a positive finite number")
    if (!is.numeric(minModuleSize)||length(minModuleSize)!=1L||!is.finite(minModuleSize)||minModuleSize<1)
      stop("minModuleSize must be a positive number")

    adj_control <- as.matrix(0.5 + 0.5 * control_union)
    adj_case <- as.matrix(0.5 + 0.5 * case_union)

    pow_adjacency <- function(mat, pow) {
      mat_soft <- mat
      for (i in 1:nrow(mat)) {
        for (j in 1:ncol(mat)) {
          mat_soft[i, j] <- mat[i, j] ^ pow
        }
      }
      return(mat_soft)
    }

    ##health network modularization
    for (i in 7) {
      soft_pow_control <- soft_pow
      adj_soft_control <-
        pow_adjacency(adj_control, soft_pow_control)
      TOM_control <- WGCNA::TOMsimilarity(adj_soft_control)
      dissTOM_control <- 1 - TOM_control
      # Call the hierarchical clustering function
      geneTree_control = hclust(as.dist(dissTOM_control), method = "average")

      minModuleSize = minModuleSize

      # Module identification using dynamic tree cut:
      dynamicMods_control = dynamicTreeCut::cutreeDynamic(
        dendro = geneTree_control,
        distM = dissTOM_control,
        deepSplit = deepSplit,
        pamRespectsDendro = FALSE,
        minClusterSize = minModuleSize
      )

      print(table(dynamicMods_control))
      dynamicColors_control = WGCNA::labels2colors(dynamicMods_control)
    }
    ##disease network modularization
    for (i in 7) {
      soft_pow_case <- soft_pow
      adj_soft_case <- pow_adjacency(adj_case, soft_pow_case)
      TOM_case <- WGCNA::TOMsimilarity(adj_soft_case)
      dissTOM_case <- 1 - TOM_case
      # Call the hierarchical clustering function
      geneTree_case = hclust(as.dist(dissTOM_case), method = "average")

      # We like large modules, so we set the minimum module size relatively high:
      minModuleSize = minModuleSize

      # Module identification using dynamic tree cut:
      dynamicMods_case = dynamicTreeCut::cutreeDynamic(
        dendro = geneTree_case,
        distM = dissTOM_case,
        deepSplit = deepSplit,
        pamRespectsDendro = FALSE,
        minClusterSize = minModuleSize
      )

      print(table(dynamicMods_case))
      dynamicColors_case = WGCNA::labels2colors(dynamicMods_case)
    }

    modDivision = list(dissTOM_case,
                       dissTOM_control,
                       dynamicMods_case,
                       dynamicMods_control)

    return(modDivision)

  }
