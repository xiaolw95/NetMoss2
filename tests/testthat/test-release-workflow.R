test_that("bundled multiple studies are all integrated", {
  result <- NetMoss(
    test_path("case_dir"), test_path("control_dir"),
    test_path("net_case_dir"), test_path("net_control_dir"))
  expect_length(result, 5)
  expect_s3_class(result[[1]], "data.frame")
  expect_equal(dim(result[[2]]), c(193L,193L))
  expect_equal(dim(result[[3]]), c(193L,193L))
  expect_equal(ncol(result[[4]])-1L, 67L)
  expect_equal(ncol(result[[5]])-1L, 55L)
  expect_true(all(is.finite(result[[2]])))
  expect_true(all(is.finite(result[[3]])))
  expect_identical(dimnames(result[[2]]),dimnames(result[[3]]))
})
test_that("SparCC and plotting run through the public installed API", {
  skip_if_not_installed("rsparcc")
  local_run <- function() {
    start <- getwd()
    root <- tempfile("netmoss-release-")
    dir.create(root); setwd(root)
    on.exit({setwd(start);unlink(root,recursive=TRUE)},add=TRUE)
    set.seed(2026)
    counts <- function(p) matrix(stats::rpois(12*30,20)+1L,12,30,
      dimnames=list(paste0("Taxon",1:12),paste0(p,1:30)))
    d <- counts("d"); h <- counts("h")
    out <- netBuild(d,h,method="sparcc")
    g <- getNetwork(d,h,out$case,out$control)
    expect_true(all(is.finite(g[[1]])))
    expect_true(all(is.finite(g[[2]])))
    expect_equal(g[[1]],t(g[[1]]))
    expect_equal(g[[2]],t(g[[2]]))
    scores <- data.frame(taxon_names=rownames(d)[1:3],
      NetMoss_Score=c(.9,.7,.4),p.val=c(.01,.02,.03),p.adj=c(.03,.04,.05))
    netPlot(c(list(scores),g),num.top=100,num.score=100,e.th=1)
    expect_true(file.exists("NetMoss_score.pdf"))
    expect_true(file.exists("NetMoss_network.pdf"))
  }
  local_run()
})

test_that("module 1 and module 10 are matched exactly", {
  taxa <- paste0("tax",1:8)
  ctrl <- rep(c(1,1,10,10),each=2)
  case <- rep(c(1,2,1,2),each=2)
  set.seed(42)
  delta <- matrix(stats::runif(64,-.15,.15),8)
  delta <- (delta+t(delta))/2
  diag(delta) <- 0
  dm <- matrix(.5,8,8); diag(dm) <- 0
  dn <- dm+delta
  dimnames(dm) <- dimnames(dn) <- list(taxa,taxa)
  raw <- vapply(seq_len(8),function(i) {
    mean(delta[i,ctrl==ctrl[i]&case!=case[i]]) -
      mean(delta[i,case==case[i]&ctrl!=ctrl[i]])
  },numeric(1))
  group <- interaction(ctrl,case)
  scaled <- ave(raw,group,FUN=function(x) (x-min(x))/(max(x)-min(x)))
  expect_true(all(is.finite(scaled)))
  net <- 1-dm; other <- 1-dn
  scored <- suppressWarnings(NetzGO(net,other,dm,dn,ctrl,case,scaled=FALSE))
  expect_setequal(as.character(scored$taxon_names),taxa[scaled>0])
  expect_equal(unname(scored$NetMoss_Score),unname(scaled[match(scored$taxon_names,taxa)]))
})
