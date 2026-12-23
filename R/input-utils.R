# Shared validation for public input APIs; names are biological identifiers,
# not syntactic R names. No implicit taxon aggregation or sample collapsing.
.nm_stop <- function(label, text) stop(label, ": ", text, call. = FALSE)
.nm_ids <- function(x, label) {
  x <- as.character(x)
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(x))))
    .nm_stop(label, "missing or blank identifiers")
  if (anyDuplicated(x))
    .nm_stop(label, paste("duplicate identifiers:", paste(utils::head(unique(x[duplicated(x)]), 6), collapse=", ")))
  if (any(grepl("[\t\r\n]", x)))
    .nm_stop(label, "identifiers cannot contain tabs or line breaks")
  x
}
.nm_table <- function(path, sep=NULL) {
  label <- path
  if (!file.exists(path) || dir.exists(path)) .nm_stop(label, "not a readable file")
  if (grepl("\\.(xlsx?|xlsm|rds|rda|rdata)$",path,ignore.case=TRUE))
    .nm_stop(label,"unsupported binary input; export as CSV/TSV or supply an in-memory table")
  if (is.null(sep)) {
    # Detect TSV and CSV (including a comma-separated .txt). Quoting is
    # honoured by read.table below; tabs take precedence over commas.
    con <- if (grepl("\\.gz$", path, ignore.case=TRUE)) gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con), add=TRUE)
    header <- readLines(con, n=1L, warn=FALSE)
    if (!length(header)) .nm_stop(label, "empty file")
    sep <- if (grepl("\t", header, fixed=TRUE)) "\t" else if (grepl(",",header,fixed=TRUE)) "," else ""
  }
  # row.names=NULL retains implicit rowname fields; colClasses=character
  # preserves identifiers like 001; names are never make.names()-modified.
  tryCatch(utils::read.table(path, header=TRUE, sep=sep, row.names=NULL,
    check.names=FALSE, stringsAsFactors=FALSE, colClasses="character",
    comment.char="", quote="\"", na.strings=c("", "NA"), fill=FALSE,
    fileEncoding="UTF-8-BOM"),
    error=function(e) .nm_stop(label, conditionMessage(e)))
}
.nm_matrix <- function(x, label, kind=c("abundance","network"),
                       id_col=NULL, symmetry="error") {
  kind <- match.arg(kind)
  if (!(is.matrix(x) || is.data.frame(x))) .nm_stop(label, "expected a matrix or data.frame")
  if (!nrow(x) || !ncol(x)) .nm_stop(label, "empty table")
  # Explicit rownames take precedence; a default data.frame row sequence
  # indicates the first column is the ID, not a sample.
  rn <- rownames(x)
  explicit <- !is.null(rn) &&
    !(is.data.frame(x) && .row_names_info(x, 1L) < 0L)
  if (is.null(id_col) && !explicit) id_col <- 1L
  if (is.null(id_col) && explicit && is.data.frame(x) && ncol(x)>1L &&
      (kind!="network" || ncol(x)==nrow(x)+1L) &&
      !is.numeric(x[,1L,drop=TRUE]) &&
      identical(as.character(x[,1L,drop=TRUE]),as.character(rn))) id_col <- 1L
  if (is.null(id_col) && explicit && is.data.frame(x) &&
      tolower(colnames(x)[1]) %in% c("x","taxon","taxon_names","taxon_id","id","genus","species","feature") &&
      (kind!="network" || ncol(x)==nrow(x)+1L) &&
      !is.numeric(x[,1L,drop=TRUE])) {
    id <- .nm_ids(x[,1L,drop=TRUE],paste(label,"taxon IDs"))
    if(!identical(id,as.character(rn))) .nm_stop(label,"explicit rownames and ID column disagree")
    id_col <- 1L
  }
  if (!is.null(id_col)) {
    j <- if (is.character(id_col)) match(id_col,colnames(x)) else id_col
    if (length(j)!=1L || is.na(j) || j!=as.integer(j) || j<1L || j>ncol(x))
      .nm_stop(label, "invalid ID column")
    rn <- x[,j,drop=TRUE]
    x <- x[,-j,drop=FALSE]
  }
  rn <- .nm_ids(rn,paste(label,"taxon IDs"))
  cn <- .nm_ids(colnames(x),paste(label,if(kind=="network") "column taxon IDs" else "sample IDs"))
  raw <- as.matrix(x)
  if (!ncol(raw)) .nm_stop(label,"no numeric columns")
  vals <- suppressWarnings(as.numeric(raw))
  if (any(!is.finite(vals))) {
    pos <- which(!is.finite(vals))[1L]
    ij <- arrayInd(pos, dim(raw))
    .nm_stop(label, sprintf("non-numeric, missing or non-finite value at taxon %s, column %s", rn[ij[1L]],cn[ij[2L]]))
  }
  m <- matrix(vals,nrow=nrow(raw),dimnames=list(rn,cn))
  if (kind=="abundance") {
    if (any(m<0)) .nm_stop(label,"abundance cannot be negative")
  } else {
    if (nrow(m)!=ncol(m)) .nm_stop(label,"network must be square")
    if (!setequal(rn,cn)) {
      # Older read.table defaults sanitized spaces/punctuation in columns.
      converted <- make.names(rn,unique=FALSE)
      if (!anyDuplicated(converted) && setequal(converted,cn)) {
        colnames(m) <- rn[match(cn,converted)]
        warning(label,": restored uniquely matched make.names()-converted column IDs",call.=FALSE)
      } else .nm_stop(label,"network row and column taxon IDs do not match unambiguously")
    }
    m <- m[,rn,drop=FALSE]
    if (any(abs(m)>1+1e-10)) .nm_stop(label,"network weights must be between -1 and 1")
    m[m>1] <- 1; m[m< -1] <- -1
    if (max(abs(m-t(m)))>1e-8) {
      if (symmetry=="error") .nm_stop(label,"asymmetric network; use symmetry='conservative' explicitly for legacy Pearson masks")
      # Only accept asymmetry explaining one direction zero; reject
      # contradictory nonzero weights rather than invent an edge.
      conflict <- m!=0 & t(m)!=0 & abs(m-t(m))>1e-8
      if (any(conflict)) .nm_stop(label,"conflicting nonzero directed edge weights")
      m[m==0 | t(m)==0] <- 0
      warning(label, ": asymmetric mask made conservative (edge must pass both directions)",call.=FALSE)
    }
    m <- (m+t(m))/2
    # adjacency inputs may have diagonal 0; integration always uses self=1
    diag(m) <- 1
  }
  m
}

.nm_files <- function(path, label) {
  path <- normalizePath(path,winslash="/",mustWork=TRUE)
  candidates <- list.files(path,full.names=TRUE,all.files=FALSE)
  candidates <- candidates[!dir.exists(candidates)]
  keep <- grepl("\\.(txt|tsv|tab|csv)(\\.gz)?$",candidates,ignore.case=TRUE)
  if (any(!keep)) warning(label,": ignoring non-table files: ",paste(basename(candidates[!keep]),collapse=", "),call.=FALSE)
  files <- candidates[keep & basename(candidates)!="netmoss_manifest.tsv"]
  if (!length(files)) .nm_stop(label,"no .txt/.tsv/.tab/.csv tables in directory")
  sort(files,method="radix")
}
.nm_stem <- function(path) sub("\\.(txt|tsv|tab|csv)(\\.gz)?$","",basename(path),ignore.case=TRUE)
.nm_input <- function(x,label,kind="abundance",symmetry="error") {
  directory <- is.character(x) && length(x)==1L && !is.na(x) && dir.exists(x)
  from_dir <- if (directory) normalizePath(x,winslash="/",mustWork=TRUE) else NULL
  if (directory) x <- .nm_files(x,label)
  if (is.matrix(x) || is.data.frame(x)) x <- list(x)
  if (is.character(x)) x <- as.list(x)
  if (!is.list(x) || !length(x)) .nm_stop(label,"expected a table, path, directory or list of tables/paths")
  names_given <- !is.null(names(x)) && all(!is.na(names(x)) & nzchar(names(x)))
  if (!is.null(names(x)) && !names_given) .nm_stop(label,"provide either all study names or none")
  paths <- vapply(x,function(y) is.character(y)&&length(y)==1L,logical(1))
  ids <- if (names_given) names(x) else if(all(paths)) vapply(x,.nm_stem,character(1)) else paste0("study",seq_along(x))
  ids <- .nm_ids(ids,paste(label,"study IDs"))
  source <- rep(NA_character_,length(x))
  mats <- lapply(seq_along(x),function(i) {
    obj <- x[[i]]
    if (paths[i]) {
      if (is.na(obj) || !file.exists(obj) || dir.exists(obj)) .nm_stop(label,paste("invalid file:",obj))
      source[i] <<- normalizePath(obj,winslash="/",mustWork=TRUE)
      obj <- .nm_table(source[i])
      return(.nm_matrix(obj,source[i],kind,id_col=1L,symmetry=symmetry))
    }
    .nm_matrix(obj,paste(label,ids[i]),kind,symmetry=symmetry)
  })
  names(mats) <- ids
  list(mats=mats, ids=ids, paths=source, dir=from_dir, named=names_given,
       explicit=!directory)
}
.nm_pair <- function(a,b,label,pair_by="auto") {
  n <- length(a$mats)
  if (n!=length(b$mats)) .nm_stop(label,"different number of studies")
  if (n==1L) {
    if (a$named && b$named && !identical(a$ids,b$ids) && pair_by!="position")
      .nm_stop(label,"explicit study IDs differ")
    return(1L)
  }
  if (setequal(a$ids,b$ids)) return(match(a$ids,b$ids))
  # NetMoss-generated names for legacy datasets (d_study1 vs d_study_net1).
  # Only use exact recognized numeric series; no arbitrary filename guessing.
  key <- function(s) {
    ok <- grepl("^[dh]_study(_net)?[0-9]+$",s)
    if (!all(ok)) return(NULL)
    sub("^[dh]_study(_net)?","",s)
  }
  ka <- key(a$ids); kb <- key(b$ids)
  if (!is.null(ka)&&!is.null(kb)&&!anyDuplicated(ka)&&!anyDuplicated(kb)&&setequal(ka,kb))
    return(match(ka,kb))
  if (pair_by=="position" || (a$explicit && b$explicit && !a$named && !b$named)) {
    warning(label,": pairing studies by explicit input order",call.=FALSE)
    return(seq_len(n))
  }
  .nm_stop(label,"cannot match study IDs; use named lists or pair_by='position' only after verifying order")
}
.nm_manifest <- function(a,b) {
  if (is.null(b$dir)) return(NULL)
  f <- file.path(b$dir,"netmoss_manifest.tsv")
  if (!file.exists(f)) return(NULL)
  m <- utils::read.delim(f,check.names=FALSE,stringsAsFactors=FALSE,colClasses="character",na.strings=NULL)
  if (!all(c("study_id","network_file","n_samples") %in% names(m))) .nm_stop(f,"invalid manifest")
  ix <- match(basename(b$paths),.nm_ids(m$network_file,paste(f,"network files")))
  if (anyNA(ix) || nrow(m)!=length(b$mats)) .nm_stop(f,"manifest and directory differ; remove stale files or rebuild in a clean output directory")
  b$ids <- .nm_ids(m$study_id[ix],paste(f,"study IDs"))
  b$named <- TRUE
  numeric_counts <- suppressWarnings(as.numeric(m$n_samples[ix]))
  if(any(!is.finite(numeric_counts)) || any(numeric_counts<1 | numeric_counts!=floor(numeric_counts)))
    .nm_stop(f,"invalid sample counts in manifest")
  b$sample_counts <- numeric_counts
  if ("input_md5" %in% names(m)) b$input_md5 <- m$input_md5[ix]
  if ("network_md5" %in% names(m)) {
    expected <- m$network_md5[ix]
    actual <- unname(tools::md5sum(b$paths))
    if (anyNA(actual) || anyNA(expected) || any(expected != actual))
      .nm_stop(f,"network files differ from the manifest; rebuild or use verified external networks")
  }
  b
}
.nm_join_abundance <- function(mats,label) {
  ids <- unique(unlist(lapply(mats,rownames),use.names=FALSE))
  sample_ids <- .nm_ids(unlist(lapply(mats,colnames),use.names=FALSE),paste(label,"combined sample IDs"))
  ans <- matrix(0,length(ids),length(sample_ids),dimnames=list(ids,sample_ids))
  for (m in mats) ans[rownames(m),colnames(m)] <- m
  ans
}
.nm_abundance_df <- function(m) data.frame(X=rownames(m),m,check.names=FALSE,stringsAsFactors=FALSE,row.names=rownames(m))
.nm_align <- function(m, taxa) {
  out <- matrix(0,length(taxa),length(taxa),dimnames=list(taxa,taxa))
  out[rownames(m),colnames(m)] <- m
  diag(out) <- 1
  out
}

.nm_file_hash <- function(paths) {
  ans <- rep("",length(paths))
  ok <- !is.na(paths)
  if(any(ok)) {
    sums <- unname(tools::md5sum(paths[ok]))
    if(anyNA(sums)) stop("Failed to checksum input tables",call.=FALSE)
    ans[ok] <- sums
  }
  ans
}
