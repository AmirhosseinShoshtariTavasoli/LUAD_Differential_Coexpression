# Step93D1 v2: corrected DGCA call; MetaDCN diagnostic only.
# No modification of installed packages. No native FDR interpretation.
# Run from phase 13; no real expression, no holdout, no installation.
# API: https://rdrr.io/github/metaOmics/MetaDCN/man/GeneNet.html
# https://rdrr.io/github/metaOmics/MetaDCN/man/SearchBM.html
# https://rdrr.io/github/metaOmics/MetaDCN/man/MetaDCN.html
# https://www.rdocumentation.org/packages/DGCA/versions/1.0.3/topics/ddcorAll
main <- function() {
  stopifnot(basename(getwd()) == 'phase 13', '--attest-development-only' %in% commandArgs(TRUE))
  out <- file.path(getwd(), 'Results', 'Step93', paste0('Step93D1_v2_Run_', format(Sys.time(), '%Y%m%dT%H%M%S'), '_', Sys.getpid()))
  stopifnot(!dir.exists(out))
  dir.create(out, recursive=TRUE)
  report <- file.path(out, 'Step93D1_v2_Runtime_Status.csv')
  results <- data.frame(Stage=character(), Status=character(), Detail=character(), Seconds=numeric(), stringsAsFactors=FALSE)
  record <- function(stage, status, detail, seconds=0) {
    results <<- rbind(results, data.frame(Stage=stage, Status=status, Detail=detail, Seconds=seconds))
    write.csv(results, report, row.names=FALSE)
    cat('\n', stage, ': ', status, ' | ', detail, '\n', sep='')
    flush.console()
  }
  run <- function(stage, fn) {
    start <- proc.time()[['elapsed']]
    tryCatch({
      obj <- fn()
      record(stage, 'PASS', paste('class:', paste(class(obj), collapse=',')), proc.time()[['elapsed']]-start)
      list(ok=TRUE, value=obj)
    }, error=function(e) {
      record(stage, 'ERROR', conditionMessage(e), proc.time()[['elapsed']]-start)
      list(ok=FALSE, value=NULL)
    })
  }
  for (p in c('DGCA','MetaDCN','genefilter','igraph','snow','snowfall')) {
    ok <- requireNamespace(p, quietly=TRUE)
    record(p, if(ok) 'PASS' else 'UNAVAILABLE', if(ok) as.character(packageVersion(p)) else 'Namespace not loadable')
  }
  writeLines(capture.output(sessionInfo()), file.path(out,'SessionInfo.txt'))
  # Independently sampled normal/case groups, deliberately strong signal for API test.
  set.seed(9322026)
  p <- 120L; genes <- sprintf('SIM%03d', seq_len(p)); blocks <- rep(seq_len(6), each=20)
  group <- function(n, case) {
    x <- matrix(rnorm(p*n), p, n)
    for (b in seq_len(6)) {
      idx <- which(blocks==b)
      rho <- if ((case && b<=3) || (!case && b>3)) 0.8 else 0.05
      x[idx,] <- sqrt(1-rho)*x[idx,,drop=FALSE] + sqrt(rho)*matrix(rep(rnorm(n), each=length(idx)), length(idx), n)
    }
    rownames(x) <- genes
    x + 5
  }
  sizes <- c(60L,57L)
  studies <- lapply(sizes, function(n) {x <- cbind(group(n,FALSE), group(n,TRUE)); colnames(x) <- sprintf('S%03d',seq_len(2*n)); x})
  labels <- lapply(sizes, function(n) rep(c('Normal','Tumor'), each=n))
  # Dummy pathway annotations independent of simulated truth; no biological inference.
  annotations <- setNames(lapply(seq_len(8), function(i) sample(genes, 25)), sprintf('Dummy%02d',seq_len(8)))
  for (i in seq_along(studies)) {
    local({
      k <- i
      if (!requireNamespace('DGCA',quietly=TRUE)) record(paste0('DGCA_COHORT_',k),'SKIPPED','Namespace missing') else {
        res <- run(paste0('DGCA_COHORT_',k), function() {
          des <- cbind(Normal=as.integer(labels[[k]]=='Normal'), Tumor=as.integer(labels[[k]]=='Tumor'))
          rownames(des) <- colnames(studies[[k]])
          d <- DGCA::ddcorAll(inputMat=studies[[k]], design=des, compare=c('Normal','Tumor'), corrType='pearson', nPairs='all', adjust='none', nPerms=0L, classify=FALSE, heatmapPlot=FALSE, verbose=FALSE, plotFdr=FALSE)
          stopifnot(is.data.frame(d), nrow(d)==choose(p,2))
          needed <- c('Gene1','Gene2','Normal_cor','Tumor_cor','zScoreDiff')
          stopifnot(all(needed %in% names(d)))
          i1 <- match(as.character(d$Gene1), genes); i2 <- match(as.character(d$Gene2), genes)
          stopifnot(!anyNA(i1), !anyNA(i2), all(i1 != i2),
                    length(unique(paste(pmin(i1,i2),pmax(i1,i2),sep=':')))==choose(p,2))
          rn <- cor(t(studies[[k]][,labels[[k]]=='Normal',drop=FALSE]))[cbind(i1,i2)]
          rt <- cor(t(studies[[k]][,labels[[k]]=='Tumor',drop=FALSE]))[cbind(i1,i2)]
          err <- max(abs(c(rn-d$Normal_cor,rt-d$Tumor_cor)))
          stopifnot(is.finite(err), err < 1e-8, all(is.finite(d$zScoreDiff)))
          expected <- (atanh(pmax(-0.99,pmin(0.99,rt)))-atanh(pmax(-0.99,pmin(0.99,rn)))) / sqrt(2/(sizes[k]-3))
          err_plus <- max(abs(d$zScoreDiff-expected)); err_minus <- max(abs(d$zScoreDiff+expected))
          stopifnot(min(err_plus,err_minus)<1e-7)
          orientation <- if(err_plus < err_minus) 'Tumor-minus-Normal' else 'Normal-minus-Tumor'
          cat('Verified unique pairs:', nrow(d), '; Pearson max error:', err, '; Fisher max error:', min(err_plus,err_minus), '; native orientation:', orientation, '\n')
          write.csv(data.frame(Cohort=k,Pairs=nrow(d),Pearson_Max_Error=err,Fisher_Max_Error=min(err_plus,err_minus),Native_Orientation=orientation),file.path(out,paste0('DGCA_Cohort_',k,'_Audit.csv')),row.names=FALSE)
          # Save ranking columns only, not the native unpaired p-values.
          write.csv(d[,needed], file.path(out,paste0('DGCA_Cohort_',k,'_Ranking.csv')), row.names=FALSE)
          cat('DGCA columns:', paste(names(d), collapse=', '), '\n'); print(utils::head(d,2))
          d
        })
      }
    })
  }
  if (requireNamespace('igraph',quietly=TRUE)) {
    toy <- matrix(c(0,1,1,0),2,2,dimnames=list(c('A','B'),c('A','B')))
    run('igraph_Legacy_Argument', function() igraph::graph.adjacency(toy,mode='undirected',add.colnames=TRUE))
    run('igraph_Explicit_Name_Argument', function() {
      x <- igraph::graph_from_adjacency_matrix(toy,mode='undirected',add.colnames='name',add.rownames=NA)
      stopifnot(identical(as.character(igraph::vertex_attr(x,'name')),c('A','B')),igraph::ecount(x)==1L)
      x
    })
  }
  if (requireNamespace('MetaDCN',quietly=TRUE)) {
    folder <- file.path(out,'MetaDCN_Native')
    g <- run('MetaDCN_GeneNet', function() {
      x <- MetaDCN::GeneNet(data=studies, labels=labels, caseName='Tumor', controlName='Normal', meanFilter=0, SDFilter=0, edgeCutoff=0.1, permutationTimes=4, CPUNumbers=1, folder=folder, pathwayDatabase=annotations, silent=FALSE)
      stopifnot(is.list(x)); saveRDS(x,file.path(out,'GeneNetRes.rds')); x
    })
    if(g$ok) {
      # Audit actual permutation adjacency contents; repeated draws are not independent.
      a <- run('MetaDCN_Permutation_Diversity_Check', function() {
        files <- list.files(folder, pattern='^AdjacencyMatricesPermutation[0-9]+\\.[Rr][Dd]ata$',full.names=TRUE,ignore.case=TRUE)
        stopifnot(length(files)==4L)
        matrices <- lapply(files,function(f) {e <- new.env(parent=emptyenv()); load(f,envir=e); stopifnot(exists('adjAll',envir=e,inherits=FALSE)); get('adjAll',envir=e,inherits=FALSE)})
        unique_count <- length(unique(matrices))
        cat('Distinct permutation adjacency lists:',unique_count,'of',length(files),'\n')
        write.csv(data.frame(Permutations=length(files),Distinct_Adjacency_Lists=unique_count),file.path(out,'Permutation_Diversity.csv'),row.names=FALSE)
        unique_count
      })
      if(a$ok && a$value<4L) record('MetaDCN_Permutation_Independence','WARNING','Repeated adjacency outputs; do not interpret native FDR')
      if(a$ok && a$value==4L) record('MetaDCN_Permutation_Independence','UNVERIFIED','Distinct outputs alone do not establish valid permutations')
      # The original preflight observed both a legacy API failure and repeated
      # permutation outputs. Do not patch the package or run FDR-dependent steps.
      record('MetaDCN_SearchBM','SKIPPED','Original runtime failure; no package patch attempted')
      record('MetaDCN_Assembly','SKIPPED','Native permutation FDR not validated; no module benchmark')
    } else {
      record('MetaDCN_SearchBM','SKIPPED','GeneNet failed'); record('MetaDCN_Assembly','SKIPPED','GeneNet failed')
    }
  } else record('MetaDCN_Pipeline','SKIPPED','Namespace missing')
  cat('\nFINAL RUNTIME STATUS (synthetic only; not performance or inference)\n'); print(results,row.names=FALSE)
  cat('\nREPORT: ',report,'\n',sep='')
  cat('Holdout accessed: FALSE; real project expression accessed: FALSE; performance claim authorized: FALSE\n')
}
main()
