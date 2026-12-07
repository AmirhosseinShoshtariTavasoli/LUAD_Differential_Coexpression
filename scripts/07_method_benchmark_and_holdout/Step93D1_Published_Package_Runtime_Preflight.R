# Step93D1: synthetic compatibility test, NOT a performance benchmark.
# Run from phase 13; no real expression, no holdout, no installation.
# API: https://rdrr.io/github/metaOmics/MetaDCN/man/GeneNet.html
# https://rdrr.io/github/metaOmics/MetaDCN/man/SearchBM.html
# https://rdrr.io/github/metaOmics/MetaDCN/man/MetaDCN.html
# https://www.rdocumentation.org/packages/DGCA/versions/1.0.3/topics/ddcorAll
main <- function() {
  stopifnot(basename(getwd()) == 'phase 13', '--attest-development-only' %in% commandArgs(TRUE))
  out <- file.path(getwd(), 'Results', 'Step93', paste0('Step93D1_Run_', format(Sys.time(), '%Y%m%dT%H%M%S'), '_', Sys.getpid()))
  stopifnot(!dir.exists(out))
  dir.create(out, recursive=TRUE)
  report <- file.path(out, 'Step93D1_Runtime_Status.csv')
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
          d <- DGCA::ddcorAll(inputMat=studies[[k]], design=des, compare=c('Normal','Tumor'), corrType='pearson', nPairs='all', adjust='none', nPerms=NULL, classify=FALSE, heatmapPlot=FALSE, verbose=FALSE, plotFdr=FALSE)
          stopifnot(is.data.frame(d), nrow(d)==choose(p,2))
          write.csv(d, file.path(out,paste0('DGCA_Cohort_',k,'.csv')), row.names=FALSE)
          cat('DGCA columns:', paste(names(d), collapse=', '), '\n'); print(utils::head(d,2))
          d
        })
      }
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
      s <- run('MetaDCN_SearchBM', function() {
        x <- MetaDCN::SearchBM(g$value, MCSteps=100, jaccardCutoff=0.8, repeatTimes=3, outputFigure=FALSE, silent=FALSE)
        stopifnot(is.list(x)); saveRDS(x,file.path(out,'SearchBMRes.rds'))
        writeLines(capture.output(str(x,max.level=2)),file.path(out,'SearchBM_Structure.txt')); x
      })
      if(s$ok) {
        run('MetaDCN_Assembly', function() {
          x <- MetaDCN::MetaDCN(g$value,s$value,FDRCutoff=0.3,w1=NULL,silent=FALSE)
          stopifnot(is.list(x)); saveRDS(x,file.path(out,'MetaDCNRes.rds'))
          writeLines(capture.output(str(x,max.level=2)),file.path(out,'MetaDCN_Structure.txt')); x
        })
      } else record('MetaDCN_Assembly','SKIPPED','SearchBM failed')
    } else {
      record('MetaDCN_SearchBM','SKIPPED','GeneNet failed'); record('MetaDCN_Assembly','SKIPPED','GeneNet failed')
    }
  } else record('MetaDCN_Pipeline','SKIPPED','Namespace missing')
  cat('\nFINAL RUNTIME STATUS (synthetic only; not performance or inference)\n'); print(results,row.names=FALSE)
  cat('\nREPORT: ',report,'\n',sep='')
  cat('Holdout accessed: FALSE; real project expression accessed: FALSE; performance claim authorized: FALSE\n')
}
main()
