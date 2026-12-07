
args <- commandArgs(TRUE)
stopifnot(length(args)==1L, as.character(packageVersion('DGCA'))=='1.0.3')
folder <- args[1]
manifest <- read.csv(file.path(folder,'manifest.csv'),stringsAsFactors=FALSE)
writeLines(capture.output(sessionInfo()),file.path(folder,'R_SessionInfo.txt'))
writeLines(c(paste('DGCA',as.character(packageVersion('DGCA'))),
             paste('R',as.character(getRversion())),
             paste('RemoteSha',paste(packageDescription('DGCA')$RemoteSha,collapse=''))),file.path(folder,'R_Versions.txt'))
for (k in seq_len(nrow(manifest))) {
  id <- manifest$ID[k]; n <- manifest$Pairs[k]
  x <- as.matrix(read.csv(file.path(folder,paste0(id,'.csv')),header=FALSE,check.names=FALSE))
  p <- nrow(x); stopifnot(p==120L,ncol(x)==2*n,all(is.finite(x)))
  genes <- sprintf('SIM%03d',seq_len(p)); rownames(x) <- genes; colnames(x) <- sprintf('S%03d',seq_len(2*n))
  des <- cbind(Normal=rep(c(1L,0L),each=n),Tumor=rep(c(0L,1L),each=n)); rownames(des) <- colnames(x)
  d <- DGCA::ddcorAll(inputMat=x,design=des,compare=c('Normal','Tumor'),corrType='pearson',nPairs='all',adjust='none',nPerms=0L,classify=FALSE,heatmapPlot=FALSE,verbose=FALSE,plotFdr=FALSE)
  needed <- c('Gene1','Gene2','Normal_cor','Tumor_cor','zScoreDiff')
  stopifnot(is.data.frame(d),nrow(d)==choose(p,2),all(needed %in% names(d)))
  i <- match(as.character(d$Gene1),genes); j <- match(as.character(d$Gene2),genes)
  stopifnot(!anyNA(i),!anyNA(j),all(i!=j))
  lo <- pmin(i,j); hi <- pmax(i,j); key <- lo*p+hi
  stopifnot(length(unique(key))==choose(p,2))
  # Canonical row-major upper-triangle order matches NumPy triu_indices.
  o <- order(key); target <- sort(as.vector(outer(seq_len(p),seq_len(p),function(i,j) ifelse(i<j,i*p+j,NA))),na.last=NA)
  stopifnot(identical(as.numeric(key[o]),as.numeric(target)))
  m <- as.matrix(d[o,c('Normal_cor','Tumor_cor','zScoreDiff')]); stopifnot(all(is.finite(m)))
  con <- file(file.path(folder,paste0(id,'.bin')),'wb'); writeBin(as.double(m),con,size=8L,endian='little'); close(con)
  if(k%%60L==0L || k==nrow(manifest)) {cat('DGCA cohorts complete:',k,'/',nrow(manifest),'\n');flush.console()}
}
