shard_load <- function(path,identity,index) {
 if(!file.exists(path))return(NULL)
 x<-readRDS(path)
 if(!identical(x$identity,identity)||!identical(x$index,index))stop('shard identity mismatch')
 if(is.null(x$univ)||is.null(x$bivar))stop('incomplete shard')
 x
}
shard_save <- function(path,x) {
 if(file.exists(path))stop('refuse shard overwrite')
 tmp<-paste0(path,'.tmp.',Sys.getpid());if(file.exists(tmp))stop('stale shard temporary file')
 saveRDS(x,tmp);if(!file.rename(tmp,path))stop('atomic shard rename failed')
}
count_common_region <- function(pos,start,stop) {
 if(length(pos)==0L)return(0L)
 as.integer(findInterval(stop,pos)-findInterval(start-1,pos))
}
qa_candidate <- function(u) {
 if(is.null(u)||!all(c('phen','p','h2.obs') %in% names(u)))return(NA_character_)
 ok<-which(is.finite(u$p)&is.finite(u$h2.obs));if(!length(ok))return(NA_character_)
 as.character(u$phen[ok[1]])
}
