library(haven)
options(warn=1)
src=Sys.getenv('src')
getd=function(y,n,pattern){
 path=file.path(src,y,paste0(n,'.dta'))
 ns=names(read_dta(path,n_max=0));cols=grep(pattern,ns,value=T,ignore.case=T)
 z=as.data.frame(read_dta(path,col_select=all_of(cols)));names(z)=tolower(names(z))
 for(k in names(z))if(is.numeric(z[[k]]))z[[k]]=as.numeric(z[[k]])
 z}
health="Health_Status_and_Functioning"
a=getd('2013',health,"^(id|communityid|xrgender|xrtype|wb16|da042s[0-9]+|db032|z?da007.*|dc0(09|1[0-8]))$")
b=getd('2015',health,"^(id|xrtype|db032|proxy|dc0(09|1[0-8]))$")
w=getd('2013','Weights','^(id|communityid|indv_weight_ad2|iyear|crosssection)$')
ps=getd('2013','PSU','^(communityid|province|city|urban_nbs)$')
demo=getd('2013','Demographic_Background','^(id|z?ba002_1|z?bd001.*|be001|ba00[134].*)$')
s=getd('2015','Sample_Infor','^(id|died|crosssection)$')
library(survey)
options(survey.lonely.psu='adjust')
report=function(dat,design,rhs,term,cohort){
 n0=sum(dat$base)
 counts=table(factor(dat$why[dat$base],levels=c("death","unknown","noninterview","proxy_or_unconfirmed","missing_outcome","included")))
 print(counts)
 stopifnot(sum(counts)==n0,n0>0)
 des=subset(design,base & why=="included")
 m=svyglm(as.formula(paste("post ~",rhs)),design=des,family=gaussian(),na.action=na.fail)
 stopifnot(m$converged,df.residual(m)>0,!anyNA(coef(m)),nobs(m)==counts[6])
 ci=confint(m,parm=term,level=.95,ddf=df.residual(m))
 print(c(cohort=cohort,unweighted_base=n0,unweighted_n=nobs(m),clusters=length(unique(des$variables$cluster)),df=df.residual(m)))
 print(table(des$variables$severity))
 print(summary(m)$coefficients[term,,drop=FALSE]);print(ci)
 ans=data.frame(cohort,base=n0,death=unname(counts[1]),unknown=unname(counts[2]),no_interview=unname(counts[3]),proxy_or_unconfirmed=unname(counts[4]),missing_outcome=unname(counts[5]),included=nobs(m),estimate=unname(coef(m)[term]),lo=ci[1],hi=ci[2],p=summary(m)$coefficients[term,4],df=df.residual(m))
 write.table(ans,paste0(cohort,".tsv"),sep="\t",quote=F,row.names=F)
 print(packageVersion("survey"))
}
# 2013 to 2015. Baseline cross-sectional person weights. No zero coding of skips.
check=function(d,k='id')stopifnot(!anyNA(d[[k]]),all(nzchar(d[[k]])),!anyDuplicated(d[[k]]))
for(u in list(a,b,demo,s)) check(u)
check(ps,'communityid')
stopifnot(!any(w$id=="" & w$indv_weight_ad2>0,na.rm=T))
w=w[nzchar(w$id)& !is.na(w$id),];check(w)
w=w[which(w$indv_weight_ad2>0),];stopifnot(all(w$crosssection==1))
for(u in list(a,b,demo,s,w))stopifnot(is.character(u$id),all(nchar(u$id)==12))
align=function(tab,k='id'){
 ix=match(w[[k]],tab[[k]]);good=!is.na(ix)
 stopifnot(all(w[[k]][good]==tab[[k]][ix[good]]))
 tab[ix,,drop=FALSE]}
a=align(a);b=align(b);s=align(s);demo=align(demo);ps=align(ps,"communityid")
stopifnot(all(is.na(a$id)|a$communityid==w$communityid),!anyNA(ps$communityid),all(is.na(b$id)|s$died==0))
dx=function(k){
 old=a[[paste0('zda007_',k,'_')]];new=a[[paste0('da007_',k,'_')]]
 verify=a[[paste0('da007_w2_1_',k,'_')]];later=a[[paste0('da007_w2_2_',k,'_')]]
 stopifnot(length(old)==nrow(w),length(later)==nrow(w))
 yesprior=(old%in%1 & verify%in%1)|(old%in%2 & verify%in%2)
 current=ifelse(yesprior,1,ifelse(later%in%1:2,as.numeric(later==1),NA))
 ifelse(a$xrtype==1,ifelse(new%in%1:2,as.numeric(new==1),NA),current)}
ces=function(x){
 v=x[sprintf("dc%03d",9:18)]
 for(k in names(v)){v[[k]][!v[[k]]%in%1:4]=NA;v[[k]]=if(k%in%c('dc013','dc016'))4-v[[k]] else v[[k]]-1}
 rowSums(v)}
sites=a[paste0('da042s',1:15)]
for(i in 1:15)stopifnot(all(is.na(sites[[i]])|sites[[i]]==i))
num=rowSums(!is.na(sites))
edu=with(demo,ifelse(bd001_w2_4%in%1:11,bd001_w2_4,ifelse(bd001%in%1:11,bd001,ifelse(bd001_w2_3%in%1:11,bd001_w2_3,ifelse(bd001_w2_1%in%1,zbd001,NA)))))
birth=with(demo,ifelse(ba002_1%in%1890:1995,ba002_1,ifelse(ba001_w2_1%in%1,zba002_1,NA)))
print(c(nbirth=sum(!is.na(birth)),nedu=sum(!is.na(edu))))
data=data.frame(weight=w$indv_weight_ad2,cluster=w$communityid,pre=ces(a),post=ces(b),sites=num,severity=factor(a$wb16,levels=2:5),age=as.numeric(w$iyear)-as.numeric(birth),sex=factor(a$xrgender,levels=1:2),educ=cut(edu,c(0,3,4,5,11)),married=ifelse(demo$be001%in%1:6,as.integer(demo$be001%in%1:2),NA),urban=ps$urban_nbs,other=rowSums(sapply(c(1,3,4,5,7,8),dx)))
data$base=with(data,dx(13)%in%1 & a$db032%in%1:3 & age%in%45:110 & sites>=1 & complete.cases(data[setdiff(names(data),'post')]))
data$why=ifelse(s$died%in%1,'death',ifelse(is.na(s$died),'unknown',ifelse(!s$crosssection%in%1,'noninterview',ifelse(is.na(b$id),'missing_outcome',ifelse(!b$proxy%in%0 | !b$db032%in%1:3,'proxy_or_unconfirmed',ifelse(is.na(data$post),'missing_outcome','included'))))))
print(c(weighted_frame=nrow(w),arthritis=sum(dx(13)==1,na.rm=T),pain_arthritis=sum(dx(13)%in%1 & a$wb16%in%2:5),missing_sites=sum(dx(13)%in%1 & a$wb16%in%2:5 & num==0),available=sum(data$base)))
print(table(data$severity[data$base],data$sites[data$base]>1))
design=svydesign(id=~cluster,weights=~weight,data=data,nest=TRUE)
report(data,design,"sites + severity + pre + age + sex + educ + married + urban + other","sites","CHARLS")
