suppressPackageStartupMessages({library(data.table);library(GenomicSEM)})
setDTthreads(1);options(warn=1,digits=15);stopifnot(as.character(packageVersion("GenomicSEM"))=="0.0.5")
root=Sys.getenv("P");H=Sys.getenv("H");G=Sys.getenv("G")
dir.create('sem',showWarnings=FALSE)
emit=function(z,name)fwrite(z,file.path('sem',paste0(name,'.tsv')),sep='\t',na='NA')
model=function(f,syntax,key,cfi=FALSE){
 cat("MODEL",key,"\n")
 writeLines(syntax,paste0("sem/",key,".lavaan"))
 m=GenomicSEM::usermodel(f,estimation="DWLS",model=syntax,CFIcalc=cfi,fix_resid=FALSE)
 saveRDS(m,paste0("sem/",key,".rds"))
 z=as.data.table(m$results);stopifnot(nrow(z)>0,all(c("Unstand_Est","Unstand_SE","p_value")%in%names(z)))
 for(k in c('Unstand_Est','Unstand_SE','p_value'))set(z,j=k,value=as.numeric(z[[k]]))
 z[, `:=`(lo=stats::qnorm(.025,Unstand_Est,Unstand_SE),hi=stats::qnorm(.975,Unstand_Est,Unstand_SE),model_id=key)]
 emit(z,paste0('native_',key))
 if(cfi){print(m$modelfit);emit(m$modelfit,paste0('fit_',key))}
 z
}
pain=function(f,x,y,a,b,id){
 s=sprintf('%1$s ~~ x*%1$s + xy*%2$s + xa*%3$s
%2$s ~~ y*%2$s + ya*%3$s
%3$s ~~ a*%3$s',x,y,a)
 if(!is.null(b))s=paste(s,sprintf('%1$s ~~ xb*%4$s
%2$s ~~ yb*%4$s
%3$s ~~ ab*%4$s
%4$s ~~ b*%4$s',x,y,a,b),sep='\n')
 s=paste(s,'raw := xy/sqrt(x*y)
mixed := (xy-xa*ya/a)/sqrt((x-xa^2/a)*(y-ya^2/a))
shift := mixed-raw',sep='\n')
 if(!is.null(b))s=paste(s,'mcp := (xy-xb*yb/b)/sqrt((x-xb^2/b)*(y-yb^2/b))
change := mcp-mixed',sep='\n')
 if(x=="MSKdg"&&y=="F4"&&id=="construct"){
 z=as.data.table(readRDS('pilot.rds')$results)
 for(k in c('Unstand_Est','Unstand_SE','p_value'))set(z,j=k,value=as.numeric(z[[k]]))
 z[, `:=`(lo=stats::qnorm(.025,Unstand_Est,Unstand_SE),hi=stats::qnorm(.975,Unstand_Est,Unstand_SE),model_id="pilot")]
 }else z=model(f,s,paste(id,x,y,sep='_'))
 z[op==":=" & (id=="old15"|lhs!="shift")][, `:=`(trait1=x,trait2=y)]
}
batch=function(f,u,v,a,b,id){
 tasks=CJ(x=u,y=v,sorted=FALSE)
 t=rbindlist(lapply(seq_len(nrow(tasks)),function(i){
 x=tasks$x[i];y=tasks$y[i]
 tryCatch(pain(f,x,y,a,b,id),error=function(e){cat('MODEL_ERROR',id,x,y,conditionMessage(e),'\n');data.table(trait1=x,trait2=y,lhs="failed",Unstand_Est=NA_real_,p_value=NA_real_)})
 }),fill=TRUE)
 t[,status:='estimated']
 t[!is.finite(p_value)|!is.finite(Unstand_SE)|Unstand_SE<=0|(lhs%in%c('mixed','raw','mcp') & abs(Unstand_Est)>1),status:='not_estimable']
 t[,family:=nrow(tasks)]
 t[(id=='old15'|lhs=='change') & status=='estimated',holm:=stats::p.adjust(p_value,'holm',n=nrow(tasks)),by=lhs]
 if(id=='old15')t[status=='estimated',bonf:=stats::p.adjust(p_value,'bonferroni',n=48),by=lhs]
 emit(t,id)
}
main=function(){
 nine=readRDS(file.path(G,'results/construct/JOINT_FIT.rds'))
 batch(nine,colnames(nine$S)[1:3],colnames(nine$S)[4:7],'MIXED','MCP','construct')
 seven=readRDS(file.path(root,'wave2/factor_inputs/results/ldsc_primary/fit_raw.rds'))
 v=colnames(seven$S)
 ylist=lapply(v[4:7],function(y){
 s=sprintf('%1$s ~~ a*%1$s + ab*%2$s + ac*%3$s
%2$s ~~ b*%2$s + bc*%3$s
%3$s ~~ c*%3$s',v[1],v[2],v[3])
 ys=sprintf('%1$s ~~ e*%1$s',y)
 rg=sprintf('%1$s ~~ ax*%4$s
%2$s ~~ bx*%4$s
%3$s ~~ cx*%4$s
ai := ax/sqrt(a*e)
bm := bx/sqrt(b*e)
dg := cx/sqrt(c*e)
aiBM := ai-bm
aiDG := ai-dg
bmDG := bm-dg',v[1],v[2],v[3],y)
 reg=sprintf('%4$s ~ pa*%1$s + pb*%2$s + pc*%3$s
total := e+pa^2*a+pb^2*b+pc^2*c+2*pa*pb*ab+2*pa*pc*ac+2*pb*pc*bc
ai := pa*sqrt(a/total)
bm := pb*sqrt(b/total)
dg := pc*sqrt(c/total)
residual := e/total
aiBM := ab/sqrt(a*b)
aiDG := ac/sqrt(a*c)
bmDG := bc/sqrt(b*c)',v[1],v[2],v[3],y)
 rbindlist(lapply(c('marginal','simultaneous'),function(what){
 z=model(seven,paste(s,ys,if(what=='marginal')rg else reg,sep='\n'),paste0(what,'_',y))
 z[op==":="][, `:=`(outcome=y,analysis=what)]
 }))})
 q=rbindlist(ylist);q[,target:=ifelse(lhs%in%c('ai','bm','dg'),'path','other')]
 q[analysis=='marginal'&target=='path',adjusted:=stats::p.adjust(p_value,'bonferroni',n=12)]
 q[(analysis=='marginal' & target=='other')|(analysis=='simultaneous' & target=='path'),adjusted:=stats::p.adjust(p_value,'holm',n=12),by=analysis]
 emit(q,'global')
 old=readRDS(file.path(H,'global48/joint15_results_rounding_compatible/fit_raw.rds'))
 batch(old,colnames(old$S)[1:8],colnames(old$S)[9:14],'PAIN',NULL,'old15')
}
diagcase=function(){
 f=readRDS('cfa/fit.rds')
 w='Dx =~ 1*KNEE + HIP + DISC + SPONDYLOSIS'
 model(f,w,'cfa4',TRUE)
 z=model(f,paste(w,'Dx ~~ x*Dx + xy*F4 + xa*MIXED + xb*MCP
F4 ~~ y*F4 + ya*MIXED + yb*MCP
MIXED ~~ a*MIXED + ab*MCP
MCP ~~ b*MCP
raw := xy/sqrt(x*y)
mixed := (xy-xa*ya/a)/sqrt((x-xa^2/a)*(y-ya^2/a))
mcp := (xy-xb*yb/b)/sqrt((x-xb^2/b)*(y-yb^2/b))
change := mcp-mixed',sep='\n'),'dx7',TRUE)
 z[lhs%in%c('change','raw'),holm2:=stats::p.adjust(p_value,'holm',n=2)]
 emit(z,'diagnosis_factor')
}
for(k in commandArgs(TRUE))tryCatch(switch(k,main=main(),cfa=diagcase(),grid={f=readRDS('grid/fit.rds');batch(f,colnames(f$S)[1:8],colnames(f$S)[9:14],"PAIN","MCP","grid")},sources=batch(readRDS('sources/fit.rds'),c('KNEE_OA','M17'),c('MDD_noUKBB','ICD_MDD'),'MIXED','MCP','sources')),error=function(e){cat("BRANCH_ERROR",k,conditionMessage(e),"\n")})

