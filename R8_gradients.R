# Post hoc continuous profiles on noncore tissue. Run after panel.R.
library(data.table);setDTthreads(2)
out='tables/r8/'
save8=function(t,n)fwrite(t,paste0(out,n,'.tsv'),sep='\t',na='NA')
z=readRDS("tables/r6/linked_tmp.rds")
a=fread("data/r8/target_counts.tsv.gz")
a=a[match(z$barcode,barcode)];stopifnot(identical(z$barcode,a$barcode),all(a$total==z$depth))
lip=strsplit("Gpnmb Fabp5 Lpl Lgals3 Cd9 Trem2 Itgax Plin2"," ")[[1]]
pan=strsplit("Aif1 Csf1r Tyrobp Lyz2 Spi1 Fcgr1 Itgam Cd68"," ")[[1]]
q=c("C1qa","C1qb","C1qc")
genes=c("C3","C4b",q,lip,pan)
X=as.matrix(a[,..genes])
make=function(V){
  a=as.data.table(V[,c("C3","C4b",q)])
  a[,c("C1q","Lipid","Pan"):=list(rowMeans(V[,q]),rowMeans(V[,lip]),rowMeans(V[,pan]))]
  a[,c("D","C3_C1q","C3_C4b","Lipid_Pan","C3_Pan","Lipid_C1q"):=list(C3-Lipid,C3-C1q,C3-C4b,Lipid-Pan,C3-Pan,Lipid-C1q)]
  a
}
idx=c("site","group","block","section")
ids=c(idx,"barcode","target","dist","zone","depth")
K=z[,..ids]
V0=make(log1p(10000*X/z$depth));stopifnot(max(abs(V0$Lipid-z$Foam))<1e-10)
vars=names(V0)
om=function(x)c(mean(x),vapply(seq_along(x),function(i)mean(x[-i]),1.0))
dif=function(v,g){
 y=v[g!="D7"];x=v[g=="D7"]
 stopifnot(length(x)==length(y),length(x)>=2L)
 w=outer(om(y),om(x),'-')
 list(early=mean(x),late=mean(y),delta=w[1],lo=min(w),hi=max(w))
}
# Exact expectation after hypergeometric sampling. All logs precede averaging genes.
thin=function(m,n,b){
 k=which(m>0,arr.ind=TRUE)
 size=m[k];ds=n[k[,1]];x=numeric(nrow(k))
 for(j in seq_len(min(b,max(size)))){
  ix=which(size>=j)
  x[ix]=x[ix]+log1p(1e4*j/b)*dhyper(j,size[ix],ds[ix]-size[ix],b)
 }
 m[k]=x
 make(m)
}
ra=function(d){
 h=d[zone%chin%c("Edge","Outer"),{
  e=zone=='Edge'
  stopifnot(any(e),any(!e))
  c(list(n=.N),lapply(.SD,function(x)mean(x[e])-mean(x[!e])))
 },by=idx,.SDcols=vars]
 g=h[,c(list(spots=sum(n),sections=.N),lapply(.SD,mean)),by=.(site,group,block),.SDcols=vars]
 b=melt(g,measure.vars=vars)
 b[,c(list(spots=sum(spots),units=sum(sections)),dif(value,group)),by=.(site,variable)]
}
B=list()
for(b in c(600,1200,2500,4000)){
 k=which(z$depth>=b & (if(b==600)TRUE else z$zone%chin%c('Edge','Outer')))
 v=thin(X[k,],z$depth[k],b)
 if(b==600)V6=v
 u=rbind(ra(cbind(K[k],V0[k]))[,method:='observed'],ra(cbind(K[k],v))[,method:='expected'])
 u[,umi:=b]
 B[[as.character(b)]]=u
}
df=rbindlist(B)
save8(df,"all_depth")
ch=fread('tables/r8/matched_depth.tsv')[scenario%in%as.character(c(600,1200,2500,4000))]
ch[,umi:=as.integer(scenario)]
test=merge(df[method=='expected'],ch,by=c('site','umi','variable'))
stopifnot(nrow(test)==48,max(abs(test$change-test$delta))<1e-8)
print(df[method=="expected"&variable%in%c("C1q","C3_C1q")],digits=4)
# Quantify variation conditional on fixed masks; compare the two mean profiles at a common grid.
smooth8=function(k,y,sel,bw,norm){
 grid=seq(1,8,.25)
 d=cbind(k,y)[dist>0 & is.finite(dist) & (sel=="all"|target)]
 fit=function(D,M){
  L=outer(grid,D,'-')
  w=exp(-.5*(L/bw)^2)
  w=w/rowSums(w)
  data.table(radius=grid,neff=1/rowSums(w*w),nearest=apply(abs(L),1,min),w%*%M)
 }
 s=d[,fit(dist,as.matrix(.SD)),by=idx,.SDcols=vars]
 stopifnot(uniqueN(s$section)==35,nrow(s)==35*length(grid))
 s[,c("selection","bandwidth","scale"):=list(sel,bw,norm)]
 s
}
ss=rbindlist(lapply(c("all","eligible"),function(filter0)
 rbindlist(c(lapply(c(.75,1,1.5),function(hh)smooth8(K,V0,filter0,hh,"observed")),
  list(smooth8(K,V6,filter0,1,"expected600"))))))
save8(ss,"profile_units")
gg=ss[,c(list(units=.N,min_neff=min(neff),max_nearest=max(nearest)),lapply(.SD,mean)),by=.(site,group,block,radius,selection,bandwidth,scale),.SDcols=vars]
save8(gg,"profile_groups")
long=melt(gg,measure.vars=vars)
pr=long[,c(list(nunit=sum(units),min_neff=min(min_neff),max_nearest=max(max_nearest)),dif(value,group)),by=.(site,radius,selection,bandwidth,scale,variable)]
save8(pr,"profiles")
ad=long[radius%in%c(1,8),.(v=value[radius==1]-value[radius==8]),by=.(site,group,block,selection,bandwidth,scale,variable)]
out1=ad[,dif(v,group),by=.(site,selection,bandwidth,scale,variable)]
save8(out1,'profile_contrast')
print(pr[bandwidth==1&scale=="observed",.(minEff=min(min_neff),maxN=max(max_nearest)),by=.(site,selection)],digits=4)
print(out1[variable%in%c("D","C3_C1q","C3","Lipid","C1q","Pan")&scale=="observed"&selection=="eligible"&bandwidth==1],digits=4)
print(out1[variable=='D'],digits=4)
# Regional components on the identical primary masks and a bootstrap-free group influence summary.
obj=cbind(K,V0)
rc=obj[zone%chin%c('Edge','Outer'),lapply(.SD,mean),by=.(site,group,block,section,zone),.SDcols=vars]
rg=rc[,lapply(.SD,mean),by=.(site,group,block,zone),.SDcols=vars]
vv=melt(rg,measure.vars=vars)
rt=vv[,dif(value,group),by=.(site,zone,variable)]
save8(rt,"components")
save8(rg,'component_groups')
print(rt[variable%in%c('C3','C1q','Lipid','Pan')],digits=4)
cat("R8 profiles complete\n")
# Component estimates by model. Remove Pan as an outcome before including it as a covariate.
cv=c("depth","det","mt","Pan","Mac","MG","Ast","OL","Nr","Vasc")
full=cbind(z[,c(idx,"zone",cv),with=FALSE],V0[,setdiff(vars,c('Pan','Lipid_Pan','C3_Pan')),with=FALSE])
meas=setdiff(vars,c("Pan","Lipid_Pan","C3_Pan"))
sub=full[zone%chin%c('Edge','Outer'),{
  e=as.numeric(zone=="Edge");w=apply(as.matrix(.SD[,cv,with=FALSE]),2,rank);v=as.matrix(.SD[,meas,with=FALSE])
  ff=function(k)lm.fit(cbind(1,e,k),v)$coefficients[2,]
  x=rbind(raw=ff(NULL),quality=ff(w[,1:3]),adjusted=ff(w))
  data.table(model=rownames(x),x)
},by=idx,.SDcols=c(cv,meas)]
avg=sub[,lapply(.SD,mean),by=.(site,group,block,model),.SDcols=meas]
save8(avg,'subunit_groups')
rows8=melt(avg,measure.vars=meas)[,dif(value,group),by=.(site,model,variable)]
save8(rows8,'subunit_models')
jc=fread('tables/r8/joint_bands.tsv')[band=='primary'&filter=='eligible']
kk=merge(rows8,jc,by=c("site","model","variable"))
stopifnot(nrow(kk)==48,max(abs(kk$delta-kk$change))<1e-9)
# Hold tissue constant at the most restrictive cutoff for the second depth comparison.
ii=which(z$depth>=4000 & z$zone%chin%c('Edge','Outer'))
common=rbindlist(lapply(c(0,600,1200,2500,4000),function(level){
 dat=if(!level)V0[ii]else thin(X[ii,],z$depth[ii],level)
 ra(cbind(K[ii],dat))[,umi:=level]
}))
save8(common,"common_support")
print(common[variable%in%c("D","C3_C1q")],digits=4)
cat("All independent component estimates matched.\n")
# Direct check of C3 versus the C1q mean under all 19 rules and fixed image landmarks.
z[,c('q0','q6','c6'):=list(V0$C1q,V6$C1q,V6$C3)]
duo=function(w,label){
  xy=w[band%chin%c('Edge','Outer'),{
    e=band=='Edge'
    stopifnot(any(e),any(!e))
    lapply(.SD,function(x)mean(x[e])-mean(x[!e]))
  },by=idx,.SDcols=c('C3','q0','c6','q6')]
  xy[,c('d0','d6'):=list(C3-q0,c6-q6)]
  yy=xy[,lapply(.SD,mean),by=.(site,group,block),.SDcols=c('C3','q0','d0','c6','q6','d6')]
  melt(yy,id.vars=c("site","group","block"))[,dif(value,group),by=.(site,variable)][,scenario:=label]
}
z[,band:=fcase(dist>0&dist<=3+1e-9,'Edge',dist>5+1e-9,'Outer',default='Other')]
ff=list()
for(pr in seq(.25,.50,.05)){
 w=copy(z)
 w[,c('aq','gq'):=list(quantile(ast,pr),quantile(glia,pr)),by=idx]
 h=unique(w[,.(site,group,block,section,aq,gq)])[,.(ax=mean(aq),gx=mean(gq)),by=.(site,group,block)]
 for(k in c('relative','day7_fixed','both_fixed',if(pr==.35)'all')){
   if(k=='relative')w[,sel:=ast>aq & glia>gq] else if(k=='all')w[,sel:=TRUE] else{
    v=h[group=='D7'|k=='both_fixed',.(au=mean(ax),gu=mean(gx)),by=site]
    w[v,on='site',sel:=ast>i.au & glia>i.gu]
   }
   ff[[length(ff)+1]]=duo(w[sel==TRUE],k)[,cut:=round(pr,2)]
 }
}
tt=rbindlist(ff)
ts=merge(tt[variable=="C3"],fread('tables/r8/thresholds.tsv')[scenario=='native' & variable=="C3",.(site,scenario=rule,cut=pr,change)],by=c('site','scenario','cut'))
stopifnot(nrow(ts)==38,max(abs(ts$delta-ts$change))<1e-9)
save8(tt,'c1q_rules')
print(tt[,.(n=.N,positive=sum(delta>0),above=sum(lo>0),below=sum(hi<0),minimum=min(delta),maximum=max(delta)),by=.(site,variable)],digits=4)
v=fread('tables/r6/image_points.tsv')
p=fread('tables/r6/image_locations.tsv')[width==3]
b=copy(z[site=="Epicenter"])
b[,axis:=v$axis[match(barcode,v$barcode)]]
b[,focus:=p$focus[match(section,p$section)]]
tx=rbindlist(lapply(c("focus","excl_core","midpoint","mirror"),function(k){
 w=copy(b);if(k=="excl_core")w=w[zone!="Core"]
 w[,l:=abs(axis-switch(k,midpoint=0,mirror=-focus,focus))]
 w[,band:=fcase(l>3&l<=6,'Edge',l>8,'Outer',default="Other")]
 duo(w,k)
}))
save8(tx,'c1q_axial');print(tx,digits=4)

