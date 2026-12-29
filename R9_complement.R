# Secondary comparisons of relative changes in regional RNA, alternative scales and RiboTag fractions. Run from the workflow root.
suppressPackageStartupMessages({library(data.table);library(edgeR)})
setDTthreads(2)
root=if(length(commandArgs(TRUE)))commandArgs(TRUE)[1] else '.'
rd=function(f)fread(file.path(root,paste0("tables/",f,".tsv")),keepLeadingZeros=TRUE)
save0=function(x,n)fwrite(x,paste0('tables/r9/',n,'.tsv'),sep='\t')
dir.create("tables/r9",showWarnings=FALSE)
z=readRDS(file.path(root,'tables/r6/linked_tmp.rds'))
t0=fread(file.path(root,'data/r8/target_counts.tsv.gz'))
t0=t0[match(z$barcode,barcode)]
stopifnot(nrow(z)==28472L,all(t0$barcode==z$barcode),all(t0$total==z$depth),!anyDuplicated(z$barcode))
q=c('C1qa','C1qb','C1qc')
l=c('Gpnmb','Fabp5','Lpl','Lgals3','Cd9','Trem2','Itgax','Plin2')
p=c('Aif1','Csf1r','Tyrobp','Lyz2','Spi1','Fcgr1','Itgam','Cd68')
gn=c('C3','C4b',q,l,p)
x=as.matrix(t0[,..gn])
make=function(y)data.table(C3=y[,'C3'],C1q=rowMeans(y[,q]),Lipid=rowMeans(y[,l]),Pan=rowMeans(y[,p]),C4b=y[,'C4b'])
y=make(log1p(1e4*x/z$depth))
stopifnot(max(abs(y$Lipid-z$Foam),abs(y$Pan-z$Pan),abs(y$C3-z$C3))<1e-8)
save0(data.table(barcode=z$barcode,C1q=y$C1q),"map_scores")
key=c('site' ,'group','block','section')
base=z[,c(key,'depth','det','mt','Mac','MG','Ast','OL','Nr','Vasc','target','dist','zone'),with=FALSE]
v=cbind(base,y)
v[,part:=fcase(dist==0,'core',dist<=3+1e-9,'edge',dist<=5+1e-9,'mid',dist<=8+1e-9,'near',default='far')]
v[,panCov:=Pan]
w=v[zone%in%c("Edge","Outer")]
stopifnot(nrow(w)==9277,all(w$target),all(w[zone=='Edge',part]=='edge'),all(w[zone=='Outer',dist]>5))
save0(w[,.(spots=.N,medianUMI=median(depth),medianDist=median(dist),p90=quantile(dist,.9),maxDist=max(dist)),by=.(site,group,zone)],'tissue_support')
ow=function(a)c(mean(a),sapply(seq_along(a),function(j)mean(a[-j])))
eff=function(val,day){
 b=val[day=='D7'];a=val[day!='D7']
 allx=as.vector(outer(ow(a),ow(b),'-'))
 list(day7=mean(b),late=mean(a),change=mean(a)-mean(b),lo=min(allx),hi=max(allx),n1=length(b),n2=length(a),amin=min(outer(a,b,'-')),amax=max(outer(a,b,'-')))
}
cvs=c('depth','det','mt','Mac','MG','Ast','OL','Nr','Vasc','panCov')
fit=function(a,adj,scale){
  reg=as.integer(a$part=="edge")
  stopifnot(sum(reg)>0,any(reg==0))
  M=as.matrix(a[,.(C3,C1q,Lipid,C4b,Pan)])
  if(scale=='rank')M=apply(M,2,rank)/nrow(M)
  J=c(raw=0,quality=3,six=9,full=10)[adj]
  re=reg-mean(reg)
  if(J){
   A=cbind(1,apply(as.matrix(a[,cvs[1:J],with=FALSE]),2,rank))
   re=qr.resid(qr(A),reg)
  }
  if(adj=='full')M=M[,1:4]
  s=as.numeric(crossprod(re,M))/sum(re^2)
  names(s)=colnames(M)
  out=c(s,C3_Q=unname(s['C3']-s['C1q']),C3_L=unname(s['C3']-s['Lipid']),L_Q=unname(s['Lipid']-s['C1q']),C3_C4b=unname(s['C3']-s['C4b']))
  if(adj!='full')out=c(out,Q_P=unname(s['C1q']-s['Pan']),C3_P=unname(s['C3']-s['Pan']),L_P=unname(s['Lipid']-s['Pan']))
  data.table(metric=names(out),value=unname(out),info=sum(re^2)/sum((reg-mean(reg))^2),negative=sum(abs(re[re*(2*reg-1)<0]))/sum(re^2))
}
run=function(a,adj,sc,design){
 d=a[,fit(.SD,adj,sc),by=key]
 stopifnot(uniqueN(d$section)==35)
 d[,c("model","scale","design"):=list(adj,sc,design)]
 d
}
u=list()
for(k in c('raw','quality','six','full'))for(sc in c('log','rank')){
 u[[length(u)+1]]=run(w,k,sc,'primary')
 if(sc=='log')for(region in c('mid','near'))u[[length(u)+1]]=run(v[target==TRUE&part%in%c("edge",region)],k,sc,region)
}
for(r in c('core','mid','near','outer')){
 temp=if(r=='outer')v[part%in%c('edge','near','far')] else v[part%in%c('edge',r)]
 u[[length(u)+1]]=run(temp,"raw","log",paste0('all_',r))
}
# Alternative transformation: log-normalize counts aggregated by tissue unit and region before scoring genes.
zz=cbind(base,as.data.table(x));zz=zz[zone%in%c("Edge","Outer")]
zz=zz[,lapply(.SD,sum),by=c(key,"zone"),.SDcols=c('depth',gn)]
m=make(log1p(1e4*as.matrix(zz[,..gn])/zz$depth))
agg=cbind(zz[,..key],part=ifelse(zz$zone=='Edge','edge','out'),m)
u[[length(u)+1]]=run(agg,'raw','pooled','primary')
# Independent hypergeometric expectation by unique count/total pairs, with fixed masks.
for(level in c(600,1200,2500,4000)){
 sel=which(z$depth>=level&z$zone%in%c('Edge','Outer'))
 N=z$depth[sel];X=x[sel,,drop=FALSE];D=data.table(k=as.numeric(X),n=rep(N,ncol(X)))
 a=unique(D);a[,ev:=0];a[k>0,ev:={i=seq_len(min(k,level));sum(log1p(10000*i/level)*dhyper(i,k,n-k,level))},by=.(k,n)]
 D[a,on=c('k','n'),ev:=i.ev];X[]=D$ev
 u[[length(u)+1]]=run(cbind(v[sel,1:16],part=w[depth>=level,part],make(X)),'raw',paste0("umi",level),'primary')
}
d=rbindlist(u)
save0(d,'unit_estimates')
g=d[,.(v=mean(value),units=.N),by=.(site,group,block,design,model,scale,metric)]
save0(g,'group_estimates')
s=g[,eff(v,group),by=.(site,design,model,scale,metric)]
save0(s,'contrasts')
# Cross-series comparison of observed contrasts, with all 16 x 9 group omissions.
cx=g[design=='primary'&scale=='log',.(a=list(as.vector(outer(ow(v[group!='D7']),ow(v[group=='D7']),'-')))),by=.(site,metric,model)]
between=cx[,{
 vals=outer(a[[which(site=='Epicenter')]],a[[which(site=='GSE195783')]],'-')
 list(diff=vals[1],min=min(vals),max=max(vals),n=length(vals))
},by=.(metric,model)]
save0(between,'cross_series')
print(between[metric%in%c('C3_Q','C3_L','C1q','C3')&model%chin%c('raw','full')],digits=4)
print(s[design=='primary'&metric%chin%c('C3_Q','Q_P')&model%chin%c('raw','full','six')& (model=='raw'|scale%chin%c('rank','log')),.(site,model,scale,metric,change,lo,hi)],digits=4)
diag=d[metric=='C3'&model=='full'&scale=='log',.(minInfo=min(info),medianInfo=median(info),medianNegative=median(negative),maxNegative=max(negative)),by=.(site,design)]
save0(diag,'adjustment_support')
print(diag,digits=3)
# Verify published R8 estimates including all shared metrics and omission ranges.
rn=c(C3_Q='C3_C1q',C3_L='D',L_Q='Lipid_C1q',C3_C4b='C3_C4b',L_P='Lipid_Pan',C3_P='C3_Pan')
e=copy(s);e[metric%in%names(rn),metric:=unname(rn[metric])]
e[model=='full',model:='adjusted']
c1=rd('r8/joint_bands')
e[,band:=fcase(design=='mid','edge_mid',design=='near','edge_near',default='primary')]
k1=merge(e[design%chin%c('primary','mid','near')&scale=='log'],c1[filter=='eligible'],by.x=c('site','model','metric','band'),by.y=c('site','model','variable','band'))
k2=merge(e[grepl('^umi',scale)],rd('r8/all_depth')[method=='expected',scale:=paste0('umi',umi)],by.x=c('site','metric','scale'),by.y=c('site','variable','scale'))
stopifnot(nrow(k1)==156L,nrow(k2)==88L,max(abs(k1$change.x-k1$change.y),abs(k1$lo.x-k1$lo.y),abs(k1$hi.x-k1$hi.y),abs(k2$change-k2$delta),abs(k2$lo.x-k2$lo.y),abs(k2$hi.x-k2$hi.y))<1e-8)
cat('Replicated',nrow(k1),'band estimates plus',nrow(k2),'matched depth estimates and ranges. \n')


# Keep contrasts paired when comparing reference domains; adjusted models are refitted, so weights change.
M=dcast(g[scale=='log'&design%chin%c('primary','mid','near')],site+group+block+metric+model~design,value.var='v')
sp= rbindlist(lapply(c('primary','near'),function(rr){
  M[,eff(.SD[[rr]]-mid,group),by=.(site,metric,model)][,test:=paste0(rr,'_minus_mid')]
}))
save0(sp,'band_differences')
print(sp[metric=='C3_Q'&model%in%c('raw','full'),.(site,test,model,change,lo,hi)],digits=4)
# Evaluate all 29 profile points independently with separate matrix operations.
target=rd('r8/profiles')[selection=='eligible' & scale=='observed' & bandwidth==1 & variable%in%c('C3','C1q','Lipid','Pan','C3_C1q','D')]
radii=seq(1,8,by=.25)
C=v[target==TRUE&dist>0,{
  W=vapply(radii,function(k)dnorm(dist,k,1.0),numeric(.N))
  rt=as.data.table(crossprod(sweep(W,2,colSums(W),'/'),as.matrix(.SD)))
  rt[,radius:=radii]
},by=key,.SDcols=c('C3','C1q','Lipid','Pan','dist')]
C[,c('C3_C1q','D'):=list(C3-C1q,C3-Lipid)]
GC=melt(C,measure.vars=c('C3','C1q','Lipid','Pan','C3_C1q','D'))[,.(val=mean(value)),by=.(site,group,block,variable,radius)]
ck=GC[,eff(val,group),by=.(site,radius,variable)]
js=merge(ck,target,by=c('site','variable','radius'))
stopifnot(nrow(js)==348,max(abs(js$change-js$delta),abs(js$lo.x-js$lo.y),abs(js$hi.x-js$hi.y))<1e-8)
save0(ck,'profiles_recomputed')
cat('Recomputed 348/348 primary profile points including the direct comparisons.\n')
# Re-estimate the paired fractions in GSE241628.
ip=readRDS(file.path(root,'data/r3/ip_flow.rds'))
des=ip$d
stopifnot(all(colnames(ip$m)==des$code))
ipgenes=c('C3','C4b',q)
cpf=cpm(calcNormFactors(DGEList(ip$m)),log=TRUE,prior.count=1)
rr=cbind(des[,.(day,pairID,tag)],as.data.table(t(cpf[ipgenes,])))
rr[,C1q:=rowMeans(.SD),.SDcols=q]
pp=dcast(melt(rr,id.vars=c('day','pairID','tag')),day+pairID+variable~tag,value.var='value')
pp[,diff:=IP-Flow]
save0(pp,'fraction_pairs')
ref=merge(rd('r3/ribo_pairs'),pp,by.x=c('day','pairID','gene'),by.y=c('day','pairID','variable'))
stopifnot(nrow(ref)==56,max(abs(ref$diff-ref$difference))<1e-8)
ps=pp[,.(positive=sum(diff>0),n=.N,med=median(diff),min=min(diff),max=max(diff)),by=variable]
save0(ps,'fraction_summary');print(ps,digits=4)
save0(pp[,.(positive=sum(diff>0),n=.N,med=median(diff)),by=.(day,variable)],'fraction_days')
ipind=des$tag=='IP';H=model.matrix(~0+factor(des$day[ipind]));colnames(H)=paste0('D',sort(unique(des$day[ipind])))
ipset=DGEList(ip$m[,ipind]);ipset=calcNormFactors(ipset[filterByExpr(ipset,design=H),,keep.lib.sizes=FALSE])
stopifnot(nrow(ipset)==18111)
dd=c(2,5,14,28,42,70)
Z=voom(ipset,H,plot=FALSE);fit0=eBayes(contrasts.fit(lmFit(Z,H),makeContrasts(contrasts=paste0("D",dd,"-D0"),levels=H)))
ipB=rbindlist(lapply(seq_along(dd),function(i)data.table(day=dd[i],gene=ipgenes,b=fit0$coefficients[ipgenes,i],q=p.adjust(fit0$p.value[,i],'BH')[ipgenes])))
ipchk=merge(ipB,rd('r3/ribo_IP'),by=c('gene','day'))
stopifnot(nrow(ipchk)==12,max(abs(ipchk$b.x-ipchk$b.y))<1e-7)
save0(ipB,'IP_time');print(dcast(ipB,day~gene,value.var='b'),digits=4)
# Check marker ranks against the same 9383-gene universe.
tab=rd('r4/full_context')[detect_crush>=.1&detect_hemi>=.1]
stopifnot(nrow(tab)==9383)
gRanks=rbindlist(lapply(c("raw","quality","markers"),function(k){
 o=copy(tab)
 o[,c('cr','he'):=list(get(paste0(k,'_crush')),get(paste0(k,'_hemi')))]
 o[,c('rkcr','rkhe'):=list(rank(-cr),rank(-he))]
 o[gene%in%gn,.(gene,cr,he,rkcr,rkhe,model=k)]
}))
save0(gRanks,'regional_ranks')
print(gRanks[gene%in%ipgenes],digits=4)
cat('Finished. No spatial p values computed. Scenarios and omissions reuse the same units.\n')
writeLines(capture.output(sessionInfo()),'tables/r9/session.txt')


# Does a stable difference require all three individual genes to decline?
for (j in seq_along(q))v[,(q[j]):=log1p(x[,q[j]]*1e4/depth)]
v[,c('markerA','markerG'):=list(z$ast,z$glia)]
v[,C3_Q:=C3-C1q]
rules=list()
for(prob in seq(.25,.5,.05)){
 v[,c('a','b'):=list(quantile(markerA,prob),quantile(markerG,prob)),by=key]
 hh=v[,.(a=a[1],b=b[1]),by=key][,.(a=mean(a),b=mean(b)),by=.(site,block,group)]
 for(rule0 in c('relative','day7_fixed','both_fixed',if(prob==.35)'all')){
  U=copy(v[part%chin%c('edge','near','far')])
  if(grepl('fixed',rule0)){
   fx=hh[group=='D7'|rule0=='both_fixed',.(a0=mean(a),b0=mean(b)),by=site]
   U[fx,on='site',c('a','b'):=list(i.a0,i.b0)]
  }
  if(rule0!='all')U=U[markerA>a&markerG>b]
  if(rule0=='relative'&&prob==.35)stopifnot(nrow(U)==9277,all(U$target))
  r=U[,lapply(.SD,function(x)mean(x[part=='edge'])-mean(x[part!='edge'])),by=key,.SDcols=c('C3',q,'C1q','C3_Q','Lipid','Pan')]
  stopifnot(nrow(r)==35,!anyNA(r))
  rr=melt(r,id.vars=key)[,.(x=mean(value)),by=.(site,group,block,variable)]
  rr[,c('rule','cut'):=list(rule0,round(prob,2))]
  rules[[length(rules)+1]]=rr
 }
}
allR=rbindlist(rules)
st=allR[,eff(x,group),by=.(site,variable,rule,cut)]
rt=rd('r8/c1q_rules')[variable=='q0']
ck0=merge(st[variable=='C1q'],rt,by.x=c('site','rule','cut'),by.y=c('site','scenario','cut'))
stopifnot(nrow(ck0)==38,max(abs(ck0$delta-ck0$change))<1e-8)
save0(st,'all_rules')
r0=dcast(st,site+cut+rule~variable,value.var=c('change','lo','hi'))
r1=r0[,.(n=.N,c3_rises=sum(change_C3>0),mean_falls=sum(change_C1q<0),
 opposite=sum(change_C3>0 & change_C1q<0),
 all_three_fall=sum(change_C1qa<0&change_C1qb<0&change_C1qc<0),
 opposite_all=sum(change_C3>0&change_C1qa<0&change_C1qb<0&change_C1qc<0),
 robust_opposite=sum(lo_C3>0&hi_C1q<0),
 robust_opposite_all=sum(lo_C3>0&hi_C1qa<0&hi_C1qb<0&hi_C1qc<0),
 robust_difference=sum(lo_C3_Q>0)),by=site]
print(r1);save0(r1,'rule_counts')
pa=dcast(allR[cut==.35],site+group+block+variable~rule,value.var='x')
a0=pa[,eff(relative-all,group),by=.(site,variable)]
save0(a0,'selection_difference');print(a0[variable%in%c('C3','C1q','C3_Q')],digits=3)
print(st[site=='Epicenter'&rule=='all',.(variable,change,lo,hi)],digits=3)
cat('All sensitivity calculations complete.\n')

