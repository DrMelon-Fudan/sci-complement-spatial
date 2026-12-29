# New exploratory checks of R9. Run from project code with Rscript src/r10/integrate.R.
suppressPackageStartupMessages(library(data.table));setDTthreads(2)
base=if(length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "."
dir.create('tables/r10',showWarnings=FALSE)
put=function(x,n)fwrite(x,file.path("tables/r10",paste0(n,".tsv")),sep="\t",na="NA")
rd=function(f)fread(file.path(base,f),keepLeadingZeros=TRUE)
z=readRDS(file.path(base,'tables/r6/linked_tmp.rds'))
k=c('site','group','block','section')
stopifnot(uniqueN(z$section)==35,nrow(z)==28472,!anyDuplicated(z$barcode))
raw=rd("data/r8/target_counts.tsv.gz")
raw=raw[match(z$barcode,barcode)]
stopifnot(all(raw$barcode==z$barcode),all(z$depth==raw$total))
q=c('C1qa','C1qb','C1qc');pan=c('Aif1','Csf1r','Tyrobp','Lyz2','Spi1','Fcgr1','Itgam','Cd68')
lip=c('Gpnmb','Fabp5','Lpl','Lgals3','Cd9','Trem2','Itgax','Plin2')
gn=c('C3',q,'C4b','Cfb','Cfh','C3ar1','C5ar1',pan,lip)
logmat=log1p(1e4*as.matrix(raw[,..gn])/raw$total)
score=function(M){
 data.table(C3=M[,'C3'],C1q=rowMeans(M[,q]),C4b=M[,'C4b'],Pan=rowMeans(M[,pan]),Lipid=rowMeans(M[,lip]),C1qa=M[,q[1]],C1qb=M[,q[2]],C1qc=M[,q[3]],Cfb=M[,'Cfb'],Cfh=M[,'Cfh'],C3ar1=M[,'C3ar1'],C5ar1=M[,'C5ar1'])
}
sc=score(logmat)
stopifnot(max(abs(z$Pan-sc$Pan),abs(sc$C3-z$C3),abs(sc$Lipid-z$Foam))<1e-8)
v=cbind(z[,c(k,'barcode','depth','det','mt','Mac','MG','Ast','OL','Nr','Vasc','Border','target','ast','glia','dist','zone'),with=FALSE],sc)
v[,band:=fcase(dist==0,'core',dist<=3+1e-9,'edge',dist<=5+1e-9,'adj',dist<=8+1e-9,'far',default='beyond')]
stopifnot(all(v[band=='edge'&target==TRUE,zone]=='Edge'),all(v[band%in%c('far','beyond')&target==TRUE,zone]=='Outer'))
mm=names(sc)
controls=c('depth','det','mt','Mac','MG','Ast','OL','Nr','Vasc','Pan')
calc=function(y,grp){
 e=y[grp=='D7'];l=y[grp!='D7']
 stopifnot(length(e)>=2,length(l)>=2,all(is.finite(y)))
 m=function(a)c(mean(a),(sum(a)-a)/(length(a)-1))
 o=outer(m(l),m(e),'-');p=outer(l,e,'-')
 list(early=mean(e),late=mean(l),change=o[1],lo=min(o),hi=max(o),pairMin=min(p),pairMax=max(p))
}
# Region contrasts calculated first per unit. Then average within group, difference with common weights.
block=function(a){
 a[,Q:=C3-C1q];a[,C3_Pan:=C3-Pan];a[,C1q_Pan:=C1q-Pan];a[,C3_C4b:=C3-C4b]
 a[,D:=C3-Lipid]
 a[,C1q_Lipid:=C1q-Lipid]
 a[,C4b_C1q:=C4b-C1q]
 id=c(k,'test','scale','rule')
 u=melt(a,id.vars=id,variable.name='readout',variable.factor=FALSE)
 u=u[is.finite(value)]
 g=u[,.(v=mean(value),nUnit=.N),by=.(site,group,block,test,scale,rule,readout)]
 l=g[,calc(v,group),by=.(site,test,scale,rule,readout)]
 list(g=g,l=l)
}
# All cases use both bands in all units unless a missing unit is explicitly reported.
basic=function(x,tag,scale='log'){
 a=x[band!='core',lapply(.SD,mean),by=c(k,'band'),.SDcols=mm]
 j=x[band%in%c('far','beyond'),lapply(.SD,mean),by=k,.SDcols=mm];j[,band:='outer'];a=rbind(a,j)
 stopifnot(uniqueN(a$section)==35)
 take=function(b1,b2,what){
  h=a[band==b1];s=a[band==b2];setorderv(h,k);setorderv(s,k)
  si=intersect(h[,.N,by=site][N==fifelse(site=='Epicenter',24L,11L),site],s[,.N,by=site][N==fifelse(site=='Epicenter',24L,11L),site])
  if(!length(si))return(NULL)
  h=h[site%in%si];s=s[site%in%si]
  stopifnot(identical(h$section,s$section))
  cbind(h[,..k],test=what,scale=scale,rule=tag,h[,..mm]-s[,..mm])
 }
 rbindlist(list(take('edge','outer','primary'),take('edge','adj','mid'),take('edge','far','near'),take('adj','far','band_shift')))
}
sets=list()
for(pct in seq(25,50,5)){
 h=v[,.(a=quantile(ast,pct/100),b=quantile(glia,pct/100)),by=k]
 m=h[,.(a=mean(a),b=mean(b)),by=.(site,block,group)]
 for(method in c('local','day7','both')){
  w=if(method=='local')h else m[group=='D7'|method=='both',.(a=mean(a),b=mean(b)),by=site]
  a=w$a[match(if(method=='local')v$section else v$site,if(method=='local')w$section else w$site)]
  b=w$b[match(if(method=='local')v$section else v$site,if(method=='local')w$section else w$site)]
  ids=which(v$ast>a & v$glia>b)
  if(method=='local'&&pct==35)stopifnot(identical(ids,which(v$target)))
  sets[[paste0(method,pct)]]=ids
 }
}
sets[['all']]=seq_len(nrow(v))
counts=rbindlist(lapply(names(sets),function(nm){
 x=v[sets[[nm]]]
 x[,.(edge=sum(band=='edge'),adj=sum(band=='adj'),far=sum(band=='far'),outer=sum(band%in%c('far','beyond'))),by=k][,rule:=nm]
}))
put(counts,'rule_support');print(counts[adj==0|far==0])
U=rbindlist(lapply(names(sets),function(nm)basic(v[sets[[nm]]],nm)))
rr=block(copy(U))
put(rr$l,'rules');put(rr$g,'rule_groups')
# Validate published amounts at primary band across every rule (incl. both studies).
old=rd("tables/r9/all_rules.tsv")
old[,rule:=fifelse(rule=='all','all',paste0(c(relative='local',day7_fixed='day7',both_fixed='both',all='all')[rule],round(100*cut)))]
old[variable=='C3_Q',variable:='Q']
join=merge(old,rr$l[test=='primary'],by.x=c('site','rule','variable'),by.y=c('site','rule','readout'))
stopifnot(nrow(join)==304L,max(abs(join$change.x-join$change.y),abs(join$lo.x-join$lo.y),abs(join$hi.x-join$hi.y))<1e-8)
print(table(rr$l$test,rr$l$site))
print(rr$l[site=='Epicenter'&test=='band_shift'&rule%in%c('local35','both35','day735','all')&readout%in%c('C3','C1q','Q','Pan','C1q_Pan'),.(rule,readout,change,lo,hi)],digits=4)
wide=dcast(rr$l[test=='band_shift'&readout%in%c('C3','C1q','Q','Pan','C1q_Pan')],site+rule~readout,value.var=c('change','lo','hi'))
wide[,largest:=ifelse(abs(change_C3)>abs(change_C1q),'C3','C1q')]
put(wide,'band_attribution')
print(wide[,.(rules=.N,pos=sum(change_Q>0),robust=sum(lo_Q>0),larger_C1q=sum(largest=='C1q'),c1q_neg=sum(change_C1q<0),c1q_neg_robust=sum(hi_C1q<0),minQ=min(change_Q),maxQ=max(change_Q)),by=site])
# Joint co-enrichment in the primary mask, by tissue unit and capture group. No independence assumed.
co=U[test=='primary'&rule=='local35']
put(co,'unit_contrasts')
co0=co[,.(n=.N,C3pos=sum(C3>0),C1qpos=sum(C1q>0),joint=sum(C3>0&C1q>0),joint3=sum(C3>0&C1qa>0&C1qb>0&C1qc>0),C3_larger=sum(C3>C1q),all4lipid=sum(C3>0&C1qa>0&C1qb>0&C1qc>0&Lipid>0)),by=.(site,group)]
print(co0);put(co0,'coenrichment')
# Region changes to pinpoint contribution under the same RNA and unfilt. rules
Z=rbindlist(lapply(c('local35','all'),function(nm){
 x=v[sets[[nm]]]
 a=x[,lapply(.SD,mean),by=c(k,'band'),.SDcols=mm]
 a=rbind(a,x[band%in%c('far','beyond'),lapply(.SD,mean),by=k,.SDcols=mm][,band:='outer'])
 a=a[band!='beyond'];a[,rule:=nm];a
}))
t=melt(Z,id.vars=c(k,'band','rule'),variable.name='readout')
og=t[,.(v=mean(value)),by=.(site,group,block,band,rule,readout)]
oc=og[,calc(v,group),by=.(site,band,rule,readout)]
put(oc,'regions')
print(oc[site=='Epicenter'&readout%in%c('C3','C1q')&band!='core',.(rule,readout,band,change,lo,hi)],digits=3)


# Sensitivity on the same retained units. The adjusted test refits both edge-reference models.
# A model using the two reference bands alone is a different estimand.
reg=function(a,b,vars,typ){
 g=as.integer(a$band=='edge')
 W=if(typ=='full')cbind(1,g,apply(as.matrix(a[,..vars]),2,rank)) else cbind(1,g)
 N=as.matrix(a[,..mm]); if(typ=='rank')N=apply(N,2,rank)/length(g)
 if(typ=='strata'){
  h=pmin(5,ceiling(rank(a$Pan)*5/length(g)))
  wt=rep(0,length(h))
  for(j in unique(h)){
   l=which(h==j&g==1);r=which(h==j&g==0);m=min(length(l),length(r))
   if(m>0){wt[l]=m/length(l);wt[r]=-m/length(r)}
  }
  if(!any(wt>0))stop('no pan overlap')
  y=c(crossprod(wt,N))/sum(wt[wt>0]); names(y)=mm
 }else y=lm.fit(W,N)$coefficients[2,]
 if(typ=='full') y['Pan']=NA_real_
 as.list(y)
}
byfit=function(x,nm,typ){
 y=rbindlist(lapply(c('primary','mid','near'),function(b){
   r=x[band=='edge'|if(b=='primary')band%in%c('far','beyond')else if(b=='mid')band=='adj' else band=='far']
   h=r[,reg(.SD,b,controls,typ),by=k]
   stopifnot(nrow(h)==35)
   h[,c('test','rule','scale'):=list(b,nm,typ)]
 }))
 h=y[test=='near'];j=y[test=='mid'];setorderv(h,k);setorderv(j,k);stopifnot(all(h$section==j$section))
 h[,(mm):=h[,..mm]-j[,..mm]];h[,test:='band_shift']
 rbind(y,h)
}
add=rbindlist(lapply(c('local35','all'),function(nm)rbindlist(lapply(c('full','rank','strata'),function(ty)byfit(v[sets[[nm]]],nm,ty)))))
calc2=block(add)
put(calc2$l,'models')
put(calc2$g,'model_groups')
# Native and matched total UMIs from the identical spot set for each threshold
dep=list()
for(H in c(600,1200,2500,4000)){
 i=which(v$depth>=H&v$band!='core')
 count=as.matrix(raw[i,..gn]);N=raw$total[i]
 K=data.table(x=as.numeric(count),n=rep(N,ncol(count)))
 h=unique(K)
 h[,m:=0];h[x>0,m:={j=seq_len(min(x,H));sum(log1p(1e4*j/H)*dhyper(j,x,n-x,H))},by=.(x,n)]
 K[h,on=.(x,n),m:=i.m];count[]=K$m
 a=v[i];a[,(mm):=score(count)]
 for(tag in c('local35','all')){
  ix=if(tag=='all')seq_along(i) else which(a$target)
  dep[[paste(H,tag)]]=rbind(basic(a[ix],tag,paste0('UMI',H)),basic(v[i[ix]],tag,paste0('same',H)))
 }
}
dr=block(rbindlist(dep))$l
put(dr,'depth')
# Recheck Q through alternate geometry masks used for D
gr=rd("tables/r7/grid_spots.tsv")
x=gr[match(v$barcode,barcode)];stopifnot(all(x$zone==v$zone))
mask=rbindlist(lapply(c('zone','nominal','full'),function(f){
 w=copy(v);w[,band:=fcase(x[[f]]=='Edge','edge',x[[f]]=='Outer','far',default='core')]
 rbindlist(lapply(c('raw','full'),function(ty)w[band!='core',reg(.SD,'outer',controls,ty),by=k][,c('test','scale','rule'):=list('primary',ty,f)]))
}))
ga=block(mask)$l
put(ga,'grid')
print(ga[site=='Epicenter'&readout=='Q',.(scale,rule,change,lo,hi)],digits=4)
# Independently check the direction of Q for all 3 x 3 late/early comparisons and all raw/adjusted comparisons.
r=rd('tables/r9/contrasts.tsv')[metric=='C3_Q'&model%in%c('raw','full')&design%in%c('primary','mid','near')&scale=='log']
for(h in 1:nrow(r)){
 a=if(r$model[h]=='raw')rr$l else calc2$l[scale=='full']
 i=a[rule=='local35'&site==r$site[h]&test==r$design[h]&readout=='Q']
 stopifnot(nrow(i)==1,max(abs(as.numeric(i[,.(change,lo,hi)])-as.numeric(r[h,.(change,lo,hi)])))<1e-8)
}
b=rbind(rr$l[rule%in%c('local35','all')],calc2$l,dr)
put(b,'model_and_depth')
print(b[site=='Epicenter'&test=='band_shift'&readout%in%c('C3','C1q','Q','C1q_Pan')&!startsWith(scale,'same')&rule=='local35',.(scale,readout,change,lo,hi)],digits=4)
p=rr$g[rule=='local35'&test=='primary'&site=='Epicenter'&readout%in%c("Q","C3","C1q","C3_C4b","C1q_Pan")]
comb=merge(p[group=='M2'],p[group=='D7'],by='readout',allow.cartesian=TRUE)
comb[,d:=v.x-v.y]
put(comb,'all_pairs')
print(comb[,.(min=min(d),max=max(d),positive=sum(d>0)),by=readout])
# Adjustment is not a statement of mediation. The within-section split below is only an arithmetic description.
for(bd in c('edge','adj','far','outer')){
 tmp=if(bd=='outer')v[band%in%c('far','beyond')] else v[band==bd]
 if(bd=='edge')out=list()
 out[[bd]]=tmp[,.(n=.N,selected=sum(target),pass=mean(target),selC3=mean(C3[target]),selC1q=mean(C1q[target]),allC3=mean(C3),allC1q=mean(C1q)),by=k][,region:=bd]
}
uu=rbindlist(out)
put(uu,'eligibility')
pu=uu[,.(rate=mean(pass),minN=min(selected),total=sum(n),kept=sum(selected)),by=.(site,group,block,region)]
pu=pu[,.(equal=mean(rate),min=min(minN),pooled=sum(kept)/sum(total),n=sum(kept),all=sum(total)),by=.(site,group,region)]
print(pu,digits=4);put(pu,'support')
writeLines(capture.output(sessionInfo()),'tables/r10/session.txt')


# Split the marker rule. Each single-marker rule uses marginal thresholds of the original unit.
v[,c('A','R'):=list(ast>quantile(ast,.35),glia>quantile(glia,.35)),by=k]
stopifnot(all(v$target==(v$A&v$R)))
ms=list(all=seq_len(nrow(v)),identity=which(v$A),reactivity=which(v$R),both=which(v$target))
ms0=rbindlist(lapply(names(ms),function(n)basic(v[ms[[n]]],n)))
d=block(ms0)
put(d$l,'gate_split')
print(d$l[site=='Epicenter'&test%in%c('band_shift','primary')&readout%in%c('C3','C1q','Q'),.(test,rule,readout,change,lo,hi)],digits=4)
# Direct, two-region analysis without the border. Match pan-myeloid score bins across the reference bands themselves.
# This differs from subtracting two edge contrasts after stratification. It is a diagnostic, not a causal estimate.
panfit=function(x,grp){
 u=as.numeric(x$band=='adj')
 jj=ceiling(rank(x$Pan)*grp/length(u))
 weights=numeric(length(u))
 for(j in unique(jj)){
   l=which(jj==j&u==1);r=which(jj==j&u==0);m=min(length(l),length(r))
   if(m){weights[l]=m/length(l);weights[r]=-m/length(r)}
 }
 vec=as.numeric(crossprod(weights,as.matrix(x[,..mm])))/sum(weights[weights>0]);names(vec)=mm
 c(as.list(vec),list(matched=sum(weights[weights>0]),N=length(u)))
}
mats=rbindlist(lapply(c('all','both'),function(n)rbindlist(lapply(c(1,3,5,10),function(nt){
 g=v[ms[[n]]][band%in%c('adj','far'),panfit(.SD,nt),by=k]
 g[,c('rule','test','scale'):=list(n,'adj_minus_far',paste0('pan',nt))]
}))))
stopifnot(min(mats$matched)>0)
put(mats,'pan_direct_units')
bfit=block(mats[,!c('matched','N')])
put(bfit$l,'pan_direct')
print(bfit$l[site=='Epicenter'&readout%in%c('Q','Pan','C1q_Pan')&scale%in%c('pan1','pan5','pan10'),.(rule,scale,readout,change,lo,hi)],digits=4)
# Examine all versus selected as a paired change, keeping the sign of C1q itself.
direct=rbindlist(lapply(c('band_shift','primary'),function(tp){
 a=rr$g[rule%in%c('local35','all')&test==tp]
 w=dcast(a,site+group+block+test+readout~rule,value.var='v')
 w[,calc(local35-all,group),by=.(site,test,readout)]
}))
put(direct,'paired_selection')
print(direct[site=='Epicenter'&readout%in%c('C1q','C3','Q'),.(test,readout,change,lo,hi)],digits=4)
# Sign reversals of each component versus their difference. Independent of the selection table above.
st=rr$l[test=='primary'&readout%in%c('C3','C1qa','C1qb','C1qc','C1q','Q')]
w=dcast(st,site+rule~readout,value.var=c('change','lo','hi'))
st2=w[,.(k=.N,qpos=sum(lo_Q>0),mean_opposite=sum(change_C3>0&change_C1q<0),all_opposite=sum(change_C3>0&change_C1qa<0&change_C1qb<0&change_C1qc<0),robust=sum(lo_C3>0&hi_C1qa<0&hi_C1qb<0&hi_C1qc<0)),by=site]
print(st2)
p1=rd('tables/r9/fraction_pairs.tsv')
checks=p1[,.(n=.N,positive=sum(IP>Flow),med=median(IP-Flow)),by=variable]
print(checks);put(checks,'fractions')
stopifnot(all(st2[site=='Epicenter',.SD,.SDcols=2:6]==c(19,19,13,12,8)))
cat("Regional checks complete.\n")


# Equal retained mass per unit and band. Include highest of each smoothed marker separately.
# At the boundary tie use one shared fractional weight. Primary outer domain pooled before ranking.
part=function(z,nm){
 lim=sum(z$target);stopifnot(lim>0)
 if(nm=='dual')wt=as.numeric(z$target) else{
   s=z[[nm]];cut=sort(s,decreasing=TRUE)[lim]
   wt=as.numeric(s>cut)+(s==cut)*(lim-sum(s>cut))/sum(s==cut)
 }
 stopifnot(abs(sum(wt)-lim)<1e-7)
 a=colSums(as.matrix(z[,..mm])*wt)/lim
 c(as.list(a),list(pass=lim,overlap=sum(wt*z$target)/lim))
}
eq=rbindlist(lapply(c('dual','ast','glia'),function(tag){
 a=rbind(v[band%in%c('edge','adj','far')],v[band%in%c('far','beyond')][,band:='outer'])
 a[,part(.SD,tag),by=c(k,'band')][,rule:=tag]
}))
put(eq,'matched_mass')
eqc=rbindlist(lapply(c('primary','band_shift'),function(what){
 a=eq[band==if(what=='primary')'edge' else 'adj'];b=eq[band==if(what=='primary')'outer' else 'far']
 setorderv(a,c(k,'rule'));setorderv(b,c(k,'rule'));stopifnot(identical(a$section,b$section),identical(a$rule,b$rule))
 cbind(a[,c(k,'rule'),with=FALSE],scale='log',test=what,a[,..mm]-b[,..mm])
}))
eqres=block(eqc)
put(eqres$l,'matched_results')
tt=dcast(eqres$g,site+test+group+block+readout~rule,value.var='v')
ep=tt[,calc(glia-ast,group),by=.(site,test,readout)]
put(ep,'matched_direct')
print(eqres$l[site=='Epicenter'&readout%in%c('C3','C1q','Q'),.(test,rule,readout,change,lo,hi)],digits=4)
print(ep[site=='Epicenter'&readout%in%c('C3','C1q','Q'),.(test,readout,change,lo,hi)],digits=4)
stopifnot(nrow(eq)==420,nrow(ep)==76)
cat("Equal-retention audit complete.\n")


# Complement comparisons. All signs and all reduced group sets are descriptive.
put(v[,.(barcode,C4b)],'c4map')
put(d$g,'gate_groups');put(eqres$g,'matched_groups');put(bfit$g,'pan_groups')
o=rr$l[test=='primary'&readout%in%c('C3_C4b','C4b_C1q','Q')]
ord=dcast(o,site+rule~readout,value.var=c('change','lo','hi'))
ord[,c('ordered','stable'):=list(change_C3_C4b>0 & change_C4b_C1q>0,lo_C3_C4b>0 & lo_C4b_C1q>0)]
stopifnot(max(abs(ord$change_C3_C4b+ord$change_C4b_C1q-ord$change_Q))<1e-7)
put(ord,'c4_rules')
print(ord[,.(total=.N,ordered=sum(ordered),stable=sum(stable),c4_below_q=sum(change_C4b_C1q<0),always_below=sum(hi_C4b_C1q<0)),by=site])
# Contrasts of series are computed over all omission combinations.
subtab=function(x,sc,tag){
 r=x[rule=='local35'&test=='primary'&scale==sc & readout%in%c('C3','C1q','C4b','C3_C4b','C4b_C1q','Q')]
 y=dcast(r,readout~site,value.var=c('change','lo','hi'))
 y[,.(model=tag,readout,between=change_Epicenter-change_GSE195783,lower=lo_Epicenter-hi_GSE195783,upper=hi_Epicenter-lo_GSE195783)]
}
bt=rbind(subtab(rr$l,'log','raw'),subtab(calc2$l,'full','adjusted'))
put(bt,'series');print(bt)
print(eqres$l[test=='primary' & rule=='glia' & readout=='C3_C4b'])
# Sample coverage. Capture IDs refer to technical labels and are not matched across times.
cov=uu[region=='edge',.(site,group,block,section,border_n=n,border_pass=selected)]
cov[uu[region=='outer'],on=k,c('outer_n','outer_pass'):=list(i.n,i.selected)]
cov[v[,.(n=.N),by=k],on=k,spots:=i.n]
stopifnot(nrow(cov)==35L, sum(cov$spots)==28472)
put(cov,'sampling')
put(og,'region_groups')
print(mats[scale=='pan5',.(N=.N,med=median(2*matched/N),minimum=min(2*matched/N)),by=.(site,rule)])

