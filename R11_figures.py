"""Draw the 14 submission figures from computed values. No raster splicing."""
from r10fig import *
import design, r10fig, r6fig, r7fig, r8fig, r9fig, r4fig, supp, extra
from pypdf import PdfReader
Path('paper').mkdir(exist_ok=True)
design.basename=lambda n:'paper/Figure_'+str(n)
heads={
'1':['Complement RNA in the lesion and surrounding tissue','Shared enrichment across sections and tissue islands'],
'2':['Regional enrichment at day 7 and at later sampling','Separate changes at the border and in outer tissue','Relative change in C3 enrichment compared with C1q and myeloid lipid RNA'],
'3':['Complement transcripts in astrocyte-enriched ribosome fractions','C4b as a comparator for C3 and the three-subunit C1q mean','Contributions of the broader myeloid RNA profile'],
'4':['Border contrasts with and without astrocyte marker selection','Marker priority at equal regional spot weight','Reactive minus identity priority within the same tissue units'],
'5':['Regional changes along a continuous distance gradient','C3 relative to C1q across two reference bands','Separate contributions of C3 and C1q to the reference-band difference'],
'6':['Axial landmarks from section color and matrix RNA','Distance from each landmark to the RNA core median','Axial flank contrasts before and after excluding RNA core sites']}
orig_tag=Page.tag
orig_save=Page.save
def tag(self,x,y,letter,name,sub='',w=464):
    k=str(self.n)
    if k in heads:name=heads[k][ord(letter)-65]
    hue=[teal,violet,rose,blue][(ord(letter)-65)%4]
    self.box(x,y+1,26,26,hue)
    self.ct(x+13,y+21,letter,19,white,True)
    self.txt(x+36,y+21,name,21,navy,True,mw=w-36)
    if sub:self.txt(x+36,y+44,sub,15.5,dim,mw=w-36)
def save(self):
    n=str(self.n)
    self.n='paper_'+n
    orig_save(self)
    self.n=n
    assert len(PdfReader(design.basename(n)+'.pdf').pages)==1
    for i,(x,y,u,v,s) in enumerate(self.labels):
        assert 0<=x<=u<=1000.01 and 0<=y<=v<=self.h+1,(n,s,x,y,u,v)
        for a,b,c,d,t in self.labels[:i]:
            assert min(c,u)<=max(x,a)+.01 or min(d,v)<=max(b,y)+.01,(n,s,t)
    print('Verified',n,len(self.labels),'label boxes')
Page.tag=tag
Page.save=save
init0=Page.__init__
def new(self,n,h):init0(self,{'3':6,'4':3,'6':4,'S3':'S1','S4':'S2'}.get(str(n),n),h)
Page.__init__=new
for plot in [spatial1,main2,fourth,sixth,distance,r6fig.main3,supp.figureS3,extra.s4]:plot()
Page.__init__=init0
# Reuse drawing routines at their original horizontal scale. Only visible
# primitives are drawn. Each layer gets a fresh coordinate origin.
def layer(p,f,top,bottom,offset,letter,heading=None,sub=None):
    class Layer:
        def save(self): pass
        def __getattr__(self,key):
            def draw(*args,**kw):
                y=args[1] if key!='poly' else args[0][0][1]
                if not top<=y<bottom:return
                if key=='tag':args=(*args[:2],letter,heading or args[3],sub or args[4],*args[5:])
                dy=offset-top
                if key=='poly':args=([(x,y+dy) for x,y in args[0]],*args[1:])
                else:
                    args=list(args)
                    args[1]+=dy
                    if key=='seg':args[3]+=dy
                return getattr(p,key)(*args,**kw)
            return draw
    ns=f.__globals__;old=ns['Page'];ns['Page']=lambda *a:Layer()
    try:f()
    finally:ns['Page']=old
p=Page('S3',1150)
layer(p,r8fig.individuals,0,648,0,'A','C3 and the C1q subunits in each capture group')
title(p,659,'B','Changes in regional enrichment for each subunit','Estimates use the same border and outer sites. Bars include the full estimate and capture-group omissions.')
banner(p,722)
for i,s in enumerate(series6):
    x=16+i*497
    ax=grid(p,x+165,804,301,218,-.85,.86,[-.8,-.4,0,.4,.8])
    for j,g in enumerate(['C3','C1qa','C1qb','C1qc','C1q']):
        for k,m in enumerate(['raw','adjusted']):
            y=820+62*j+26*k;c=[navy,orange][k]
            if not k:p.txt(x+2,y+18,g if j<4 else 'C1q mean',16,ink,True)
            p.rt(x+151,y+5,['Raw','Adj.'][k],15,c,True)
            r=one(U+'subunit_models',site=s,variable=g,model=m)
            bar(p,x+467,y,ax,r,c,('delta','lo','hi'))
p.save()
p=Page('S4',1110)
for i,s in enumerate(series6):
    top=11+i*531
    title(p,top,'AB'[i],styles[i]+'   /   Selection rules and complement RNA','Columns give changes in regional enrichment. Q = C3 minus the C1q mean. Min. is the lower omission limit for the two C4b comparisons.')
    ar=[];labs=[]
    for rr,kk,lab in [('relative','local','Local'),('day7_fixed','day7','D7 fixed'),('both_fixed','both','Both fixed'),('all','all','All')]:
        for k in ([35] if rr=='all' else range(25,51,5)):
            a=[num(r9fig.W+'all_rules','change',site=s,variable=g,cut=k/100,rule=rr) for g in ['C3','C1qa','C1qb','C1qc','C1q','C3_Q']]
            r=one(B+'c4_rules',site=s,rule=kk+('' if rr=='all' else str(k)))
            u,v=[float(r[t]) for t in ['change_C3_C4b','change_C4b_C1q']]
            assert abs(u+v-a[-1])<1e-7
            ar.append([a[0],a[0]-u,*a[1:],u,v,min(float(r['lo_C3_C4b']),float(r['lo_C4b_C1q']))])
            labs.append(lab if rr=='all' else lab+' '+str(k))
    p.mat(140,top+78,836,433,ar,labs,['C3','C4b','C1qa','C1qb','C1qc','Mean','Q','C3 − C4b','C4b − C1q','Min.'],lambda a:div(a,.9),3,14.2,1,[2,18],14.3,14.6)
p.txt(19,1083,'Mean = C1q subunit mean. Bold rows show local 35 and all sites.',15,dim)
p.scale(644,1071,303,lambda a:div(2*a-1),['−0.9','0','+0.9'])
p.save()
p=Page('S5',1075)
layer(p,r6fig.imgextra,0,543,0,'A','Image and RNA landmarks across individual sections')
layer(p,r7fig.image7,528,1050,548,'B','Relocating the axial origin and excluding RNA core spots')
p.save()
p=Page('S6',1155)
for j,(table,t,sub) in enumerate([('all_depth','Depth-specific sites','Each UMI target retains all qualifying sites. Native uses the original selection.'),('common_support','Fixed sites at all depths','All columns use the same 7,022 crush and 1,393 hemisection sites with at least 4,000 UMIs.')]):
    top=10+354*j
    title(p,top,'AB'[j],t,sub)
    banner(p,top+55)
    for i,s in enumerate(series6):
        a=[[num(U+table,'delta',site=s,variable=v,**(dict(umi=n or 600,method='expected' if n else 'observed') if not j else dict(umi=n))) for n in [0,600,1200,2500,4000]] for v in ['C3','C1q','Lipid','Pan','C3_C1q','D']]
        p.mat(131+i*497,top+122,354,215,a,['C3','C1q mean','Lipid','Pan-myeloid','Q','D'],['Native','600','1,200','2,500','4,000'],lambda v:div(v,.8),3,16,2,[4],15,16)
title(p,725,'C','Sensitivity to rank transformation and regional pooling','Ranks use midranks within units. Spot and pooled estimates use log expression. Q compares C3 with C1q and D compares C3 with lipid.')
banner(p,787)
for i,s in enumerate(series6):
    a=[[num(r9fig.W+'contrasts','change',site=s,metric=g,model=mod,design='primary',scale=sc) for mod,sc in [('raw','rank'),('full','rank'),('raw','log'),('raw','pooled')]] for g in ['C3','C1q','Lipid','C3_Q','C3_L']]
    p.mat(113+i*497,860,370,204,a,['C3','C1q mean','Lipid','Q','D'],['Rank','Adj. rank','Spot log','Pooled log'],lambda v:div(v,.8),3,16,2,[3],15,15)
p.txt(18,1110,'Color represents the signed estimate in the indicated units.',16,dim)
p.scale(649,1096,296,lambda a:div(2*a-1),['−0.8','0','+0.8'])
p.save()
p=Page('S7',1085)
layer(p,r9fig.direct,0,505,0,'A','Effect of replacing the adjacent reference with a farther band')
layer(p,r10fig.panbands,0,560,510,'B','Changes in the two reference bands under pan-myeloid balancing')
p.save()
p=Page('S8',1120)
layer(p,r4fig.r5,0,637,0,'A','C3 in the context of 9,383 detectable genes')
layer(p,r4fig.s22,492,964,642,'B','How often do other genes reach both C3 thresholds?')
p.save()
