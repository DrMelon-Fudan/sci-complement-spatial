"""Version 1.2.0. Draw all 14 figures from regenerated tables.
Run with Python 3.12. No internet connection required.
"""
from pathlib import Path
from xml.sax.saxutils import escape
import os, math, sys, gzip, csv, io, hashlib, zipfile, functools, statistics, json
import numpy as np
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from pypdf import PdfReader, PdfWriter
import pypdfium2 as pdfium
from PIL import Image
src=Path(__file__).resolve().parent
dest=src.parent/'paper'
for sub in ('Main','Supplement','Review','Source','Preview'): (dest/sub).mkdir(exist_ok=True,parents=True)
fontdir=Path(os.getenv('SCI_FONT_DIR','/System/Library/Fonts/Supplemental'))
for key,n in [('A','Arial'),('B','Arial Bold'),('I','Arial Italic'),('BI','Arial Bold Italic')]:
 fm.registerFont(TTFont(key,str(fontdir/(n+'.ttf'))))

index=list(csv.DictReader(open(src/'source_index.tsv'),delimiter='\t'))
W=174*72/25.4  # logical coordinates
S=165/174  # 165 mm physical width for the assembled plates
rows_log=[];checks={};reports=[];srcused={}
@functools.lru_cache(None)
def read(path):
 data=(src.parent/(path+'.tsv')).read_bytes()
 spec=next(i for i in index if i['source_from_project_root']==path+'.tsv')
 assert hashlib.sha256(data).hexdigest()==spec['sha256']
 rr=list(csv.DictReader(io.StringIO(data.decode('utf-8-sig')),delimiter='\t'))
 assert len(rr)==int(spec['rows'])
 return rr
def data(path):
 srcused[page.num].add(path+'.tsv')
 return read(path)
def rows(path,**k):
 return [r for r in (data(path) if type(path)==str else path) if all(r[x]==str(v) for x,v in k.items())]
def one(path,**k):
 a=rows(path,**k)
 assert len(a)==1,(str(path)[:40],k,len(a))
 return a[0]
def num(path,key,**k):return float(one(path,**k)[key])
T='tables/';U=T+'r8/';V=T+'r9/';B=T+'r10/';F=T+'r6/';R=T+'r7/';E='external/results/';K=T+'r4/'
sites=['Epicenter','GSE195783']
groups=['Crush','Hemisection'];late=['Month 2','Day 28'];abbr=['M2','D28']
iv=['Crush   (D7 to M2)','Hemisection   (D7 to D28)']
def get(s,g,mo='log',test='primary',rule='local35'):
 return one(B+('rules' if mo=='log' else 'models'),site=s,rule=rule,test=test,scale=mo,readout=g)
def ratio(r,key='change'):
 v,l,h=(float(r[i])for i in [key,'lo','hi'])
 assert l-1e-8<=v<=h+1e-8
 return v,l,h
def fmt(v,d=3,sign=False):
 if abs(v)<.5*10**-d:v=0
 return (f'{v:+.{d}f}'if sign else f'{v:.{d}f}').replace('-','−')
def tk(v):return ('%g'%v).replace('-','−')
def rgb(c):return bytes.fromhex(c[1:])
def blend(a,b,t):return '#'+bytes([round(x*(1-t)+y*t)for x,y in zip(rgb(a),rgb(b))]).hex()
def ramp(f,pal):
 v=max(0,min(f,1))*(len(pal)-1);i=min(int(v),len(pal)-2);return blend(pal[i],pal[i+1],v-i)
def lum(c):return sum(w*(v/255/12.92 if v/255<=.04045 else ((v/255+.055)/1.055)**2.4)for w,v in zip([.2126,.7152,.0722],rgb(c)))
dark='#17191E';black='#000000';dim='#444B55';hair='#CBD0D6';faint='#F3F5F7';white='#FFFFFF'
red='#C32052';blue='#2B54BB';jade='#007B70';och='#AA5100';violet='#73389D'
gene={'C3':red,'C4b':jade,'C1q':blue,'C1q mean':blue,'C1qa':blue,'C1qb':blue,'C1qc':blue,'Lipid':och,'Pan':'#4E5F70','Pan-myeloid':'#4E5F70','D':violet,'Q':dark}
zone={'Core':'#443582','Edge':'#FA7823','Outer':'#1BB7AE','Other':'#D8DCE1','No core':'#D8DCE1','QC failed':'#975631','Small island':'#975631'}
zlab=[('Core',zone['Core']),('Border',zone['Edge']),('Outer tissue',zone['Outer']),('Other',zone['Other'])]
pals={'C3':['#EFEEF3','#F9C696','#FA805F','#DA254A','#84053F','#42032C'],'C1q':['#EFEEF3','#C5D8F4','#80A2F0','#4B60CE','#3B269B','#201252'],'C4b':['#EFEEF3','#A1E2D9','#4AC7C0','#009488','#045662','#00333C']}
def div(v,lim=1):return ramp(.5+.5*v/lim,['#28498F','#65A0D6','#C3DFF3','#FBFAF7','#FAD3B4','#F3805D','#AC1743'])
def seq(v,lim):return ramp(v/lim,['#F3F7FB','#BFE2EB','#66B7CC','#325DAB','#232068'])
def width(s,z=7,font='A'):return fm.stringWidth(str(s),font,z)
def selcol(c):return black if lum(c)>.179 else white
def geneital(s):return s in ['C3','C4b','C1qa','C1qb','C1qc']
class Plate:
 def __init__(self,n,h):
  global page
  page=self;self.num=str(n);self.h=h
  assert h<=200*72/25.4
  self.panel='';self.labels=[];self.elements=[];self.issues=[];self.panels=[]
  srcused[self.num]=set()
  self.path=dest/('Supplement' if self.num.startswith('S') else 'Main')/('Figure_'+self.num+'.pdf')
  self.c=Canvas(str(self.path),pagesize=(W*S,h*S),pageCompression=1,invariant=1,initialFontName='A',initialFontSize=7)
  self.c.setTitle('Figure '+self.num+' | '+next(i['description'] for i in index if i['figure']==self.num))
  self.c.setAuthor('')
  self.c.scale(S,S)
  self.c.setLineJoin(1);self.c.setLineCap(0)
  self.svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="165mm" height="{h*S*25.4/72:.4f}mm" viewBox="0 0 {W:.5f} {h}"><title>Figure {n}</title>']
  self.box(0,0,W,h,white)
 def pathstyle(self,col,edge,sw):
  if col:self.c.setFillColor(HexColor(col))
  if edge:
   sw=max(.53,sw)
   assert .5<=S*sw<=1.5
   self.c.setStrokeColor(HexColor(edge));self.c.setLineWidth(sw)
  return f' fill="{col or "none"}"'+(f' stroke="{edge}" stroke-width="{sw}" stroke-linejoin="round"' if edge else '')
 def extent(self,x,y,r,b):
  if min(x,y,W-r,self.h-b)<-.01:self.issues.append(['drawing outside',self.panel,[float(t) for t in [x,y,r,b]]])
 def txt(self,x,y,s,z=7,col=dark,b=False,a='l',it=False,fit=None):
  s=str(s);font=('B' if b else '')+('I' if it else '') or 'A'
  assert all(ord(ch) in fm.getFont(font).face.charWidths for ch in s),('missing glyph',s)
  if fit:z=min(z,fit*z/max(.01,width(s,z,font)))
  z=max(z,6.36)
  if z*S<6-.0001:self.issues.append(['type',s,z])
  w=width(s,z,font);xx=x-w*dict(l=0,c=.5,r=1)[a]
  y0=y-.748*z;y1=y+.194*z
  self.extent(xx,y0,xx+w,y1)
  for x0,t,x1,bm,name,sz in self.labels:
   if min(x1,xx+w)>max(x0,xx)+.08 and min(y1,bm)>max(t,y0)+.08:self.issues.append(['overlap',self.panel,s,name,round(xx,1),round(y,1)])
  self.labels.append((xx,y0,xx+w,y1,s,z))
  rows_log.append((self.num,self.panel,s,round(z*S,3),round(xx*S,2),round(y0*S,2),round((xx+w)*S,2),round(y1*S,2)))
  self.c.setFillColor(HexColor(col));self.c.setFont(font,z);self.c.drawString(xx,self.h-y,s)
  self.svg.append(f'<text x="{xx:.4f}" y="{y:.4f}" font-family="Arial" font-size="{z:.4f}" font-weight="{700 if b else 400}" font-style="{"italic" if it else "normal"}" fill="{col}">{escape(s)}</text>')
 def vertical(self,x,y,s):
  z=7.05;w=width(s,z);yy=y+w/2
  x0=x-z*.748;x1=x+z*.194
  self.extent(x0,yy-w,x1,yy)
  self.labels.append((x0,yy-w,x1,yy,s,z))
  rows_log.append((self.num,self.panel,s,round(z*S,3),*[round(q*S,2)for q in (x0,yy-w,x1,yy)]))
  self.c.saveState();self.c.translate(x,self.h-yy);self.c.rotate(90)
  self.c.setFillColor(HexColor(dark));self.c.setFont('A',z);self.c.drawString(0,0,s);self.c.restoreState()
  self.svg.append(f'<text transform="translate({x} {yy}) rotate(-90)" font-family="Arial" font-size="{z}" fill="{dark}">{escape(s)}</text>')
 def ct(self,x,y,s,*args,**kw):self.txt(x,y,s,*args,a='c',**kw)
 def rt(self,x,y,s,*args,**kw):self.txt(x,y,s,*args,a='r',**kw)
 def box(self,x,y,w,h,c,e=None,sw=.5):
  if w<0:x,w=x+w,-w
  if h<0:y,h=y+h,-h
  self.extent(x,y,x+w,y+h)
  st=self.pathstyle(c,e,sw);self.c.rect(x,self.h-y-h,w,h,stroke=bool(e),fill=bool(c))
  self.svg.append(f'<rect x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}"{st}/>')
 def seg(self,x,y,u,v,c=dark,lw=.55,dash=None):
  self.extent(min(x,u),min(y,v),max(x,u),max(y,v))
  st=self.pathstyle(None,c,lw)
  if dash:self.c.setDash(dash);st+=' stroke-dasharray="'+' '.join(map(str,dash))+'"'
  self.c.line(x,self.h-y,u,self.h-v)
  if dash:self.c.setDash()
  self.svg.append(f'<path d="M{x:.3f} {y:.3f}L{u:.3f} {v:.3f}"{st}/>')
 def poly(self,pts,c,e=None,sw=.5):
  xx,yy=zip(*pts);self.extent(min(xx),min(yy),max(xx),max(yy))
  st=self.pathstyle(c,e,sw);p=self.c.beginPath();p.moveTo(xx[0],self.h-yy[0])
  for x,y in pts[1:]:p.lineTo(x,self.h-y)
  p.close();self.c.drawPath(p,stroke=bool(e),fill=bool(c))
  self.svg.append('<path d="M'+' '.join(f'{x:.3f},{y:.3f}'for x,y in pts)+'Z"'+st+'/>')
 def dot(self,x,y,r,c,e=None,sw=.55):
  self.extent(x-r,y-r,x+r,y+r)
  st=self.pathstyle(c,e,sw);self.c.circle(x,self.h-y,r,stroke=bool(e),fill=bool(c))
  self.svg.append(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r:.3f}"{st}/>')
 def mark(self,x,y,c,k=0,r=2.35):
  if k==0:self.dot(x,y,r,c,white,.5)
  elif k==1:self.poly([(x-r,y),(x,y-r),(x+r,y),(x,y+r)],white,c,.83)
  elif k==2:self.box(x-r*.8,y-r*.8,r*1.6,r*1.6,c,white,.5)
 def head(self,y,L,name,note=''):
  if self.panel:self.svg.append('</g>')
  self.panel=L;self.panels.append(L);self.svg.append('<g id="Panel_'+L+'">')
  self.txt(4,y,L,10.5,black,True);self.txt(19,y-.25,name,8,black,True)
  if note:self.rt(W-5,y-.25,note,6.65,dim)
 def finish(self):
  self.c.showPage();self.c.save()
  self.svg.append('</g></svg>')
  with gzip.GzipFile(str(dest/'Source'/f'Figure_{self.num}.svgz'),'wb',mtime=0)as f:f.write('\n'.join(self.svg).encode())
  exp={i['source_from_project_root']for i in index if i['figure']==self.num}
  assert srcused[self.num]==exp,(self.num,exp-srcused[self.num],srcused[self.num]-exp)
  if self.issues:print(self.num,len(self.issues),self.issues[:10],flush=True)
  reports.append(dict(figure=self.num,panels=''.join(self.panels),height_mm=round(self.h*S*25.4/72,2),width_mm=165,labels=len(self.labels),minimum_pt=round(S*min(t[5]for t in self.labels),3),size=self.path.stat().st_size,issues=self.issues))
  print('Rendered',self.num,len(self.labels),'labels',flush=True)
def legend(p,x,y,pairs,space=12,z=6.75):
 for lab,col in pairs:
  p.box(x,y-5.65,6.3,6.3,col)
  p.txt(x+9,y,lab,z,dark)
  x+=width(lab,z)+9+space
def scale(p,x,y,w,pal,lo,hi,mid=None,h=5,z=6.4):
 for j in range(96):p.box(x+w*j/96,y,w/96+.04,h,pal(j/95))
 p.txt(x,y+h+7,lo,z,dim);p.rt(x+w,y+h+7,hi,z,dim)
 if mid!=None:p.ct(x+w/2,y+h+7,mid,z,dim)
def heat(p,x,y,w,h,v,lim=1,d=3,b=False,sz=6.8,c=None,signed=False,sp=.6):
 c=c or div(v,lim);p.box(x+sp/2,y+sp/2,w-sp,h-sp,c)
 p.ct(x+w/2,y+h/2+sz*.34,fmt(v,d,signed),sz,selcol(c),b)
def matrix(p,x,y,w,rh,arr,labels,cols,lim,d=3,bold=(),sz=6.8,cz=6.8):
 cw=w/len(cols)
 for j,c in enumerate(cols):p.ct(x+cw*(j+.5),y-4,c,cz,dark,True,it=geneital(c),fit=cw-1)
 for j,r in enumerate(arr):
  if labels:
   lab=labels[j];p.rt(x-5,y+rh*(j+.5)+2.3,lab,6.9,dark,j in bold,it=geneital(lab))
  for k,v in enumerate(r):heat(p,x+k*cw,y+j*rh,cw,rh,v,lim,d,j in bold,sz)
def studynames(p,y,xs=(140,375),names=iv):
 for x,name in zip(xs,names):p.ct(x,y,name,7.6,black,True)
def modelkey(p,y,labels=('Unadjusted','Adjusted'),x=355):
 for k,label in enumerate(labels):
  p.mark(x,y-2,dark,k,2.35);p.txt(x+5,y,label,6.65)
  x+=width(label,6.65)+20
def forest(p,y,labels,colors,vals,lo,hi,ticks,rh=20,heads=iv,lw=68,pairs=None,header=True,gaps=(),emph=(),fs=7):
 # One shared set of row labels. Intervals are omission ranges, never CIs.
 n=len(labels);pairs=pairs or []
 left=lw;gap=13;cw=(W-left-gap-6)/2;bw=cw-(63 if pairs else 34)
 Y=lambda j:y+rh*(j+.5)+sum(4 for i in gaps if j>=i)
 bot=Y(n-1)+rh/2
 for i in emph:p.box(15,Y(i)-rh*.5,W-19,rh,faint)
 for i in gaps:p.seg(17,Y(i)-rh*.5-2,W-5,Y(i)-rh*.5-2,hair)
 for i,(lab,c)in enumerate(zip(labels,colors)):
  p.rt(left-8,Y(i)+2.25,lab,fs,dark,i in emph,it=geneital(lab),fit=left-16)
 for k in (0,1):
  x=left+k*(cw+gap)
  X=lambda v:x+(v-lo)/(hi-lo)*bw
  if header:p.ct(x+cw/2,y-16,heads[k],7.45,black,True)
  p.seg(X(0),y,X(0),bot,'#8B939D',.6,[2,1.6])
  p.seg(x,bot,x+bw,bot,black)
  for t in ticks:
   p.seg(X(t),bot,X(t),bot+2.5);p.ct(X(t),bot+10,tk(t),6.45,dim)
  for j,l in enumerate(pairs or ['Estimate']):p.rt(x+cw-(len(pairs or [0])-1-j)*30,y-3.8,l,6.3,dim)
  for i,c in enumerate(colors):
   for j,(v,a,b) in enumerate(vals[k][i]):
    assert lo<=a+1e-8 and b<=hi+1e-8,(p.num,labels[i],a,b)
    yy=Y(i)+(j-.5)*min(7.2,rh*.37) if pairs else Y(i)
    p.seg(X(a),yy,X(b),yy,c,1)
    for z in [a,b]:p.seg(X(z),yy-1.95,X(z),yy+1.95,c,.63)
    p.mark(X(v),yy,c,j,2.55)
    p.rt(x+cw-(len(vals[k][i])-j-1)*30,Y(i)+2.25,fmt(v,3,True),6.65,c,i in emph)
 return bot
def scalenote(p,y,title,limit):
 p.txt(18,y+4,title,6.55,dim)
 scale(p,W-106,y,100,lambda u:div(2*u-1),'−'+tk(limit),'+'+tk(limit),'0',4)
def hexagon(p,x,y,pit,col):
 p.poly([(x+pit*.565*math.sin(i*math.pi/3),y+pit*.565*math.cos(i*math.pi/3)) for i in range(6)],col)
def plotspots(p,rs,ctr,cy,pit,kind,ext=False):
 xx=np.array([float(r['col'])*.5 if ext else float(r['cx']) for r in rs])
 yy=np.array([float(r['row'])*(.75**.5) if ext else -float(r['cy'])for r in rs])
 xy=np.column_stack((xx-(xx.min()+xx.max())/2,yy-(yy.min()+yy.max())/2))
 for (a,b),r in zip(xy,rs):
  c=zone[r['zone']] if kind=='zone' else ramp(float(r[kind])/(3.6 if kind=='C4b' else 4.4),pals[kind])
  hexagon(p,ctr+a*pit,cy+b*pit,pit,c)
 if kind!='zone':
  # Outline the exposed edges of the selected spot mask. Avoid overlaying internal outlines on RNA values.
  points=xy[[r['zone']=='Edge' for r in rs]]
  for a,b in points:
   loc=points-[a,b]
   for j in range(6):
    angle=math.pi*j/3
    if np.any((loc[:,0]-math.cos(angle))**2+(loc[:,1]-math.sin(angle))**2<.46**2):continue
    corners=[(ctr+(a+math.cos(th)/math.sqrt(3))*pit,cy+(b+math.sin(th)/math.sqrt(3))*pit)for th in [angle-math.pi/6,angle+math.pi/6]]
    p.seg(*corners[0],*corners[1],'#363441',.53)


stash=[]
def logv(p,s,g,tag,v):
 if type(v) in (tuple,list):v,lo,hi=v
 else:lo=hi=''
 stash.append((p.num,p.panel,s,g,tag,v,lo,hi))
 return v
def chain(p,pts,c,w=1.1,dash=None):
 for a,b in zip(pts,pts[1:]):p.seg(*a,*b,c,w,dash)
def arr(p,x,y,u,v,c=dark,z=3):
 t=math.atan2(v-y,u-x)
 p.seg(x,y,u-.65*z*math.cos(t),v-.65*z*math.sin(t),c,1.12)
 p.poly([(u,v)]+[(u-z*math.cos(t+r),v-z*math.sin(t+r))for r in [-.49,.49]],c)
def xypos(q,ext=False):
 a=np.array([(float(r['col'])*.5,float(r['row'])*math.sqrt(.75)) if ext else (float(r['cx']),-float(r['cy'])) for r in q])
 return a-(a.max(0)+a.min(0))/2
def spatial(p,q,x,y,w,h,col,ext=False,bar=True,pt=None):
 xy=xypos(q,ext);pt=pt or min((w-3)/(np.ptp(xy[:,0])+1.25),(h-3)/(np.ptp(xy[:,1])+1.25))
 for (u,v),r in zip(xy,q):hexagon(p,x+pt*u,y+pt*v,pt,col(r))
 if bar:p.seg(x+w/2-pt*5,y+h/2+1,x+w/2,y+h/2+1,dark,1.4)
 return pt
def example(t,ext=0):
 if not ext:q=rows(T+'tissue',block='105',group=['D7','M2'][t],slide='A')
 else:q=[r for r in rows(E+'GSE195783_spots',section=['GSM5850303_1','GSM5850305_1'][t]) if r['zone'] not in ('QC failed','Small island')]
 z={r['barcode']:r for r in rows('spatial_examples',section=q[0]['section'])}
 assert len(q)==len(z) and all(z[r['barcode']]['zone']==r['zone'] for r in q)
 return [dict(r,**z[r['barcode']])for r in q]
def plane(p,x,y,w,h,lo,hi,ticks,labels=True):
 Y=lambda v:y+(hi-v)/(hi-lo)*h
 for t in ticks:
  p.seg(x,Y(t),x+w,Y(t),dim if t==0 else '#E1E5E9',.64 if not t else .53)
  if labels:p.rt(x-4,Y(t)+2.1,tk(t),6.65,dim)
 p.seg(x,y,x,y+h,dim,.55)
 return Y
def colbar(p,x,Y,r,c,w=9,openbar=False):
 v,l,h=r if type(r)in (tuple,list) else (r,None,None)
 p.box(x-w/2,Y(0),w,Y(v)-Y(0),blend(white,c,.2) if openbar else c,c if openbar else None,.76)
 if l!=None:
  p.seg(x,Y(h),x,Y(l),black,.7)
  for y in [Y(h),Y(l)]:p.seg(x-2.25,y,x+2.25,y,black,.76)
def rectkey(p,x,y,cs):
 for lab,c in cs:
  p.box(x,y-6,7,6,c);p.txt(x+10,y,lab,6.85)
  x+=width(lab,6.85)+24
def dotbubble(p,x,y,t,lim,rad):
 # Signed encoding: area proportional to magnitude. Open circles are decreases.
 a=rad*math.sqrt(abs(t)/lim)
 if abs(t)<1.e-10:p.dot(x,y,.68,dim)
 elif t<0:p.dot(x,y,a,'#B6D9FA','#2553A4',.84)
 else:p.dot(x,y,a,'#BD2450')
def bubkey(p,x,y,vals,lim,rad):
 for i,v in enumerate(vals):
  dotbubble(p,x,y-2.2,v,lim,rad)
  p.txt(x+rad+3,y,fmt(v,1,True),6.6)
  x+=36+rad
def fillband(p,pts,y0,c):
 p.poly([(pts[0][0],y0),*pts,(pts[-1][0],y0)],c)
def twin(p,x,y,w,h,k):
 g=groups[k];p.ct(x+w/2,y-9,iv[k],7.65,black,True)
def place(y0,raw,eps,maximum):
 yy=sorted(range(len(raw)),key=lambda j:raw[j]);out=[None]*len(yy);b=y0-eps
 for j in yy:out[j]=b=max(raw[j],b+eps)
 b=maximum+eps
 for j in yy[::-1]:out[j]=b=min(out[j],b-eps)
 return out

def fig1():
 p=Plate(1,562)
 p.head(12,'A','Joint distribution of complement RNA after crush','GSE234774    /    Capture group 105, section A')
 legend(p,49,145,zlab,18)
 p.rt(W-5,145,'Outlines, selected border',6.7)
 vals={g:{r['barcode']:float(r[g])for r in data(t)} for g,t in [('C1q',V+'map_scores'),('C4b',B+'c4map')]}
 def dual(a,b):
  u=min(1,max(0,a/4.4));v=min(1,max(0,b/4.4))
  return blend(blend('#14172C','#FF215D',u),blend('#00B5FF','#FFF1E2',u),v)
 for k,t in enumerate(['D7','M2']):
  q=rows(T+'tissue',block='105',group=t,slide='A')
  x=100+194*k;p.ct(x,30,['Day 7','Month 2'][k],7.6,black,True)
  p.box(x-93,36,186,87,'#12162B')
  pit=spatial(p,q,x,79,182,80,lambda r:dual(float(r['C3']),vals['C1q'][r['barcode']]),bar=False,pt=2.53)
  p.seg(x+88-5*pit,118,x+88,118,white,1.42)
 for i in range(30):
  for j in range(30):p.box(417+i*2.1,44+(29-j)*2.1,2.14,2.14,dual(4.4*i/29,4.4*j/29))
 p.ct(449,33,'Joint intensity',7.35,dark,True)
 p.txt(417,116,'0',6.6);p.rt(480,116,'4.4',6.6);p.ct(449,116,'C3',7,red,True,it=True)
 p.rt(414,49,'4.4',6.55);p.rt(414,106,'0',6.55)
 p.vertical(405,76,'C1q mean')
 xx=[115,222,329,436]
 for k in range(2):
  yy=[162,288][k]
  p.txt(5,yy,groups[k],7.6,black,True)
  for x,g in zip(xx,['Regions','C3','C1q mean','C4b']):
   p.ct(x,yy,g,7.7,gene.get(g,black),True,it=geneital(g));p.seg(x-48,yy+4,x+48,yy+4,hair)
  for t in range(2):
   y=[[189,240],[328,399]][k][t]
   time=abbr[k] if t else 'D7'
   if k==0:
    q=rows(T+'tissue',block='105',group=time,slide='A');label='105 A';pit=1.52
   else:
    label=['GSM5850303','GSM5850305'][t];q=[u for u in rows(E+'GSE195783_spots',section=label+'_1')if u['zone'] not in ('QC failed','Small island')];pit=3.39
   rs=[dict(u,C4b=vals['C4b'][u['barcode']],C1q=vals['C1q'][u['barcode']]) for u in q]
   p.txt(5,y-6,late[k] if t else 'Day 7',7.5,black,True)
   p.txt(5,y+4,label,6.45,dim);p.txt(5,y+13,str(len(q))+' spots',6.4,dim)
   for x,g in zip(xx,['zone','C3','C1q','C4b']):plotspots(p,rs,x,y,pit,g,k)
   if t:p.seg(68,y+[22,34][k],68+pit*5,y+[22,34][k],black,1.45)
 p.txt(6,453,'Log-normalized RNA',6.85,dark,True)
 for x,g in zip(xx[1:],['C3','C1q','C4b']):
  scale(p,x-46,444,92,lambda v:ramp(v,pals[g]),'0','3.6' if g=='C4b' else '4.4','1.8' if g=='C4b' else '2.2')
 p.head(482,'B','Joint enrichment of C3 and all three C1q transcripts','One tile per section or island')
 legend(p,20,498,[('All four higher at the border',blue),('Other eligible unit','#F4AD39'),('No qualifying core',zone['Other'])],18)
 for i,s in enumerate(sites):
  for k,t in enumerate(['D7',abbr[i]]):
   x=18+119*(i*2+k)
   r=one(E+'mask_summary',site=s,group=t,mask='standard');a=one(B+'coenrichment',site=s,group=t)
   n,valid,both=int(r['regions']),int(r['paired']),int(a['joint3']);assert int(a['n'])==valid
   for key,val in [('total',n),('eligible',valid),('joint',both)]:logv(p,s,key,t,val)
   p.txt(x,518,groups[i]+'   '+t,7.3,black,True)
   for l in range(n):
    x0=x+106*l/n;p.box(x0,524,106/n-1,11,blue if l<both else '#F4AD39' if l<valid else zone['Other'])
    if l>=valid:p.seg(x0+1,533,x0+106/n-2,526,'#8995A6',.6)
   p.txt(x,549,str(both)+' of '+str(valid)+' eligible',7.2,black,True)
   p.rt(x+105,549,'Total '+str(n),6.7,dim)
 p.finish()
def groupchart(p,y,genes,vals,lo,hi,ticks,rh=27):
 for k in range(2):
  x=55+245*k;w=183
  bot=y+rh*len(genes)
  X=lambda v:x+w*(v-lo)/(hi-lo)
  p.ct(x+w/2,y-8,groups[k]+'   (n = '+str(3-k)+' per time point)',7.4,black,True)
  p.seg(X(0),y,X(0),bot,'#77808C',.58,[2,1.8]);p.seg(x,bot,x+w,bot)
  for t in ticks:p.seg(X(t),bot,X(t),bot+2.5);p.ct(X(t),bot+10,tk(t),6.5)
  for i,g in enumerate(genes):
   c=gene.get(g,dark);mid=y+(i+.5)*rh
   p.rt(x-7,mid+2.1,g,7.1,dark,True,it=geneital(g))
   if i:p.seg(x-2,mid-rh/2,x+w,mid-rh/2,'#E0E4E8')
   for j in range(2):
    a=vals(k,i,j)
    assert lo<=min(a)<=max(a)<=hi and len(a)==3-k
    yy=mid+(j-.5)*rh*.46
    p.seg(X(min(a)),yy,X(max(a)),yy,blend(c,white,.43),.72)
    for m,v in enumerate(a):p.dot(X(v),yy+(m-(len(a)-1)/2)*3.5,1.93,c if j else white,c,.73)
    p.seg(X(np.mean(a)),yy-5.3,X(np.mean(a)),yy+5.3,black,1)
def dotkey(p,y):
 p.dot(290,y-2.2,2,white,dark,.8);p.txt(295,y,'Day 7',6.65)
 p.dot(327,y-2.2,2,dark);p.txt(332,y,'Month 2 or day 28',6.65)
 p.seg(407,y-6,407,y+1,black,1.1);p.txt(412,y,'Group mean',6.65)
def fil(r):return float(r['change'])
def fig2():
 p=Plate(2,541)
 gs=['C3','C4b','C1q']
 p.head(12,'A','Border enrichment across tissue units','Day 7 and later samples are independent')
 p.dot(33,26,1.6,white,dim,.52);p.txt(39,28,'Section or island',6.85)
 p.mark(113,26,dark,1,2.9);p.txt(120,28,'Capture group',6.85)
 p.seg(190,26,205,26,dark,1.28);p.dot(197,26,2.5,dark);p.txt(211,28,'Mean across groups',6.85)
 p.rt(W-6,28,'Enrichment = border − outer RNA',6.75,dim)
 def vg(s,g,t):return sorted(rows(B+'rule_groups',site=s,group=t,readout=g,rule='local35',test='primary',scale='log'),key=lambda v:v['block'])
 for k,s in enumerate(sites):
  x=34+238*k
  p.ct(x+100,44,groups[k]+'   /   '+str(3-k)+' groups per time',7.55,black,True)
  Y=plane(p,x,63,204,95,-.55,1.18,[-.5,0,.5,1])
  for j,g in enumerate(gs):
   a=x+34+j*68;c=gene[g];p.ct(a,57,g,7.5,c,True,it=geneital(g))
   if j:p.seg(a-34,62,a-34,158,hair,.53,[1,2])
   means=[]
   for i,t in enumerate(['D7',abbr[k]]):
    X=a+(-16 if i==0 else 16)
    q=vg(s,g,t);us=rows(B+'unit_contrasts',site=s,group=t,test='primary',scale='log',rule='local35')
    assert len(q)==3-k
    for l,r in enumerate(q):
     sub=rows(us,block=r['block']);v=float(r['v'])
     assert abs(v-np.mean([float(r0[g])for r0 in sub]))<1e-6
     for m,z in enumerate(sub):
      xx=X+(-1 if not i else 1)*(4.8+3*l);u=float(z[g])
      p.dot(xx+(m%2)*1.55,Y(u),1.4,white,blend(c,white,.17),.56)
      logv(p,s,g,z['section'],u)
     p.mark(X+(-1 if not i else 1)*(4.8+3*l),Y(v),c,1,2.55)
     logv(p,s,g,t+' '+r['block'],v)
    av=np.mean([float(r['v'])for r in q]);means.append((X,Y(av)))
    p.ct(X,169,t,6.6,dim)
   chain(p,means,c,1.5)
   for x0,y0 in means:p.dot(x0,y0,2.65,c,white,.53)
 p.vertical(10,109,'Log-normalized RNA')
 for r in rows(B+'rule_groups',site='Epicenter',readout='Q',rule='local35',test='primary',scale='log'):
  logv(p,'Epicenter','C3 minus C1q',r['group']+' '+r['block'],float(r['v']))
 p.head(192,'B','Which region changed?','Above the diagonal, the border gained relative to outer tissue')
 for k,s in enumerate(sites):
  x=39+238*k;w=132;y=219
  p.ct(x+w/2,y-9,iv[k],7.45,black,True)
  X=lambda t:x+(t+.35)/1.4*w;Y=lambda t:y+w-(t+.35)/1.4*w
  p.poly([(x,y),(x+w,y),(x,y+w)],'#FFF0EB')
  p.poly([(x,y+w),(x+w,y),(x+w,y+w)],'#EAF1FA')
  p.seg(x,y+w,x+w,y,dim,.7,[2,2])
  for a in [-.25,0,.5,1]:
   p.rt(x-4,Y(a)+2,tk(a),6.5);p.ct(X(a),y+w+10,tk(a),6.5)
   if a==0:p.seg(x,Y(a),x+w,Y(a),dim,.53);p.seg(X(a),y,X(a),y+w,dim,.53)
  p.seg(x,y,x,y+w);p.seg(x,y+w,x+w,y+w)
  p.ct(x+w/2,y+w+22,'Change in outer RNA',6.9)
  p.vertical(x-25,y+w/2,'Change in border RNA')
  p.ct(x+w+36,y+9,'Border − outer',6.5,dim,True)
  for j,g in enumerate(gs):
   b,o=[num(B+'regions','change',readout=g,rule='local35',band=t,site=s)for t in ['edge','outer']]
   assert abs(b-o-fil(get(s,g)))<1e-7
   for tag,val in [('border',b),('outer',o),('difference',b-o)]:logv(p,s,g,tag,val)
   c=gene[g];a=X(o);h=Y(b)
   p.seg(a,Y(o),a,h,c,1.36)
   p.dot(a,Y(o),2.35,white,c,.78);p.dot(a,h,3.45,c,white,.7)
   if k and j==2:
    p.seg(a+3,h-1.2,a+9,h-9,c,.61)
    p.rt(a+10,h-12,g,7.05,c,True,it=geneital(g))
   else:p.txt(a+5,h+(7 if j==1 else 2.15),g,7.05,c,True,it=geneital(g))
   p.ct(x+w+36,y+26+j*35,g,7.05,c,True,it=geneital(g))
   p.ct(x+w+36,y+37+j*35,fmt(b-o,3,True),8,c,True)
 p.head(395,'C','Complement and lipid contrasts','Whiskers span capture-group omissions')
 rectkey(p,24,412,[('Unadjusted',dark),('Adjusted','#AEB6C7')])
 p.rt(W-7,412,'Q = change in C3 − C1q enrichment     D = change in C3 − lipid enrichment',6.6,dim)
 for k,s in enumerate(sites):
  x=34+k*238;w=206
  p.ct(x+103,429,groups[k],7.45,black,True)
  Y=plane(p,x,437,w,65,-.6,.87,[-.5,0,.4,.8])
  for j,g in enumerate(gs+['Q','D']):
   u=x+(j+.5)*w/5;c=gene[g]
   for m,mo in enumerate(['log','full']):
    r=ratio(get(s,g,mo));logv(p,s,g,mo,r);colbar(p,u+(m-.5)*13,Y,r,c,10,m==1)
   p.ct(u,513,g,7.25,c,True,it=geneital(g))
  p.ct(x+103,530,'Q    '+fmt(fil(get(s,'Q')),3,True)+'  unadjusted     '+fmt(fil(get(s,'Q','full')),3,True)+'  adjusted',7.2,dark,True)
 p.finish()
def fig3():
 p=Plate(3,555)
 p.head(12,'A','Astrocyte RiboTag fractions','GSE241628    /    28 mice, including 4 uninjured controls')
 days=[2,5,14,28,42,70];ns=[5,3,4,4,4,4];gs=['C3','C4b','C1qa','C1qb','C1qc']
 p.ct(121,32,'IP versus uninjured controls',7.55,black,True)
 p.ct(369,32,'IP minus paired flow-through',7.55,black,True)
 Y=plane(p,34,46,168,99,-3.2,8,[-3,0,2,4,6,8])
 p.vertical(10,94,'IP log2 fold change')
 cols=[red,jade,'#134C98','#5B43AD','#1597BD']
 y1=[];X=lambda i:38+i*32
 for i,t in enumerate(days):
  p.ct(X(i),156,t,6.85,dark,True)
  p.ct(X(i),166,'n = '+str(ns[i]),6.5,dim)
 p.ct(118,178,'Day after injury (categorical)',6.8,dim)
 for j,g in enumerate(gs):
  vs=[num(V+'IP_time','b',gene=g,day=t) for t in days]
  for d,v in zip(days,vs):logv(p,'IP',g,'day '+str(d),v)
  pts=[(X(i),Y(v))for i,v in enumerate(vs)]
  chain(p,pts,cols[j],1.3,[3,1.4]if j==3 else None)
  for a,b in pts:p.mark(a,b,cols[j],(0,2,0,1,2)[j],2.22)
  y1.append(Y(vs[-1]))
 for j,v in enumerate(place(47,y1,9.55,142)):
  p.seg(201,y1[j],212,v,cols[j],.75)
  p.txt(215,v+2.2,gs[j],6.87,cols[j] if j!=4 else '#116681',True,it=True)
 x=282;w=161;X=lambda v:x+w*(v+7)/11.5
 p.box(x,45,X(0)-x,99,'#EEF3FD');p.box(X(0),45,x+w-X(0),99,'#FFF1EB')
 p.seg(X(0),45,X(0),144,dim,.64)
 for i,g in enumerate(gs+['C1q']):
  y=52+i*16.6
  r=one(V+'fraction_summary',variable=g);q=rows(V+'fraction_pairs',variable=g)
  vs=sorted([logv(p,'IP minus flow-through',g,u['pairID'],float(u['diff']))for u in q])
  n=sum(float(v)>0 for v in vs);assert len(vs)==28 and int(r['positive'])==n and abs(np.median(vs)-float(r['med']))<1.e-7
  p.rt(x-5,y+2.4,g if i<5 else 'C1q mean',6.85,dark,True,it=i<5)
  c=(cols+[blue])[i]
  placed=[]
  for v in vs:
   u=X(v)
   off=next((o for o in [0,2.35,-2.35,4.7,-4.7,7,-7] if all((u-a)**2+(o-b)**2>2.28**2 for a,b in placed)),0)
   p.dot(u,y+off,1.27,c,white,.53);placed.append((u,off))
  xx=X(np.median(vs));p.seg(xx,y-6,xx,y+6,black,1.02);p.rt(484,y+2.3,str(n)+'/28',7.2,dark,True)
 p.ct(466,42,'IP higher',6.55,dim)
 p.seg(x,144,x+w,144)
 for t in [-6,-4,-2,0,2,4]:p.ct(X(t),155,tk(t),6.7)
 p.ct(x+w/2,167,'Within-mouse difference in log2 CPM',6.85)
 p.head(199,'B','Decomposition of the C3–C1q difference','Two signed components sum to Q')
 for k,s in enumerate(sites):
  x=32+239*k;w=206
  p.ct(x+w/2,218,iv[k],7.6,black,True)
  Y=plane(p,x,236,w,78,-.06,.7,[0,.3,.6])
  for j,mo in enumerate(['log','full']):
   a=x+10+j*105
   u,v,q=[logv(p,s,g,mo,ratio(get(s,g,mo))) for g in ['C3_C4b','C4b_C1q','Q']]
   assert abs(u+v-q)<1.e-7
   p.ct(a+37,231,['Unadjusted','Adjusted'][j],6.9,dim,True)
   for l,(lo,hi,c) in enumerate([(0,u,red),(u,q,jade),(0,q,dark)]):
    xx=a+l*29
    p.box(xx,Y(lo),18,Y(hi)-Y(lo),c)
    if l<2:p.seg(xx+18,Y(hi),xx+29,Y(hi),dim,.7,[2,1])
    p.ct(xx+9,326,fmt(hi-lo,3,True),6.55,c,True)
    if l==1 and hi<lo:arr(p,xx+9,Y(lo)+3,xx+9,Y(hi)-2,white,3)
 rectkey(p,80,342,[('C3 − C4b',red),('C4b − C1q',jade),('Q, C3 − C1q',dark)])
 p.vertical(9,274,'Change in enrichment')
 p.head(365,'C','Myeloid context of C1q','Crush    /    105 A    /    5-pitch scale bars')
 qmap={r['barcode']:float(r['C1q'])for r in data(V+'map_scores')}
 for j,(g,lab,limit)in enumerate([('C1q','C1q mean',4.4),('Pan','Pan-myeloid',2.25),('Foam','Lipid',2.25)]):
  x=76+j*86
  p.ct(x,386,lab,7,black,True)
  pal=['#EEEFF3','#97DCD8','#29ADAF','#2954A4','#271655']
  for i in [0,1]:
   rr=example(i);y=410+i*45
   if j==0:p.rt(30,y+2,['D7','M2'][i],6.8,dark,True)
   spatial(p,rr,x,y,82,38,lambda r:ramp((qmap[r['barcode']]if not j else float(r[g]))/limit,pal))
  scale(p,x-37,484,74,lambda v:ramp(v,pal),'0',str(limit))
 p.ct(162,517,'Log-normalized RNA    /    Gene-set means',6.65,dim)
 for k,s in enumerate(sites):
  x=320+85*k;w=73
  p.ct(x+w/2,386,groups[k],7.0,black,True)
  Y=plane(p,x,396,w,90,-.58,.88,[-.5,0,.4,.8],k==0)
  for j,(g,model,lab,c) in enumerate([('Pan','log','P',gene['Pan']),('Lipid','log','L',och),('C1q_Pan','log','a',blue),('C3_Pan','log','b',red),('Q','strata','Q',dark)]):
   r=ratio(get(s,g,model));logv(p,s,g,model,r)
   xx=x+7+j*14.6;colbar(p,xx,Y,r,c,9)
   p.ct(xx,497,lab,6.8,c,True)
  p.ct(x+w/2,511,'Q  '+fmt(fil(get(s,'Q','strata')),3,True),7.25,dark,True)
 p.txt(19,533,'P, pan-myeloid     L, lipid score     a, C1q − P     b, C3 − P     Q, C3 − C1q after pan-myeloid balancing',6.85,dark)
 p.txt(19,546,'Bars show changes in border enrichment. Whiskers span capture-group omissions.',6.7,dim)
 p.finish()
def fig4():
 p=Plate(4,563)
 p.head(12,'A','Tissue selection and the change in border enrichment')
 bubkey(p,302,13,[-.8,-.2,.2,.8],.9,8.3)
 gs=['C3','C4b','C1q','Q']
 for k,s in enumerate(sites):
  x=95+236*k
  p.ct(x+76,33,iv[k],7.5,black,True)
  for j,g in enumerate(gs):p.ct(x+18+38*j,50,g,7.15,gene[g],True,it=geneital(g))
  for m,(r,lab)in enumerate(zip(['all','identity','reactivity','both'],['No filter','Identity only','Reactive only','Both scores'])):
   y=65+19*m
   if m==3:p.box(x-4,y-9,159,18,'#F1F4F8')
   p.rt(x-8,y+2.3,lab,6.94,dark,m==3)
   for j,g in enumerate(gs):
    v=logv(p,s,g,r,ratio(one(B+'gate_split',site=s,test='primary',rule=r,readout=g)))
    dotbubble(p,x+18+38*j,y,v,.9,8.3)
 p.ct(W/2,144,'Filled red, gain     /     Outlined blue, loss     /     Circle area scales with absolute change',6.7,dim)
 p.head(165,'B','Which spots remain at equal total weight?','Crush    /    105 A    /    5-pitch scale bars')
 pal=['#E2E4E7','#6335AC','#006D68','#EB7432','#343547']
 rectkey(p,38,182,list(zip(['Other','Identity only','Reactive only','Shared selection','Lesion core'],pal)))
 for i in [0,1]:
  q=example(i);x=128+i*236;y=245
  p.ct(x,199,['Day 7','Month 2'][i],7.7,black,True)
  weights=np.zeros((2,len(q)))
  dd=np.array([float(r['dist'])for r in q]);tar=np.array([r['target']=='TRUE' for r in q])
  for band,z in [('edge',(dd>0)&(dd<=3+1e-9)),('outer',dd>5+1e-9)]:
   loc=np.where(z)[0];n=sum(tar[z])
   for j,tag in enumerate(['ast','glia']):
    a=np.array([float(q[l][tag])for l in loc])
    cut=np.sort(a)[-n]
    wt=(a>cut).astype(float)+(a==cut)*(n-sum(a>cut))/sum(a==cut)
    r=one(B+'matched_mass',section=q[0]['section'],band=band,rule=tag)
    assert n==int(r['pass']) and np.allclose(wt.sum(),n)
    assert np.allclose(np.average([float(q[l]['C3'])for l in loc],weights=wt),float(r['C3']))
    weights[j,loc]=wt
  def code(l):return 4 if dd[l]==0 else int(weights[0,l]>0)+2*int(weights[1,l]>0)
  for l,r in enumerate(q):r['code']=code(l)
  spatial(p,q,x,y,211,84,lambda r:pal[r['code']])
  for cate,l in enumerate(['other','identity only','reactive only','shared','core']):logv(p,q[0]['section'],l,'spot count',sum(r['code']==cate for r in q))
  p.ct(x,303,'Shared spots   '+str(sum(r['code']==3 for r in q))+'   /   '+str(sum(r['code']in (1,2,3) for r in q))+' selected by either rule',6.7,dim)
 p.ct(129,328,'Crush   /   Change in enrichment',7.4,black,True)
 p.ct(367,328,'Hemisection   /   Change in enrichment',7.4,black,True)
 for k,s in enumerate(sites):
  x=36+238*k
  Y=plane(p,x,344,201,76,-.6,.91,[-.5,0,.4,.8])
  for j,g in enumerate(gs):
   col=gene[g];a=x+25+50*j
   pts=[]
   for l,rule in enumerate(('ast','glia')):
    r=ratio(one(B+'matched_results',site=s,test='primary',rule=rule,readout=g))
    logv(p,s,g,rule,r)
    xx=a+(-11 if l==0 else 11);pts.append((xx,Y(r[0])))
    p.seg(xx,Y(r[1]),xx,Y(r[2]),blend(col,white,.34),1.35)
    for v in r[1:]:p.seg(xx-2,Y(v),xx+2,Y(v),col,.7)
   chain(p,pts,col,1.3)
   for j1,(u,v)in enumerate(pts):p.mark(u,v,col,j1,2.9)
   p.ct(a,340,g,7,col,True,it=geneital(g))
 modelkey(p,434,('Identity priority','Reactive priority'),168)
 p.head(457,'C','Reactive priority minus identity priority','Difference between selection rules')
 for k,s in enumerate(sites):
  x=33+k*240
  p.ct(x+97,474,groups[k],7.2,black,True)
  for j,g in enumerate(gs):
   v,lo,hi=ratio(one(B+'matched_direct',site=s,test='primary',readout=g))
   orig=[fil(one(B+'matched_results',site=s,test='primary',rule=t,readout=g))for t in ('ast','glia')]
   assert abs(orig[1]-orig[0]-v)<1e-6
   logv(p,s,g,'reactive minus identity',(v,lo,hi))
   y=486+j*16;mid=x+96
   p.rt(x+18,y+2.3,g,6.95,gene[g],True,it=geneital(g))
   p.seg(x+23,y,x+173,y,'#E4E7EB',.6);p.seg(mid,y-7,mid,y+7,dim,.54)
   p.box(mid,y-3.9,v*90,7.8,blend(white,gene[g],.88))
   p.seg(mid+lo*90,y,mid+hi*90,y,dark,.85)
   for vv in [lo,hi]:p.seg(mid+vv*90,y-2.8,mid+vv*90,y+2.8,dark,.8)
   p.rt(x+208,y+2.3,fmt(v,3,True),7,gene[g],True)
  for t in [-.6,0,.6]:p.ct(mid+90*t,552,tk(t),6.65,dim)
 p.finish()
def fig5():
 p=Plate(5,557)
 p.head(12,'A','Complement and lipid gradients from the lesion core','Map bars, 5 spot spacings')
 bc=['#45388B','#F49C44','#1CB8AC','#457CCC','#DDE2E7']
 rectkey(p,53,30,list(zip(['Core','Border, 0–3','Adjacent, 3–5','Farther, 5–8','Beyond 8 pitches'],bc)))
 for k,s in enumerate(sites):
  x=25+k*239;w=214
  p.ct(x+w/2,48,['Crush    /    Month 2    /    105 A','Hemisection    /    Day 28    /    GSM5850305, island 1'][k],7.25,black,True)
  q=example(1,k)
  spatial(p,q,x+w/2,99,w,89,lambda r:bc[sum(float(r['dist'])>v+1e-9 for v in [0,3,5,8])],k)
 p.ct(W/2,164,'Later minus day-7 expression by distance from the nearest core spot',7.7,black,True)
 for k,s in enumerate(sites):
  x=35+237*k;w=208
  p.ct(x+104,180,iv[k],7.55,black,True)
  dY=lambda d:202+(d-1)*21.8
  for i,(a,b) in enumerate([(1,3),(3,5),(5,8)]):
   p.box(x-12,dY(a),6,dY(b)-dY(a),bc[i+1])
   p.box(x-5,dY(a),w+5,dY(b)-dY(a),blend(white,bc[i+1],.095))
  for d in range(1,9):
   p.rt(x-15,dY(d)+2.4,d,6.65,dim)
   if d in [3,5]:p.seg(x-5,dY(d),x+w,dY(d),dim,.55,[2,2])
  for j,g in enumerate(['C3','C4b','C1q','Lipid']):
   u=x+52*j;col=gene[g];p.ct(u+24,195,g,7.3,col,True,it=geneital(g))
   rr=sorted(rows(U+'profiles',site=s,variable=g,selection='eligible',bandwidth=1,scale='observed'),key=lambda r:float(r['radius']))
   assert len(rr)==29
   l0,h0,xt=[(-.3,1.35,[0,.5,1]),(-.4,1,[-.3,0,.8]),(-.65,.65,[-.5,0,.5]),(-.3,.5,[-.2,0,.4])][j]
   X=lambda v:u+2+(v-l0)*44/(h0-l0)
   for r in rr:
    tri=ratio(r,'delta');assert l0<tri[1] and tri[2]<h0
    logv(p,s,g,r['radius']+' pitches',tri)
   pts=lambda h:[(X(float(r[h])),dY(float(r['radius']))) for r in rr]
   p.poly(pts('lo')+pts('hi')[::-1],blend(white,col,.29))
   p.seg(X(0),dY(1),X(0),dY(8),dim,.62,[1.4,1.4]);chain(p,pts('delta'),col,1.48)
   for a,b in pts('delta')[::4]:p.dot(a,b,1.7,col,white,.53)
   yy=dY(8)+4
   p.seg(u+2,yy,u+47,yy,dim,.53)
   for t in xt:
    p.seg(X(t),yy,X(t),yy+2,dim,.53);p.ct(X(t),yy+10,tk(t),6.4,dim)
 p.vertical(8,279,'Distance in spot pitches')
 p.ct(W/2,385,'Change in log-normalized RNA    /    Shading spans capture-group omissions',6.85,dim)
 p.head(407,'B','C3 − C1q by reference band')
 p.txt(19,420,'Q by outer reference',6.75,dim)
 p.dot(109,418,2.5,bc[2]);p.txt(115,420,'Adjacent',6.65)
 p.mark(163,418,bc[3],1,2.7);p.txt(170,420,'Farther',6.65)
 X=lambda v:83+v*195
 for i,s in enumerate(sites):
  y=448+54*i;p.txt(17,y-12,groups[i],7.3,black,True)
  for j,m in enumerate(['log','full']):
   a=[logv(p,s,'Q',t+' '+m,ratio(get(s,'Q',m,t)))for t in ('mid','near','band_shift')]
   assert abs(a[1]-a[0]-a[2])<1e-6
   yy=y+j*16;p.rt(72,yy+2,['Raw','Adjusted'][j],6.8)
   p.seg(X(0),yy,X(.6),yy,'#D6DAE1',.62);p.seg(X(a[0]),yy,X(a[1]),yy,dim,1.13)
   p.dot(X(a[0]),yy,2.75,bc[2]);p.mark(X(a[1]),yy,bc[3],1,3.3)
   p.rt(241,yy+2,fmt(a[2],3,True),7,dark,True)
 for t in [0,.2,.4,.6]:p.ct(X(t),536,tk(t),6.65)
 p.rt(241,536,'Shift',6.55,dim)
 p.panel='C';p.panels.append('C');p.svg.append('</g><g id="Panel_C">')
 p.txt(252,407,'C',10.5,black,True);p.txt(266,407,'Components of the reference shift',8,black,True)

 for j,g in enumerate(['C3','C1q','Q']):p.ct(359+47*j,427,g,7.2,gene[g],True,it=geneital(g))
 for i,s in enumerate(sites):
  y=448+54*i;p.txt(266,y-12,groups[i],7.3,black,True)
  for j,m in enumerate(['local35','all']):
   yy=y+j*16;p.txt(266,yy+2,['Both scores','No filter'][j],6.8)
   a=[logv(p,s,g,m,ratio(get(s,g,'log','band_shift',m)))for g in ['C3','C1q','Q']]
   assert abs(a[0]-a[1]-a[2])<1e-6
   for l,(g,v) in enumerate(zip(['C3','C1q','Q'],a)):
    xx=359+47*l;p.seg(xx-20,yy,xx+20,yy,hair,.62);p.seg(xx,yy-6,xx,yy+6,dim,.57)
    p.box(xx,yy-3.9,69*v,7.8,gene[g])
 for j in range(3):
  for u in [-.2,0,.2]:p.ct(359+47*j+u*69,536,tk(u),6.4,dim)
 p.ct(W/2,551,'Shift = Q using the farther band minus Q using the adjacent band',6.8,dim)
 p.finish()
def locations(t):return sorted(rows(F+'image_locations',group=t,width=3),key=lambda v:v['section'])
def fig6():
 p=Plate(6,522)
 p.head(12,'A','Image and RNA landmarks in the same sections','Crush   ·   105 A')
 photo={r['barcode']:r for r in data('data/r6/photo')}
 studynames(p,32,(97,254,412),['Tissue color and image peak','RNA regions and core median','Axial bands after core exclusion'])
 for k,t in enumerate(['D7','M2']):
  l=one(F+'image_locations',group=t,width=3,section=['105_A_7days_1','105_A_2months_1'][k])
  rs=rows(F+'image_points',section=l['section'])
  ax=np.array([float(r['axis'])for r in rs])
  gap=np.abs(ax-float(l['focus']))
  assert (len(rs),sum((gap>3)&(gap<=6)),sum(gap>8),sum((gap>3)&(gap<=6)&np.array([r['zone']!='Core' for r in rs])))==[(831,130,501,94),(999,122,685,98)][k]
  xy=np.array([[float(r['px']),float(r['py'])]for r in rs])
  b=np.linalg.svd(xy-xy.mean(0),full_matrices=False)[2][0]
  if b[0]<0:b=-b
  tr=(xy-xy.mean(0))@np.array([-b[1],b[0]])/float(photo[rs[0]['barcode']]['pitch'])
  tr-=(min(tr)+max(tr))/2
  pitch=min(145/(max(abs(ax))*2+1),58/(np.ptp(tr)+1))
  y=72+67*k
  p.txt(4,y+2,t,7.6,black,True)
  for j,x in enumerate([97,254,412]):
   for u,v,r in zip(ax,tr,rs):
    c=zone[r['zone']] if j else '#'+bytes(round(float(photo[r['barcode']][key]))for key in 'rgb').hex()
    if j==2:
     dd=abs(u-float(l['focus']))
     c='#534582' if r['zone']=='Core' else '#F58029' if 3<dd<=6 else '#1AA9A4' if dd>8 else '#D6D9E0'
    p.dot(x+u*pitch,y+v*pitch,pitch*.485,c)
   a=x+float(l[['focus','center','focus'][j]])*pitch
   p.seg(a,y-28,a,y+28,white,1.5);p.seg(a,y-28,a,y+28,black,.78);p.poly([(a-2.4,y-32.5),(a+2.4,y-32.5),(a,y-28)],black)
  p.seg(482-pitch*5,y+28,482,y+28,black,1.4)
 legend(p,35,183,zlab,10)
 legend(p,262,183,[('Excluded core','#534582'),('Flank','#F58029'),('Distant','#1AA9A4'),('Unused','#D6D9E0')],9)
 p.txt(34,197,'Bars, 5 spot spacings',6.65,dim);p.rt(W-8,197,'Axial distance from image peak    /    Flank, (3, 6] pitches    /    Distant, >8 pitches',6.7,dim)
 p.head(217,'B','Distance from the RNA core median','Paired landmarks within each section')
 for i,g in enumerate(['D7','M2']):
  x=36+239*i;w=199
  p.ct(x+100,236,['Day 7','Month 2'][i],7.5,black,True)
  rs=locations(g)
  Y=plane(p,x,245,w,82,0,14.5,[0,3,6,9,12])
  for j,r in enumerate(rs):
   xx=x+8+16.6*j
   a=logv(p,g,'midpoint',r['section'],float(r['mid']));b=logv(p,g,'image',r['section'],float(r['gap']))
   assert a<14.5 and b<14.5
   p.seg(xx,Y(a),xx,Y(b),'#ABB1C1',1.2)
   p.mark(xx,Y(a),dim,1,2.5);p.dot(xx,Y(b),2.46,och,white,.6)
   if b>3:p.dot(xx,Y(b),4.1,None,red,.85)
   p.ct(xx,338,r['section'][4],6.5,dim)
  for j,lab in enumerate(['078','105','106']):
   p.seg(x+66.4*j+2,341,x+66.4*(j+1)-2,341,dim)
   p.ct(x+66.4*(j+.5),351,lab,6.6,dark,True)
  m=[np.median([float(r[n])for r in rs])for n in ['mid','gap']]
  p.ct(x+100,365,'Median offset    '+fmt(m[0],2)+'  vs  '+fmt(m[1],2)+' pitches',7.05,dark,True)
 p.vertical(10,286,'Absolute offset (pitches)')
 p.mark(130,377,dim,1,2.45);p.txt(137,379,'Midpoint',6.85)
 p.dot(189,377,2.46,och);p.txt(195,379,'Image peak',6.85)
 p.dot(256,377,3.6,None,red,.85);p.txt(264,379,'Image offset >3 pitches',6.85)
 p.head(400,'C','Change in flank minus distant RNA','Month 2 minus day 7')
 def comp(k,g):
  if g in ['q0','d0']:return ratio(one(U+'c1q_axial',scenario=k,variable=g),'delta')
  return ratio(one(R+'flank_reanalysis',analysis=k,metric=g))
 modelkey(p,416,['Image only','RNA core excluded'],55)
 Y=plane(p,34,427,250,68,-.51,1.36,[-.4,0,.4,.8,1.2])
 for i,(g,label) in enumerate(zip(['C3','q0','Foam','d0','D'],['C3','C1q','Lipid','Q','D'])):
  x=59+50*i;c=gene[label]
  for j,kk in enumerate(['focus','excl_core']):
   v,lo,hi=comp(kk,g)
   logv(p,'Epicenter',label,kk,(v,lo,hi));xx=x-6+j*12
   p.seg(xx,Y(0),xx,Y(v),blend(c,white,.65),1.46)
   p.seg(xx,Y(lo),xx,Y(hi),c,.86)
   for a in [lo,hi]:p.seg(xx-2.6,Y(a),xx+2.6,Y(a),c,.72)
   p.mark(xx,Y(v),c,j,3.27)
  p.ct(x,507,label,7.2,c,True,it=geneital(label))
 p.txt(311,417,'C3 − C1q by landmark',7.4,black,True)
 for j,(k,lab) in enumerate([('midpoint','Midpoint'),('mirror','Reflected peak'),('focus','Image peak'),('excl_core','Core excluded')]):
  v=num(U+'c1q_axial','delta',scenario=k,variable='d0')
  logv(p,'Epicenter','Q',k,v)
  y=434+20*j;p.txt(311,y+2,lab,6.85,dark,j>=2)
  p.box(369,y-4,v*86,8,[hair,'#9EAAC0',blue,jade][j])
  p.rt(485,y+2.3,fmt(v,3,True),7,dark,True)
 p.seg(369,503,455,503,dim)
 for t in [0,.5,1]:p.ct(369+86*t,514,tk(t),6.45,dim)
 p.finish()
def figS1():
 p=Plate('S1',496)
 masks=data('data/local/mask')
 for k,g in enumerate(['D7','M2']):
  y=12+242*k
  p.head(y,'AB'[k],['Crush, day 7','Crush, month 2'][k])
  legend(p,244,y,zlab,14)
  for j,b in enumerate(['078','105','106']):
   x=100+156*j
   p.ct(x,y+18,'Capture group '+b,7.3,black,True);p.seg(x-71,y+22,x+71,y+22,hair)
   for i,l in enumerate('ABCD'):
    rs=rows(T+'tissue',block=b,slide=l,group=g)
    ref=one(masks,section=rs[0]['section'])
    assert len(rs)>100
    for tag,zo in [('core','Core'),('edge','Edge'),('outer','Outer')]:
     a=sum(r['zone']==zo for r in rs)
     assert a==int(ref[tag])
     logv(p,g,zo,rs[0]['section'],a)
    yy=y+49+49*i
    if j==0:p.ct(14,yy+2.3,l,7.5,black,True)
    plotspots(p,rs,x,yy,1.76,'zone')
 p.seg(454,481,462.8,481,black,1.4)
 p.txt(16,487,'GSE234774     ·     Section rows A–D within each capture group',6.75,dim)
 p.rt(445,485,'5 spot spacings',6.5,dim)
 p.finish()
def figS2():
 p=Plate('S2',461)
 p.head(12,'A','Tissue coverage in hemisection arrays','GSE195783   ·   7,514 barcodes')
 legend(p,19,30,zlab[:3]+[('Other or no core',zone['Other']),('Below QC or size cutoff',zone['QC failed'])],18)
 ids=['GSM5850303','GSM5850307','GSM5850305','GSM5850309']
 sets=[rows(E+'GSE195783_spots',block=t) for t in ids]
 xy=[[(float(q['col'])*.5,float(q['row'])*math.sqrt(.75)) for q in rs]for rs in sets]
 mx=np.array([q for block in xy for q in block])
 x0,y0=(mx.max(0)+mx.min(0))/2;step=min(205,123*np.ptp(mx[:,0])/np.ptp(mx[:,1]))/(np.ptp(mx[:,0])+1)
 for i,t in enumerate(ids):
  x=127+241*(i%2);y=50+154*(i//2);r=one(E+'GSE195783_flow',block=t)
  p.txt(x-107,y,t,7.3,dark,True);p.rt(x+107,y,'Day '+r['group'][1:],7.3,dark,True)
  assert len(sets[i])==int(r['n'])==int(one(E+'GSE195783_qc_archives',id=t)['grid_matches'])
  for (a,b),u in zip(xy[i],sets[i]):hexagon(p,x+(a-x0)*step,y+67+(b-y0)*step,step,zone[u['zone']])
  p.seg(x-107,y+127,x-107+5*step,y+127,black,1.25)
  p.ct(x,y+139,'{n} input     {included} retained     {edge} border spots'.format(**r),6.8,dim)
 p.head(368,'B','Eligibility by capture area','Bars in A, 5 spot spacings')
 for i,txt in enumerate(['Array','Day','Major islands','Eligible','C3 and lipid higher','Border spots','Outer spots']):p.ct([54,112,166,236,300,373,446][i],387,txt,6.9,dark,True)
 p.seg(17,391,W-6,391,dark)
 for i,t in enumerate(ids):
  r=one(E+'GSE195783_flow',block=t);u=one(E+'GSE195783_regions',block=t)
  count=sum(1 for sect in set(q['section']for q in sets[i]) if sum(1 for a in sets[i] if a['section']==sect and a['zone'] not in ('QC failed','Small island'))>=80)
  assert count==4
  for lab,val in zip(['input','retained','islands','eligible','C3 and lipid','border','outer'],[r['n'],r['included'],count,u['n'],u['bothPos'],r['edge'],r['outer']]):logv(p,t,lab,r['group'],int(val))
  if i==2:p.seg(17,421,W-6,421,hair)
  for j,value in enumerate([t,r['group'][1:],count,u['n'],u['bothPos'],r['edge'],r['outer']]):p.ct([54,112,166,236,300,373,446][j],401+15*i,value,7,black,j in [3,4])
 p.seg(17,451,W-6,451,black)
 p.finish()


def figS3():
 p=Plate('S3',488)
 p.head(12,'A','Border enrichment by capture group');dotkey(p,12)
 gg=['C3','C1qa','C1qb','C1qc','C1q mean','Lipid','C3 − C1q']
 def vals(i,j,k):
  g=['C3','C1qa','C1qb','C1qc','C1q','Lipid','C3_C1q'][j]
  return [logv(p,sites[i],g,r['group']+' '+r['block'],float(r[g]))for r in rows(U+'subunit_groups',site=sites[i],model='raw',group=['D7',abbr[i]][k])]
 groupchart(p,40,gg,vals,-.94,1.13,[-.8,-.4,0,.4,.8],28)
 p.ct(W/2,260,'Border minus outer expression (log-normalized units)',6.85,dim)
 p.head(291,'B','Temporal changes in C3 and the C1q subunits');modelkey(p,291)
 gg=gg[:5];a=[[[ratio(one(U+'subunit_models',variable=g.split()[0],site=s,model=m),'delta')for m in ['raw','adjusted']]for g in gg]for s in sites]
 for k,s in enumerate(sites):
  for j,g in enumerate(gg):
   for u,lab in enumerate(['raw','adjusted']):logv(p,s,g,lab,a[k][j][u])
 forest(p,328,gg,[red]+[blue]*4,a,-.85,.86,[-.8,-.4,0,.4,.8],24,lw=58,pairs=['Raw','Adj.'],emph=[4],gaps=[4])
 p.ct(W/2,479,'Later minus day-7 enrichment. Intervals include capture-group omissions.',6.65,dim)
 p.finish()
def figS4():
 p=Plate('S4',566)
 for i,s in enumerate(sites):
  y=12+271*i
  p.head(y,'AB'[i],iv[i]+'    ·    Tissue selection rules','Change in border enrichment')
  ar=[];labs=[]
  for rr,kk,lab in [('relative','local','Local'),('day7_fixed','day7','D7 fixed'),('both_fixed','both','Both fixed'),('all','all','All sites')]:
   for k in ([35] if rr=='all' else range(25,51,5)):
    a=[num(V+'all_rules','change',site=s,variable=g,cut=k/100,rule=rr)for g in ['C3','C1qa','C1qb','C1qc','C1q','C3_Q']]
    r=one(B+'c4_rules',site=s,rule=kk+(''if rr=='all'else str(k)))
    u,v=[float(r[q])for q in ['change_C3_C4b','change_C4b_C1q']]
    assert abs(u+v-a[-1])<1e-7
    ar.append([a[0],a[0]-u,*a[1:],u,v,min(float(r['lo_C3_C4b']),float(r['lo_C4b_C1q']))])
    labs.append(lab if rr=='all'else lab+' '+str(k))
  assert len(ar)==19
  labs2=['C3','C4b','C1qa','C1qb','C1qc','C1q','Q','C3 − C4b','C4b − C1q','Lower limit']
  for j,r in enumerate(ar):
   for lab,t in zip(labs2,r):logv(p,s,lab,labs[j],t)
  for j,z in enumerate(['Within unit','Day 7 fixed','Both times fixed']):
   x=32+j*133
   p.ct(x+57,y+20,z,7.4,dark,True)
   Y=plane(p,x,y+30,114,78,-.78,.95,[-.6,-.3,0,.3,.6,.9],not j)
   if not j:p.seg(x+45,Y(-.78),x+45,Y(.95),dim,.63,[2,1.6])
   for l,c in zip([0,1,5,6],[red,jade,blue,dark]):
    pts=[(x+5+20*k,Y(ar[j*6+k][l]))for k in range(6)]
    chain(p,pts,c,1.25,[2.6,1.45] if l==6 else None)
    for u,v in pts:p.mark(u,v,c,1 if l==6 else 2 if l==1 else 0,2.32)
   for k in range(6):p.ct(x+5+20*k,y+120,str(25+k*5),6.65,dim)
  p.ct(456,y+20,'No filter',7.2,dark,True)
  for j,g in enumerate([0,1,5,6]):
   p.ct(425,y+37+j*21,labs2[g],6.75,gene[labs2[g]],True,it=geneital(labs2[g]))
   p.rt(486,y+37+j*21,fmt(ar[-1][g],3,True),7.1,gene[labs2[g]],True)
  for j,lab in enumerate(['Within unit','Day 7 fixed','Both times fixed','All']):
   xx=91+123*j
   if j==3:xx=460
   else:xx+=47.5
   p.ct(xx,y+142,lab,6.95,dark,True)
  for j,g in enumerate([2,3,4,7,8,9]):
   yy=y+155+15.4*j
   p.rt(73,yy+2.3,labs2[g],7.0,dark,j==5,it=geneital(labs2[g]))
   if j==3:p.seg(13,yy-7.9,W-8,yy-7.9,hair)
   for m,r in enumerate(ar):
    xx=91+m*19+(m//6)*9
    if m==18:xx=460
    p.box(xx-8.9,yy-6.89,17.8,13.78,div(r[g],.65))
    if j==5 and r[g]>0:p.dot(xx,yy,1.42,selcol(div(r[g],.65)))
    if not j and m!=18:p.ct(xx,y+252,str(25+m%6*5),6.4,dim)
  p.box(91+2*19-9.5,y+147.4,19,92.8,None,black,.85)
 rectkey(p,13,551,[('C3',red),('C4b',jade),('C1q',blue),('Q',dark)])
 p.txt(198,551,'Marker percentile    /    Outline, primary rule',6.6,dim)
 scale(p,382,544,100,lambda z:div(2*z-1),'−0.65','+0.65','0')
 p.finish()
def figS5():
 p=Plate('S5',479)
 p.head(12,'A','Axial position relative to the section midpoint')
 p.dot(309,9.5,2.45,och);p.txt(315,12,'Image peak',6.7);p.seg(380,6,380,13,blue,1.5);p.txt(385,12,'RNA core median',6.7)
 for k,g in enumerate(['D7','M2']):
  x=48+243*k;w=186
  X=lambda t:x+w*(t+15)/30
  p.ct(x+w/2,32,['Day 7','Month 2'][k],7.55,black,True)
  p.seg(X(0),40,X(0),230,'#838B96',.55,[2,2])
  for i,r in enumerate(locations(g)):
   for name in ['focus','center']:logv(p,g,name,r['section'],float(r[name]))
   yy=48+i*15.8
   a,b=X(float(r['focus'])),X(float(r['center']))
   if i in [4,8]:p.seg(x-35,yy-7.8,x+w,yy-7.8,hair,.6)
   p.rt(x-8,yy+2.4,r['section'][:5].replace('_',' '),6.85,dark)
   p.seg(a,yy,b,yy,dim,.87);p.dot(a,yy,2.7,och,white,.5);p.seg(b,yy-4,b,yy+4,blue,1.45)
  p.seg(x,230,x+w,230)
  for z in range(-15,16,5):p.seg(X(z),230,X(z),232.5);p.ct(X(z),241,tk(z),6.6)
  p.ct(x+w/2,254,'Axial position (pitches)',6.7)
 p.head(281,'B','Flank minus distant expression at alternative origins','Month 2 minus day 7')
 a=[]
 for f,k in [('flank_reanalysis','midpoint'),('flank_reanalysis','mirror'),('flank_reanalysis','focus'),('flank_reanalysis','excl_core'),('high_exclusion','high')]:
  a.append([num(R+f,'change',analysis=k,metric=g)for g in ['C3','Foam','Pan','D','C3_Pan','Lipid_Pan']])
 gs=['C3','Lipid','Pan','C3 − lipid','C3 − pan','Lipid − pan']
 names=['Midpoint','Reflected','Image','600 px','2,000 px']
 pal=[red,och,gene['Pan'],violet,'#B82F77',blue]
 for j,row in enumerate(a):
  x=32+92*j
  p.ct(x+40,310,names[j],7.4,black,True)
  p.ct(x+40,322,'Core excluded' if j>=3 else 'Core retained',6.7,dim)
  Y=plane(p,x,334,80,95,-.8,1.22,[-.6,0,.5,1],not j)
  for k,(g,v,col)in enumerate(zip(gs,row,pal)):
   logv(p,'Epicenter',g,names[j],v)
   xx=x+7+13.2*k;colbar(p,xx,Y,v,col,9)
   p.ct(xx,441,str(k+1),6.6,col,True)
 rectkey(p,25,465,[(str(i+1)+'  '+g,pal[i]) for i,g in enumerate(gs)])
 p.vertical(9,383,'RNA change')
 p.finish()
def figS6():
 p=Plate('S6',548)
 for j,(tab,heading,ex)in enumerate([('all_depth','Depth-specific spot sets','Sites meeting each UMI threshold'),('common_support','Fixed spot sets across all depths','7,022 crush spots and 1,393 hemisection spots')]):
  y=12+177*j;p.head(y,'AB'[j],heading,ex)
  studynames(p,y+30,(137,378))
  for i,s in enumerate(sites):
   a=[[num(U+tab,'delta',site=s,variable=v,**(dict(umi=n or 600,method='expected' if n else 'observed') if not j else dict(umi=n)))for n in [0,600,1200,2500,4000]]for v in ['C3','C1q','Lipid','Pan','C3_C1q','D']]
   x=32+240*i
   gs=['C3','C1q','Lipid','Pan','Q','D'];ticks=['Native','600','1,200','2,500','4,000']
   for m in range(2):
    xx=x+109*m;Y=plane(p,xx,y+53,97,84,*([-.48,.53,[-.4,0,.4]] if m==0 else [-.05,.91,[0,.4,.8]]),m==0)
    p.ct(xx+47,y+46,'RNA scores' if m==0 else 'Differences',6.85,dim,True)
    if m==1:
     for v in [0,.4,.8]:p.rt(xx-1.9,Y(v)+2,tk(v),6.42,dim)
    p.seg(xx+15,y+53,xx+15,y+137,dim,.53,[2,2])
    for l in ([0,1,2,3] if m==0 else [4,5]):
     g=gs[l];col=gene[g]
     pts=[(xx+5+21.5*d,Y(v))for d,v in enumerate(a[l])]
     chain(p,pts[1:],col,1.25,[2.6,1.45] if l in [3,5] else None)
     for d,(u,v)in enumerate(pts):
      assert y+52.99<=v<=y+137.01
      logv(p,s,g,ticks[d],a[l][d]);p.mark(u,v,col,[0,2,0,1,0,1][l],2.48)
    for d,lab in enumerate(['N','600','1.2k','2.5k','4k']):p.ct(xx+5+21.5*d,y+149,lab,6.4,dim)
  rectkey(p,40,y+164,[(g,gene[g]) for g in ['C3','C1q','Lipid','Pan','Q','D']])
  p.rt(W-10,y+164,'N, native     /     k, 1,000 UMIs',6.45,dim)
 p.head(373,'C','Ranks and pooled counts','Q = C3 − C1q      D = C3 − lipid score')
 studynames(p,391,(137,378))
 for i,s in enumerate(sites):
  x=34+240*i
  for j,(model,sc,n)in enumerate([('raw','rank','Rank'),('full','rank','Adj. rank'),('raw','log','Spot log'),('raw','pooled','Pooled log')]):
   a=x+53*j
   p.ct(a+23,405,n,6.7,dark,True)
   if j==2:p.seg(a-6,395,a-6,514,hair)
   Y=plane(p,a,418,45,78,-.37,.74,[-.3,0,.3,.6],not j)
   for l,(v,g) in enumerate(zip(['C3','C1q','Lipid','C3_Q','C3_L'],['C3','C1q','Lipid','Q','D'])):
    val=num(V+'contrasts','change',site=s,metric=v,model=model,design='primary',scale=sc)
    logv(p,s,g,n,val);colbar(p,a+5+l*8.8,Y,val,gene[g],6.7)
  p.ct(x+48,512,'Fractional rank',6.65,dim);p.ct(x+128+29,512,'Log-normalized RNA',6.65,dim)
 rectkey(p,99,535,[(g,gene[g])for g in ['C3','C1q','Lipid','Q','D']])
 p.finish()
def figS7():
 p=Plate('S7',456)
 p.head(12,'A','Farther minus adjacent reference contrast');rectkey(p,345,12,[('Unadjusted',dark),('Adjusted','#9FADC7')])
 a=[[[ratio(one(V+'band_differences',site=s,model=m,metric=g,test='near_minus_mid'))for m in ['raw','full']]for g in ['C3','C1q','Lipid','C3_Q','C3_L']]for s in sites]
 for k,s in enumerate(sites):
  x=35+238*k
  p.ct(x+100,34,iv[k],7.45,black,True)
  Y=plane(p,x,47,203,116,-.45,.67,[-.4,-.2,0,.2,.4,.6])
  for j,g in enumerate(['C3','C1q','Lipid','Q','D']):
   c=gene[g];xx=x+20+40.6*j
   for l,r in enumerate(a[k][j]):
    colbar(p,xx+(l-.5)*13,Y,r,c,11,l==1);logv(p,s,g,['Unadjusted','Adjusted'][l],r)
   p.ct(xx,177,g,7.1,c,True,it=geneital(g))
 p.ct(W/2,197,'Adjacent reference, (3, 5] pitches. Farther reference, (5, 8] pitches.',6.85,dim)
 p.head(227,'B','Adjacent minus farther RNA change');modelkey(p,227,('Unadjusted','Balanced'),354)
 a=[[[ratio(one(B+'pan_direct',site=s,rule='both',scale=k,readout=g))for k in ('pan1','pan5')]for g in ['C3','C4b','C1q','Pan','Q']]for s in sites]
 for k,s in enumerate(sites):
  x=35+238*k
  p.ct(x+100,252,iv[k],7.45,black,True)
  Y=plane(p,x,267,203,123,-.45,.67,[-.4,-.2,0,.2,.4,.6])
  for j,g in enumerate(['C3','C4b','C1q','Pan','Q']):
   c=gene[g];xx=x+20+40.6*j;pts=[]
   for l,r in enumerate(a[k][j]):
    u=xx+(l-.5)*19;v,lo,hi=r
    assert -.45<=lo<=hi<=.67
    p.seg(u,Y(lo),u,Y(hi),blend(c,white,.37),1.2)
    for v0 in [lo,hi]:p.seg(u-2.4,Y(v0),u+2.4,Y(v0),c,.7)
    logv(p,s,g,['Unadjusted','Balanced'][l],r)
    pts.append((u,Y(v)))
   chain(p,pts,c,1.27)
   for l,(u,y)in enumerate(pts):p.mark(u,y,c,l,2.85)
   p.ct(xx,405,g,7.1,c,True,it=geneital(g))
   p.ct(xx,418,fmt(a[k][j][1][0],3,True),6.75,c,True)
 p.ct(W/2,443,'Numbers show balanced estimates. Ranges include all capture-group omissions.',6.8,dim)
 p.finish()
def figS8():
 p=Plate('S8',513)
 p.head(12,'A','Genome-wide changes in border enrichment','9,383 detectable genes')
 for i,m in enumerate(['raw','markers']):
  rs=rows(K+'ranks',model=m)
  assert len(rs)==9383
  x=40+239*i;y=42;side=193
  p.ct(x+.5*side,31,['Unadjusted','Quality and marker adjustment'][i],7.45,black,True)
  tr=lambda z:np.arcsinh(np.asarray(z)/.1)
  a,b,c,d=tr([-1.3,.65,-.65,.65])
  coord=lambda u,v:(x+side*(tr(u)-a)/(b-a),y+side*(d-tr(v))/(d-c))
  for gg in ['C3','C4b']:
   for ss in ['crush','hemi']:logv(p,m,gg,ss,float(one(rs,gene=gg)[ss]))
  z=np.histogram2d(tr([float(r['crush'])for r in rs]),tr([float(r['hemi'])for r in rs]),bins=54,range=[[a,b],[c,d]])[0]
  assert z.sum()==len(rs)
  p.box(x,y,side,side,'#F8F9FB')
  r=one(rs,gene='C3');X,Y=coord(float(r['crush']),float(r['hemi']))
  p.box(X,y,x+side-X,Y-y,'#FDE1EC')
  pal=['#A4D9D9','#29A9A2','#3274B9','#241757']
  for u,v in zip(*np.where(z)):
   p.box(x+side*u/54,y+(53-v)*side/54,side/54+.015,side/54+.015,ramp(math.log(z[u,v])/math.log(200),pal))
  p.box(x,y,side,side,None,dim,.55)
  X0,Y0=coord(0,0);p.seg(X0,y,X0,y+side,dim,.53);p.seg(x,Y0,x+side,Y0,dim,.53)
  for l in [-1,-.3,-.1,0,.1,.3,.6]:
   xx,yy=coord(l,l)
   p.ct(xx,side+y+10,tk(l),6.5);p.seg(xx,y+side,xx,y+side+2)
   if l not in [-1,.6]:
    p.rt(x-4.5,yy+2.2,tk(l),6.5);p.seg(x-2,yy,x,yy)
  p.seg(X,Y,x+side,Y,red,.77);p.seg(X,Y,X,y,red,.77)
  p.dot(X,Y,2.9,red,white,.72)
  p.txt(X+3.8,Y-8,'C3',7.1,red,True,it=True)
  r=one(rs,gene='C4b');X,Y=coord(float(r['crush']),float(r['hemi']))
  p.seg(X+2,Y+2,x+side-15,y+side-26,dark,.72)
  p.dot(X,Y,3,jade,white,.85);p.rt(x+side-5,y+side-15,'C4b',7.15,jade,True,it=True)
  p.ct(x+side/2,259,'Change after crush',7.05)
  p.vertical(x-26,y+side/2,'Change after hemisection')
 p.txt(18,280,'Genes per bin',6.85,dark,True);scale(p,71,274,100,lambda u:ramp(u,pal),'1','200+','14')
 p.box(230,274,8,7,'#FDE1EC',red,.55);p.txt(243,280,'At or above both C3 thresholds',6.8)
 p.head(310,'B','Other genes reaching both C3 thresholds','Capture-group omissions')
 for i,mo in enumerate(['raw','adj']):
  rs=rows(K+'all_omissions',model=mo)
  X=list(dict.fromkeys(u['crush']for u in rs));Y=list(dict.fromkeys(u['hemi']for u in rs))
  assert X[0]==Y[0]=='all.all' and len(X)==16 and len(Y)==9
  x=19+i*242;w=223;y=347;h=11.45
  p.ct(x+w/2,329,['Unadjusted','Quality and marker adjustment'][i],7.3,black,True)
  for j in range(16):p.ct(x+(j+.5)*w/16,y-3.2,j+1,6.35,dim)
  for u,hsel in enumerate(Y):
   p.rt(x-3.25,y+h*(u+.5)+2.18,u+1,6.35,dim)
   for j,csel in enumerate(X):
    v=int(one(rs,crush=csel,hemi=hsel)['both_ge'])
    logv(p,mo,'Other genes',csel+' / '+hsel,v)
    xx=x+(j+.5)*w/16;yy=y+(u+.5)*h
    if not u and j and j%4==0:p.seg(xx-w/32,y-2,xx-w/32,y+h*9,hair,.58)
    if not j and u and u%3==0:p.seg(x,yy-h/2,x+w,yy-h/2,hair,.58)
    if not v:p.dot(xx,yy,.89,'#B7BDC7')
    else:p.dot(xx,yy,5*math.sqrt(math.log1p(v)/math.log(119)),ramp(math.log1p(v)/math.log(119),['#159A9B','#2857B4','#3B1578']))
    if v==max(int(z['both_ge'])for z in rs):p.box(xx-6,yy-5.54,12,11.08,None,och,.65)
  p.box(x,y,w/16,h,None,red,1)
  n=sum(int(r['both_ge'])==0 for r in rs)
  assert n==[99,15][i]
  p.ct(x+w*.5,463,f'No other gene in {n} of 144 combinations',7.1,dark,True)
 p.ct(W/2,478,'Columns, crush selections. Rows, hemisection selections. Pink outline, all capture groups.',6.5,dim)
 for j,v in enumerate([0,1,5,20,118]):
  xx=53+j*40
  if v==0:p.dot(xx,497,.89,'#B7BDC7')
  else:p.dot(xx,497,5*math.sqrt(math.log1p(v)/math.log(119)),ramp(math.log1p(v)/math.log(119),['#159A9B','#2857B4','#3B1578']))
  p.txt(xx+8,499,str(v),6.7)
 p.txt(255,499,'Area scales with log(1 + count). Orange marks the maximum.',6.65,dim)
 p.finish()


def export():
 with (dest/"Review"/"plot_values.tsv").open("w",encoding="utf-8",newline="") as f:
  w=csv.writer(f,delimiter="\t");w.writerow(["figure","panel","study_or_group","feature","stratum_or_method","value","omission_low","omission_high"]);w.writerows(stash)
 with (dest/'Review'/'labels.tsv').open('w',encoding='utf-8',newline='')as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['figure','panel','label','pt','left','top','right','bottom']);w.writerows(rows_log)
 (dest/'Review'/'dimensions.json').write_text(json.dumps(reports,indent=2,ensure_ascii=False))
 pdf=PdfWriter()
 for r in reports:
  n=r['figure'];path=dest/('Supplement'if n.startswith('S')else'Main')/f'Figure_{n}.pdf'
  d=pdfium.PdfDocument(path)
  im=d[0].render(scale=200/72).to_pil().convert('RGB');im.save(dest/'Preview'/f'Figure_{n}.png',dpi=(200,200))
  pdf.append(str(path),outline_item='Figure '+n)
 if len(reports)==14:
  pdf.add_metadata({'/Title':'Spatial remodeling of complement transcripts after spinal cord injury','/Author':''})
  pdf.write(dest/'Figures_1-6_S1-S8.pdf')
if __name__=='__main__':
 for n in (sys.argv[1:] or '1 2 3 4 5 6 S1 S2 S3 S4 S5 S6 S7 S8'.split()):globals()['fig'+n]()
 export()
 assert all(not r['issues'] for r in reports)


