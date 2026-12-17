from pathlib import Path
import sys,shutil,re
base=Path(__file__).resolve().parent
legacy=Path(sys.argv[1])
w=Path(sys.argv[2])
w.mkdir(exist_ok=False,parents=True)
import csv,io,math
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor,Color
from reportlab.lib.utils import ImageReader

import pypdfium2 as pdf
F=base/'inputs'
def read(k):return list(csv.DictReader((F/(k+'.csv')).open(encoding='utf-8-sig')))
def tab(i):
 name={0:'S1a',1:'S1b',2:'S2',7:'S7'}[i]
 return list(csv.reader((base/'tables'/('Table'+name+'.csv')).open(encoding='utf-8-sig')))[1:]
nav='#17354B';teal='#096C73';red='#C45124';gray='#6A8192';light='#D8E3E8';tint='#E2F1EF';white='#FFFFFF'
def start(n,h):
 global c,H,fig
 H=h;fig=w/f'F{n}';c=Canvas(str(fig)+'.pdf',pagesize=(504,H))
def end():
 c.save();r=pdf.PdfDocument(str(fig)+'.pdf');r[0].render(scale=300/72).to_pil().convert('RGB').save(str(fig)+'.png',dpi=(300,300))
def col(a):return HexColor(a) if isinstance(a,str) else a
def tx(x,y,t,s=8,k=nav,b=False,a='l'):
 c.setFillColor(col(k));c.setFont('Helvetica-Bold' if b else 'Helvetica',s)
 [c.drawString,c.drawCentredString,c.drawRightString]['lcr'.index(a)](x,H-y,str(t))
def rect(x,y,b,h,k):c.setFillColor(col(k));c.rect(x,H-y-h,b,h,stroke=0,fill=1)
def ln(x,y,X,Y,k=light,l=.6):c.setLineWidth(l);c.setStrokeColor(col(k));c.line(x,H-y,X,H-Y)
def dot(x,y,k,r=3):c.setFillColor(col(k));c.circle(x,H-y,r,stroke=0,fill=1)
def title(x,y,a,t):tx(x,y,a,12,nav,1);tx(x+16,y,t,9.6,nav,1)
def mid(x,y,t,s=8,k=nav,b=False):tx(x,y,t,s,k,b,'c')
def right(x,y,t,s=8,k=nav,b=False):tx(x,y,t,s,k,b,'r')

start(1,507)
c.drawImage(ImageReader(str(legacy/'Fig01_Overlap.png')),0,H-403.2,504,403.2)
c.translate(0,-14)
title(11,402,'D','Reciprocal matches across visits')
for i,(desc,v) in enumerate([('Baseline',21),('Follow-up',19),('Both visits',17)]):
 y=423+i*21;tx(11,y,desc);rect(62,y-7,v*6,8,[gray,gray,teal][i]);tx(68+v*6,y,v,8,nav,1)
title(229,402,'E','Follow-up relinking under the null')
for x,h in zip([233,323,378,433],['Strata','Mean','Maximum','Observed']):tx(x,418,h,7.5,gray,1)
for i,r in enumerate(read('Overlap/permutations')):
 y=436+19*i;tx(233,y,['Response','Response + Y'][i])
 for x,val in zip([323,378,433],[f"{float(r['expected']):.2f}",r['maximum'],r['observed']]):tx(x,y,val,8.5,teal if x==433 else nav,1)
ln(230,424,490,424);tx(233,477,'100,000 permutations per scheme',8,gray)
end()
start(2,423)
title(10,17,'A','Default screens and reference comparisons')
for x,t in zip([12,167,236,308,380,455],['Method','Shared GSM*','ACT 1','Baseline','Follow-up','Trial draws']):
 (tx if x==12 else mid)(x,36,t,8,gray,1)
for i,r in enumerate(tab(1)):
 y=53+15*i
 if i%2==0:rect(10,y-10,484,14,'#EFF5F6')
 tx(12,y,['GSM ID','doppelgangR  +ComBat','doppelgangR  -ComBat','Mutual nearest neighbors'][i],8.3,nav,1)
 for x,v in zip([167,236,308,380,455],[tab(0)[i][2],tab(0)[i+4][2],r[5],r[6],r[4]]):mid(x,y,v,8.4,teal if i==3 else nav,1)
title(10,123,'B','Baseline candidates and background detections')
for i,(k,t) in enumerate([(teal,'ComBat on'),(red,'ComBat off')]):
 x=358+i*72;dot(x,120,k);tx(x+6,123,t,7.8)
rr=tab(2)
def pairplot(y,letter,label,key,maxx,step,showmean=False):
 title(10,y,letter,label)
 for m0 in range(2):
  off=37+239*m0; rows=rr[m0*12:m0*12+12];k=[teal,red][m0]
  mid(off+101,y+15,['ComBat on','ComBat off'][m0],8.3,k,1)
  for tick in range(0,maxx+1,step):
   yy=y+88-62*tick/maxx
   ln(off-7,yy,off+206,yy);right(off-11,yy+2.5,tick,7)
  for j,r in enumerate(rows):
   x=off+j*18;v=float(r[key]);yy=y+88-62*v/maxx
   if j==7:ln(x-9,y+21,x-9,y+103,gray)
   if j==4:rect(x-8,y+90,16,11,tint)
   if showmean:
    exp=y+88-62*float(r[9])/maxx;ln(x,yy,x,exp,gray,1);dot(x,exp,gray,2.3);dot(x,yy,k,2.8)
   else:
    rect(x-4,yy,8,y+88-yy,k)
   mid(x,yy-5,int(v),7,k,1)
   mid(x,y+99,r[1].replace('0.','.').replace('1.00','1') if '%' not in r[1] else r[1],7,nav,j==4)
   if not showmean:mid(x,y+111,r[6],7,gray)
  mid(off+54,y+(124 if not showmean else 111),'bonf.prob',7.6,gray)
  mid(off+162,y+(124 if not showmean else 111),'Single-pair tail',7.6,gray)
pairplot(136,' ','',2,60,20)
tx(13,274,'Gray counts below thresholds show trial draws with candidates (out of 500). Shading marks the default.',7.7,gray)
pairplot(299,'C','Residual longitudinal matches after excluding flagged baseline pairs',8,20,5,True)
dot(390,296,gray,2.5);tx(397,299,'Null mean',7.6,gray)
end()
start(5,482)
title(10,17,'A','Cells selected in the discovery analysis')
rect(232,10,11,8,tint);tx(248,17,'5–20% target',8,teal)
for x,t in zip([318,398,469],['Selected / total','CV AUC','BH q']):mid(x,34,t,8,gray,1)
rect(100+14,35,42,84,tint)
for i,r in enumerate(read('Phase56/reliability1000')):
 y=48+21*i;v=float(r['fraction'])*100;k=teal if i<3 else red
 tx(11,y,['Whole tissue','Myeloid','Mono / macro','Stromal'][i],8.5,nav,1)
 rect(100,y-7,2.8*v,8,k);tx(105+v*2.8,y,f'{v:.1f}%',8,k,1)
 for x,z in zip([318,398,469],[f"{int(r['selected']):,} / {int(r['n']):,}",f"{float(r['observed']):.4f}",f"{float(r['BH']):.3f}"]):mid(x,y,z,8.5)
ln(10,129,493,129)
title(10,146,'B','Selected myeloid cells by annotation')
right(493,146,'Three most frequent labels among 93 positive cells',7.6,gray)
for j,(name,num) in enumerate(zip(['M1 ACOD1','IDA macrophages','Inflammatory monocytes'],[34,31,22])):
 x=12+163*j;tx(x,160,name,8,nav);rect(x,166,3.45*num,6,teal);tx(x+3.45*num+5,172,num,8,nav,1)
ln(10,183,493,183)
c.translate(0,-54)
corr=read('Freeze/correlations');keys=list(corr[0])[2:];labels=['Tissue','Myeloid','Mono / M','Stromal','Arijs-5','TREM1','Pan5','NNLS']
for j in (0,1):
 off=8+j*249
 title(off,150,'CD'[j],['Golimumab   (n = 87)','Ustekinumab   (n = 550)'][j])
 tx(off+16,166,'Median myeloid RNA weight   '+['5.87%','5.58%'][j],8,teal,1)
 step=23.6;startx=off+48;starty=180
 for i,r in enumerate(corr[8*j:8*j+8]):
  assert r['score']==keys[i]
  right(startx-4,starty+i*step+14,labels[i],7.6)
  x=startx+(i+.5)*step;c.saveState();c.translate(x,H-376);c.rotate(-45);c.setFillColor(HexColor(nav));c.setFont('Helvetica',7.8);c.drawString(0,0,labels[i]);c.restoreState()
  for l,key in enumerate(keys):
   val=float(r[key]);k=HexColor(teal if val>=0 else red)
   tone=Color(*[1-abs(val)*(1-v) for v in [k.red,k.green,k.blue]])
   x=startx+step*l;y=starty+step*i;rect(x,y,step-.5,step-.5,tone);mid(x+step/2,y+14.4,f'{val:.2f}',7.45,white if val>.68 else nav)
 for v in [6]:
  ln(startx+step*v,starty,startx+step*v,starty+8*step,nav,1)
  ln(startx,starty+step*v,startx+8*step,starty+step*v,nav,1)
tx(12,420,'Spearman correlation',8,nav,1)
for i in range(201):
 val=(i-100)/100;k=HexColor(teal if val>=0 else red);rect(147+i,413,1.1,7,Color(*[1-abs(val)*(1-v) for v in [k.red,k.green,k.blue]]))
right(140,420,'-1');tx(355,420,'+1');mid(247,411,'0',7)
end()
start(6,365)
title(10,17,'A','Myeloid enrichment in whole-tissue Scissor')
for x,k,t in [(320,gray,'Cell-level screen'),(409,teal,'Permutation test')]:
 rect(x,10,8,7,k);tx(x+12,17,t,7.7)
rates={(x['scenario'],x['model']):x for x in read('Calibration/rates')}
ordered=[rates[(i,j)]for j in ('tissue','budget')for i in 'AB']
for x,t in [(13,'Model selection'),(117,'Scenario'),(210,'Cohorts passing (%)')]:tx(x,39,t,8,gray,1)
for i,r in enumerate(ordered):
 y=60+31*i
 if i%2:rect(9,y-15,486,30,'#F0F6F6')
 tx(13,y+3,['10-fold CV','Nearest 10%'][i//2],8.5,nav,1);tx(117,y+3,['Null','Abundance'][i%2],8.5)
 for off,k,l in [(-5,gray,'raw'),(5,teal,'calibrated')]:
  v=int(r[l]);rect(210,y+off-3.5,2.45*v,7,k);tx(215+v*2.45,y+off+2.5,str(v)+'%',7.6,k,1)
title(10,191,'B','Selected cells in the 10-fold CV solution')
tx(28,206,'Median and interquartile range',7.6,gray)
title(267,191,'C','Proportion criterion and joint pass')
tx(285,206,'Cohorts out of 100 per scenario',7.6,gray)
rect(102+6.4,219,19.2,109,tint)
for i,r in enumerate(tab(7)):
 y=234+26*i;v,l,h=map(float,re.findall(r'[0-9]+\.[0-9]+',r[1]));tx(11,y+3,['Null','Abundance','Subtype shift','Both shifts'][i],8)
 ln(102,y,230,y,light);ln(102+1.28*l,y,102+1.28*h,y,teal,2);ln(102+1.28*l,y-3,102+1.28*l,y+3,teal,1);ln(102+1.28*h,y-3,102+1.28*h,y+3,teal,1);dot(102+1.28*v,y,teal);right(255,y+3,f'{v:.1f}',7.6,nav,1)
for n in [0,25,50,75,100]:mid(102+n*1.28,339,str(n),7)
mid(154,354,'Selected cells (%)',8,gray)
for x,t in [(270,'Selection'),(343,'Scenario'),(421,'5–20%'),(474,'Both')]:mid(x if x>400 else x+20,222,t,7.8,gray,1)
for i,r in enumerate(ordered):
 y=241+i*26
 if i%2:rect(267,y-13,228,23,'#F0F6F6')
 tx(270,y,['10-fold CV','Nearest 10%'][i//2],8);tx(343,y,['Null','Abundance'][i%2],8)
 mid(421,y,r['gate'],9,teal,1);mid(474,y,r['both'],9,nav,1)
rect(272,346,12,8,tint);tx(290,353,'Target range for selected cells (5–20%)',7.6,gray)
end()

for n,old in [('3','Fig02_Validation_bias'),('4','Fig06_IGFBP5_C11orf96'),('7','Fig04_Trial_interactions'),('S1','FigS4_Permutations'),('S2','FigS1_West')]:
 for ext in ['.png','.pdf']:shutil.copyfile(legacy/(old+ext),w/('F'+n+ext))
