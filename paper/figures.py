"""Plot the bootstrap estimates without rounding coordinates. Produce vector PDF figures."""
from estimates import *
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import pypdfium2 as pdfium
from pypdf import PdfReader
from PIL import Image
import itertools
from decimal import Decimal
# Use locally licensed TrueType fonts. No font files travel with the code.
fonts=Path(os.environ.get("PLOT_FONT_DIR","/System/Library/Fonts/Supplemental"))
normal=os.environ.get("PLOT_REGULAR","Arial.ttf")
bold=os.environ.get("PLOT_BOLD","Arial Bold.ttf")
for k,f in [('A',normal),('B',bold)]:
    path=fonts/f
    if not path.is_file():raise FileNotFoundError("Set PLOT_FONT_DIR, PLOT_REGULAR and PLOT_BOLD. See README.")
    pdfmetrics.registerFont(TTFont(k,str(path)))
names=['03_Figure_1_Milestones','04_Figure_2_Zone_comparisons','05_Figure_3_Schooling']
labels=['First births at successive ages','Between-zone differences by age 20','First births by age 20 and schooling']
W=438
def init(no,h):
 global c,H,T,bb
 H=h; T=no;bb=[]
 c=canvas.Canvas(str(SUB/(names[T-1]+'.pdf')),pagesize=(W,H),pageCompression=1,invariant=1,initialFontName='A',initialFontSize=9)
 c.setTitle(labels[T-1]);c.setAuthor('Study authors');c.setCreator('ReportLab')
 c.setLineCap(1)
def line(x,y,x2,y2,width=.7,col=.16):
 c.setLineWidth(width);c.setStrokeGray(col);c.line(x,H-y,x2,H-y2)
def zero(x,y,t):
 c.saveState();c.setDash(2.2,2.4);line(x,y,x,t,.65,.46);c.restoreState()
def label(x,y,t,align='left',bold=False,size=9,col=.04):
 font='B' if bold else 'A'; w=pdfmetrics.stringWidth(t,font,size)
 x-={'left':0,'right':w,'center':w*.5}[align]
 assert x>0 and x+w<W and y-size>=0 and y+2<H,(x,y,t,w)
 for x0,y0,x1,y1,t0 in bb:
  assert x>=x1-.3 or x+w<=x0+.3 or y1<=y-size+.5 or y+1.5<=y0+.5,(t,t0)
 bb.append((x,y-size,x+w,y+1.5,t))
 c.setFillGray(col);c.setFont(font,size);c.drawString(x,H-y,t)
def dot(x,y,kind='filled',rad=2.8):
 c.setStrokeGray(.04);c.setFillGray(.05 if kind=='filled' else 1);c.setLineWidth(.9)
 if kind=='square':c.rect(x-rad+.4,H-y-rad+.4,2*rad-.8,2*rad-.8,fill=1,stroke=1)
 else:c.circle(x,H-y,rad,fill=1,stroke=1)
def err(scale,y,r,kind='filled',sim=True,emph=False):
 lo,hi,pt=[float(r[k]) for k in (['sim_lo','sim_hi','est'] if sim else ['lo','hi','est'])]
 assert lo<pt<hi
 a,b=scale(lo),scale(hi)
 line(a,y,b,y,1.3 if emph else .98,.08 if emph else .2)
 for x in [a,b]:line(x,y-2.1,x,y+2.1,.82,.16)
 dot(scale(pt),y,kind,(2.25 if emph else 2.0) if T==3 else (3.2 if emph else 2.45))
def axis(scale,y,ticks):
 line(scale(ticks[0]),y,scale(ticks[-1]),y,.65,.22)
 for v in ticks:
  x=scale(v);line(x,y,x,y+3,.65,.2);label(x,y+13,num(v,0),'center',size=8.8)
def save():
 c.showPage();c.save()
 path=SUB/(names[T-1]+'.pdf')
 reader=PdfReader(path);assert len(reader.pages)==1
 for ref in reader.pages[0]['/Resources']['/Font'].get_object().values():
  d=ref.get_object()
  assert '/FontDescriptor' in d and '/FontFile2' in d['/FontDescriptor'],str(d['/BaseFont'])
 doc=pdfium.PdfDocument(str(path))
 for sf,k in [(5,'print'),(2,'review')]:
  bitmap=doc[0].render(scale=sf)
  img=bitmap.to_pil().convert('L');img.save(PNG/(names[T-1]+'_'+k+'.png'),dpi=(sf*72,sf*72))
 print(path.name,len(bb),'labels, embedded fonts')
def milestones():
 init(1,269)
 cols=[(71+93*j,147+93*j) for j in range(4)]
 ys=[39,74,102,130,158,186,214]
 for j,a in enumerate(AREAS):label(3,ys[j]+4,LAB[a],bold=j==0,size=9)
 label(3,14,'Area',bold=True)
 for j,(u,v) in enumerate(cols):
  def scale(x):return u+(x+10)/15*(v-u)
  label((u+v)/2,14,['By age 15','By age 18','By age 20','After 15 to 20'][j],'center',True,9.3)
  zero(scale(0),25,231)
  for i,area in enumerate(AREAS):
   r=ch(MET[j],area)
   err(scale,ys[i],r,emph=i==0)
   # Values sit underneath each whisker, clear of the zero line.
   t=pts(r); lx=scale(0)-16.5; dy=ys[i]+13
   label(lx,dy,t,'center',i==0,8.8)
  axis(scale,234,[-10,-5,0,5])
 label(W/2,263,'Difference in percentage points, 1990s minus 1980s birth cohort','center',True,9)
 save()
def contrasts():
 init(2,393)
 xs=lambda x:148+(x+8)*8.55
 label(3,15,'First zone',bold=True)
 label(72,15,'Second zone',bold=True)
 label(235,15,'Difference in changes','center',True,9.2)
 label(434,15,'Estimate (95% interval)','right',True,9)
 zero(xs(0),25,350)
 i=0;y=37
 for a in range(5):
  for b in range(a+1,6):
   z1=ZONES[b];z2=ZONES[a];r=pair(z1,z2)
   label(3,y+3,LAB[z1]);label(72,y+3,LAB[z2])
   err(xs,y,r)
   label(434,y+3,ci(r,True,2,True,', '),'right',False,9)
   y+=20;i+=1
  y+=5
 assert i==15
 axis(xs,352,[-8,-4,0,4,8,12])
 label(W/2,385,'Difference in percentage points, first zone minus second zone','center',True,9)
 save()
def school():
 init(3,292)
 dot(127,12,'square',3.3);label(136,15,'Born 1980–89')
 dot(249,12,'filled');label(258,15,'Born 1990–99')
 ys=[60,95,124,153,182,211,240]
 label(3,37,'Area',bold=True)
 for i,a in enumerate(AREAS):label(3,ys[i]+3,LAB[a],bold=i==0)
 for s,(l,r) in enumerate([(77,208),(264,395)]):
  label((l+r+25)/2,37,['Below threshold','At or above threshold'][s],'center',True,9.4)
  def x(u):return l+u/80*(r-l)
  for i,a in enumerate(AREAS):
   for j,decade in enumerate((1980,1990)):
    y=ys[i]-5.5+11*j
    if i==0:
     rec=get('schooling',sample=RANGE,dec=decade,outcome='by20',schooling=['below','secondary'][s])
    else:
     rec=get('cell_rates',sample=RANGE,dec=decade,outcome='by20',area=a,school=s)
    err(x,y,rec,['square','filled'][j],False,i==0)
    label(r+35,y+3,val(rec,1),'right',i==0,8.9)
  axis(x,257,[0,20,40,60,80])
 label(W/2,286,'Women with a first live birth by age 20 (%)','center',True,9.2)
 save()
if __name__=='__main__':
 milestones();contrasts();school();record('figures')

