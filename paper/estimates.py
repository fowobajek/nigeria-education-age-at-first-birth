"""Access validated aggregate results. No individual records are read by Python."""
import csv,os,json,functools,math,re,sys,collections
from pathlib import Path
SRC=Path(os.environ.get("JBS_OUT",Path(__file__).resolve().parents[1]/"output")).resolve()
SUB=SRC/'figures'
PNG=SRC/'previews'
EVIDENCE=SRC/'provenance'
for directory in [SUB,PNG,EVIDENCE]:
    directory.mkdir(exist_ok=True,parents=True)
ZONES=['North Central','North East','North West','South East','South South','South West']
AREAS=['Nigeria']+ZONES
LAB={z:z.replace(' ','-') for z in AREAS}
LAB['Nigeria']='Nigeria'
MET=['by15','by18','by20','gain15_20']
LABS=['By 15','By 18','By 20','After 15 to 20']
EARLY,LATE=1980,1990
RANGE='reached20'
traces={}
@functools.lru_cache(maxsize=None)
def rows(name):
    with (SRC/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
@functools.lru_cache(maxsize=None)
def lookup(name,keys):
    lut=collections.defaultdict(list)
    for idx,rec in enumerate(rows(name),2):
        lut[tuple(rec[k] for k in keys)].append((idx,rec))
    return lut
def get(name,**keys):
    vals=tuple(str(v) for v in keys.values())
    x=lookup(name,tuple(keys))[vals]
    if len(x)!=1: raise ValueError([name,keys,len(x)])
    i,r=x[0]
    traces[(name,i)]=r
    return r
def comp(q,out='by20',s=RANGE):
    return get('composition',quantity=q,outcome=out,sample=s)
def ch(out='by20',a='Nigeria',s=RANGE,e=EARLY):
    return get('changes',sample=s,area=a,outcome=out,earlier=e)
def pair(a,b,out='by20'):
    return get('between_zones',earlier=EARLY,outcome=out,left=a,right=b)
def ob(year,out='by20',a='Nigeria',s=RANGE):
    return get('observed',dec=year,sample=s,area=a,outcome=out)
def match(out='by20',a='Nigeria',what='diff'):
    return get('matched_ages',quantity=what,area=a,outcome=out)
def zp(z,q,out='by20',s=RANGE):
    return get('zone_partition',sample=s,outcome=out,area=z,quantity=q)
def mod(t='total',s='school',a='Nigeria'):
    return get('model_components',spec=s,term=t,area=a)
def flow(sample,stage):
    return int(get('flow',sample=sample,stage=stage)['n'])
def prof(dec):
    return get('cohort_profile',dec=dec)
def km(y,h):
    return get('km',dec=y,h=h)
def support(y,z):
    return get('zone_support',dec=y,zone=z)
def num(x,prec=2,sign=False):
    a=float(x)
    if abs(a)<.5*10**(-prec):a=0
    assert math.isfinite(a)
    return (('+' if sign and a>0 else '')+f'{a:.{prec}f}').replace('-','−')
def n(x):
    return f'{int(x):,}'
def val(r,prec=2,sign=False,key='est'):
    return num(r[key],prec,sign)
def pts(r,prec=2):return val(r,prec,True)
def lim(r,sim=False,prec=2,sep=' to '):
    p='sim_' if sim else ''
    return num(r[p+'lo'],prec)+sep+num(r[p+'hi'],prec)
def ci(r,sim=False,prec=2,sign=True,sep=' to '):
    return val(r,prec,sign)+' ('+lim(r,sim,prec,sep)+')'
def record(label):
    with (EVIDENCE/(label+'_trace.csv')).open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f);w.writerow(['source','line_including_header','key_and_values'])
        for (src,i),r in sorted(traces.items()):w.writerow([src+'.csv',i,json.dumps(r,ensure_ascii=False)])

