import re,glob,numpy as np,json,csv,sys
from scipy.spatial import cKDTree
D=sys.argv[1]
def sx(h,m,s): return 15*(h+m/60+s/3600)
def dec(t):
    a=t.replace(':',' ').split(); s=-1 if a[0].startswith('-') else 1
    return s*(abs(float(a[0]))+float(a[1])/60+float(a[2])/3600)
def ra(t): a=[float(x) for x in t.split(':')]; return sx(*a)
V=[]
for f in sorted(glob.glob(D+'/cat/*_ident.dat')):
    typ='_'.join(f.replace('\\','/').split('/')[-1].split('_')[:2])
    for l in open(f,errors='replace'):
        m=re.search(r'(\d\d:\d\d:\d\d\.\d+) +([+-]\d\d:\d\d:\d\d\.\d)',l)
        if not m: continue
        p=l.split(); sub=l[:m.start()].split()[1] if len(l[:m.start()].split())>1 else ''
        V.append((p[0],typ,sub,ra(m[1]),dec(m[2]),l[m.end():].split()))
E=[]
for f in sorted(glob.glob(D+'/ev/ews*.par')):
    for l in open(f,errors='replace'):
        m=re.search(r'(\d\d:\d\d:\d\d\.\d+) +([+-]\d\d:\d\d:\d\d\.\d)',l)
        if m:
            p=l.split(); r=l[m.end():].split()
            E.append(('OGLE-'+p[0],ra(m[1]),dec(m[2]),p[1]+'.'+p[2],r))
n1=len(E)
for f in ('maps_table3.dat','gd_table_B1.txt','gd_table_B2.txt'):
    for l in open(D+'/ev/'+f,errors='replace'):
        if l.startswith('#'): continue
        m=re.search(r'(\d\d:\d\d:\d\d\.\d+) +([+-]\d\d:\d\d:\d\d\.\d)',l)
        if m: p=l.split(); E.append(('PUB:'+p[0],ra(m[1]),dec(m[2]),p[0],l[m.end():].split()))
n2=len(E)
for f in sorted(glob.glob(D+'/ev/kmt_*.html')):
    t=re.sub(r'<[^>]*>',' ',open(f,errors='replace').read()); t=t.replace('&nbsp;',' ')
    for b in re.split(r'(?=KMT-20\d\d-BLG-\d{4})',t):
        m=re.search(r'(\d\d:\d\d:\d\d\.\d+)\s+([+-]\d\d:\d\d:\d\d\.\d+)',b)
        n=re.match(r'KMT-20\d\d-BLG-\d{4}',b)
        if m and n: E.append((n[0],ra(m[1]),dec(m[2]),'',b[n.end():].split()))
n3=len(E)
for r in csv.reader(open(D+'/ev/gaia_alerts.csv',errors='replace')):
    if len(r)>9 and re.search(r'lens',r[7]+' '+r[9],re.I): E.append((r[0],float(r[2]),float(r[3]),'',[r[7],r[9]]))
print('vars',len(V),'EWS',n1,'pub',n2-n1,'KMT',n3-n2,'Gaia',len(E)-n3)
xyz=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
va=np.array([(v[3],v[4]) for v in V]); ea=np.array([(e[1],e[2]) for e in E])
T=cKDTree(xyz(va[:,0],va[:,1])); as2=np.pi/648000
typ=np.array([v[1] for v in V])
for lim in (0.5,1.0,2.0):
    d,i=T.query(xyz(ea[:,0],ea[:,1]),distance_upper_bound=lim*as2); real=np.isfinite(d)
    c=[]
    for k in range(48):
        a=2*np.pi*(k%12)/12; R=(20,30,40,60)[k//12]
        dd,_=T.query(xyz(ea[:,0]+R/3600*np.cos(a)/np.cos(np.radians(ea[:,1])),ea[:,1]+R/3600*np.sin(a)),distance_upper_bound=lim*as2); f=np.isfinite(dd); c.append([f[:n1].sum(),f[n1:n2].sum(),f[n2:n3].sum(),f[n3:].sum()])
    print('r<',lim,'real EWS/pub/KMT/Gaia',real[:n1].sum(),real[n1:n2].sum(),real[n2:n3].sum(),real[n3:].sum(),'chance mean',np.mean(c,0).round(2),'type',{t:int((typ[i[real]]==t).sum()) for t in set(typ[i[real]])})
ids={x:v for v in V for x in v[5]}
idm=[(e[0],ids[e[3]][0]) for e in E if e[3] in ids]; print('ID matches',len(idm),idm)
d,i=T.query(xyz(ea[:,0],ea[:,1]),distance_upper_bound=2*as2)
out=[]
for j in np.where(np.isfinite(d))[0]:
    v=V[i[j]]; e=E[j]; out.append((v[0],v[2],e[0],round(d[j]/as2,2),e[3] in v[5],e[4][:12]))
for o in sorted(out): print(*o)
json.dump(out,open(sys.argv[2],'w'))
