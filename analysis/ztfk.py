import json,urllib.request,urllib.parse,time,sys
C=json.load(open('work/ext/known.json'))
from concurrent.futures import ThreadPoolExecutor
def g(n):
    ra,de=C[n]
    if de<-31.5: return n,'south of ZTF limit'
    f=f'dl/ext/known/ztf_{n}.csv'
    q=urllib.parse.urlencode(dict(POS=f'CIRCLE {ra} {de} {2/3600:.6f}',BAD_CATFLAGS_MASK=32768,FORMAT='CSV'))
    try:
        b=urllib.request.urlopen(urllib.request.Request('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?'+q,headers={'User-Agent':'python-client'}),timeout=95).read()
    except Exception as e: return n,repr(e)[:80]
    open(f,'wb').write(b); L=b.decode().splitlines(); H=L[0].split(','); c={}
    for l in L[1:]:
        r=l.split(','); k=(r[H.index('oid')],r[H.index('filtercode')]); c.setdefault(k,[]).append((float(r[H.index('hjd')])-2450000,float(r[H.index('mag')] or 'nan')))
    return n,{k:(len(v),round(min(v)[0]),round(max(v)[0]),round(sorted(x[1] for x in v)[len(v)//2],2)) for k,v in c.items()}
with ThreadPoolExecutor(2) as p:
    for r in p.map(g,C): print(*r,flush=True)
