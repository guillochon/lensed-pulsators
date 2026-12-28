# targeted spectroscopic catalogues in VizieR (names checked below), 3 arcsec around each star
import urllib.request,urllib.parse
from concurrent.futures import ThreadPoolExecutor,as_completed
S={'14277':(272.111875,-26.681667),'29501':(266.982583,-23.807944),'15613':(273.227792,-27.019250),'23912':(264.613042,-24.506306),'04646':(269.026500,-28.266556),'04308':(267.688958,-33.967056)}
K={'BRAVA-RR DR2 (Kunder+20)':'J/AJ/159/270','Kunder+24 CaT':'J/AJ/168/139','Kunder+16':'J/ApJ/821/L25','Olivares+24':'J/A+A/687/A312','Prudil+24':'J/A+A/685/A153','Kunder+25':'J/AJ/170/173','APOGEE DR17':'III/286','GALAH DR3':'J/MNRAS/506/150','Gaia DR3 source':'I/355/gaiadr3','Gaia DR3 astroph':'I/355/paramp','Gaia DR3 RRLyr':'I/358/vrrlyr','Gaia XP cont':'I/355/xpcont'}
def g(k):
    n,c,(a,d)=k; u='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode([('-source',c),('-c',f'{a:.6f} {d:+.6f}'),('-c.rs','3'),('-out.max','5'),('-out.all','')])
    try: b=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=40).read().decode(errors='replace')
    except Exception as e: return n,a,repr(e)[:80]
    L=[l for l in b.splitlines() if l and l[0]!='#']; 
    if len(L)<4: return n,a,'none' if '#Title' in b or not L else ('NOCAT ' +b[:80])
    H=L[0].split('\t'); return n,a,' || '.join('; '.join(f'{h}={v.strip()}' for h,v in zip(H,r.split('\t')) if v.strip())[:900] for r in L[3:])
J=[(n,c,p) for n,c in K.items() for p in S.values()]; nm={v[0]:k for k,v in S.items()}
p=ThreadPoolExecutor(6); fs=[p.submit(g,j) for j in J]; none={}
for q in as_completed(fs):
    n,a,r=q.result()
    if r=='none': none.setdefault(n,[]).append(nm[a])
    else: print('##',n,nm[a],r,flush=True)
print('NO ROW:',none)
