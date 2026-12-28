# fraction of J,H,Ks light in a SPHEREx-like beam (6.2 arcsec FWHM Gaussian) that belongs to each target
import urllib.request,urllib.parse,numpy as np
from concurrent.futures import ThreadPoolExecutor
S={'14277':(272.111875,-26.681667),'29501':(266.982583,-23.807944),'15613':(273.227792,-27.019250),'23912':(264.613042,-24.506306),'04646':(269.026500,-28.266556),'04308':(267.688958,-33.967056)}
def g(k):
    n,(a,d)=k
    for src in('II/376/vvv4','II/348/vvv2'):
        try: b=urllib.request.urlopen(urllib.request.Request('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode([('-source',src),('-c',f'{a:.6f} {d:+.6f}'),('-c.rs','15'),('-out.max','999'),('-out.all','')]),headers={'User-Agent':'python-client'}),timeout=45).read().decode(errors='replace')
        except Exception as e: b=''; er=repr(e)[:80]
        L=[l.split('\t') for l in b.splitlines() if l and l[0]!='#']
        if len(L)>3: break
    else: return n,src,None,b[:100]
    return n,src,L[0],L[3:]
with ThreadPoolExecutor(3) as p:
    for n,src,H,R in p.map(g,S.items()):
        print('##',n,src); 
        if H is None: print('no data',R); continue
        a,d=S[n]; ra=[h for h in H if h.startswith('RA')][0]; de=[h for h in H if h.startswith('DE')][0]
        if n=='14277': print(H[:40])
        for col in [h for h in H if h in('Y1ap3','J1ap3','Hap3','H1ap3','Ks1ap3','Ksap3')]:
            q=[(np.hypot((float(r[H.index(ra)])-a)*np.cos(np.radians(d)),float(r[H.index(de)])-d)*3600,float(r[H.index(col)])) for r in R if r[H.index(col)].strip()]
            r=np.array(q); 
            if not len(r): continue
            w=np.exp(-4*np.log(2)*(r[:,0]/6.2)**2)*10**(-.4*r[:,1]); i=np.argmin(r[:,0]); print(col,'nearest %.2f" mag %.2f'%tuple(r[i]),'N<6":',(r[:,0]<6).sum(),'fraction of beam light %.2f'%(w[i]/w.sum()),'brightest within 6": %.2f at %.1f"'%tuple(r[r[:,0]<6][np.argmin(r[r[:,0]<6][:,1])][::-1]))
