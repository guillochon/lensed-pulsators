import urllib.request,urllib.parse,re,numpy as np,pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
from concurrent.futures import ThreadPoolExecutor
def f(c):
    try:
        b=urllib.request.urlopen(urllib.request.Request('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode({'-source':c,'-out.max':'2000','-out.add':'_RAJ2000,_DEJ2000'}),headers={'User-Agent':'python-client'}),timeout=60).read().decode(errors='replace'); R=[]
        for l in b.splitlines():
            q=l.split('\t')
            try: R.append((float(q[0]),float(q[1]),c,'|'.join(q[2:6])))
            except (ValueError,IndexError): pass
        return R
    except Exception as e: print(c,repr(e)[:80]); return []
C=['J/A+A/674/A23','J/ApJ/947/24','J/ApJ/927/150','J/ApJ/978/76','J/ApJS/249/16']
with ThreadPoolExecutor(3) as p: L=list(p.map(f,C))
for c,l in zip(C,L): print(c,len(l),l[:1])
E=[x for l in L for x in l]; d=pd.read_csv('work/ext/targets.csv',usecols=['survey','target','ra','dec','star_class']); s=SkyCoord(d.ra.values*u.deg,d.dec.values*u.deg); e=SkyCoord([x[0] for x in E]*u.deg,[x[1] for x in E]*u.deg); i,sep,_=e.match_to_catalog_sky(s)
for k in np.where(sep.arcsec<3)[0]: print(E[k],d.iloc[i[k]].tolist(),round(sep.arcsec[k],2))
