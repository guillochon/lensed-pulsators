# ZTF DR light curves (IRSA API, 3 parallel) for the Miras and delta Scuti stars with the highest expected rate
import pandas as pd,numpy as np,urllib.request,urllib.parse,time,pickle,os,io,shutil
from concurrent.futures import ThreadPoolExecutor
z=pd.read_pickle('work/md/rate.pkl'); z=z[(z.survey=='ztf')&np.isfinite(z.rate)].drop_duplicates('star').sort_values('rate',ascending=False); t0=time.time(); print(z.cls.value_counts().to_dict())
def g(r):
    for k in range(2):
        try:
            b=urllib.request.urlopen(urllib.request.Request('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?'+urllib.parse.urlencode(dict(POS=f'CIRCLE {r.ra:.6f} {r.de:.6f} {1.5/3600:.6f}',FORMAT='CSV',BAD_CATFLAGS_MASK=32768)),headers={'User-Agent':'python-client'}),timeout=90).read().decode(); L=pd.read_csv(io.StringIO(b))
            if not len(L): return r.id,None
            return r.id,dict(P=float(r.per),l=r.l,lat=r.b,t=L.hjd.values.astype('f8')-2450000,m=L.mag.values.astype('f4'),e=L.magerr.values.astype('f4'),cam=pd.factorize(L.oid)[0].astype('i2'),b=L.filtercode.values.astype(str))
        except Exception as e: time.sleep(5)
    return r.id,'fail'
for cl,n in(('mira',1000),('dsct',400)):
    f=f'work/md/ztf/{cl}.pkl'; D={}; q=list(z[z.cls==cl].iloc[:n].itertuples())
    with ThreadPoolExecutor(3) as p:
        for i in range(0,n,60):
            for k,v in p.map(g,q[i:i+60]): D[k]=v
            pickle.dump(D,open(f,'wb')); print(cl,len(D),'none',sum(v is None for v in D.values()),'fail',sum(isinstance(v,str) for v in D.values()),round(time.time()-t0),'s',flush=True)
            if shutil.disk_usage('C:/').free<15e9 or time.time()-t0>5400: break
