# read cached light curves (read only), in order of expected rate, verify them, store compact copies. usage: survey nmax seconds
import sys,os,json,time,hashlib,pickle,io,ctypes,datetime; import numpy as np,pandas as pd,pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
sv,nmax,lim=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]); t0=time.time()
R='dl/lc_cache/'; O=f'work/ext/{sv}'; os.makedirs(O,exist_ok=True)
z=pd.read_pickle('work/ext/rate.pkl'); z=z[z.survey==sv].sort_values('rate',ascending=False); z=z[~z.source_id.duplicated()].head(nmax)
par={'ztf':{'merge_fields':True},'asassn':{}}[sv]
def key(t): return hashlib.sha1(json.dumps({'v':1,'survey':sv,'target':t,'params':par},sort_keys=True,separators=(',',':')).encode()).hexdigest()[:12]
def rel(t): k=key(t); s=t.strip().lower().replace(' ','_'); return f'{sv}/{k[:2]}/{s}.{k}'
size={}
if sv=='ztf':
    for n,s,c in pickle.load(open('work/ext/zip_ztf.pkl','rb')): size[n[9:]]=s
    print('targets in zip list',sum(rel(t)+'.parquet' in size for t in z.target),'of',len(z),flush=True); base=R+'lc_cache/'
else: base=R
SF=O+'/status.json'; st=json.load(open(SF)) if os.path.exists(SF) else {}
def rd(t):
    r=rel(t)
    if sv=='ztf' and r+'.parquet' not in size: return t,'not in list',None
    try:
        with open(base+r+'.parquet','rb') as f: b=f.read()
        with open(base+r+'.json','rb') as f: m=f.read()
    except OSError: return t,'not ready',None
    if sv=='ztf' and (len(b)!=size[r+'.parquet'] or len(m)!=size[r+'.json']): return t,'not ready',None
    try:
        m=json.loads(m); d=pq.read_table(io.BytesIO(b)).to_pandas()
        if m['target']!=t or m['n_rows']!=len(d): return t,'not ready',None
    except Exception: return t,'not ready',None
    if sv=='ztf':
        d=d[np.isfinite(d.hjd)&np.isfinite(d.mag)&(d.magerr>0)&(d.catflags==0)&d.filtercode.isin(['zg','zr','zi'])]
        a=dict(t=d.hjd.values-2450000,m=d.mag.values,e=d.magerr.values,cam=(d.oid.astype(str)).values.astype('U20'),b=d.filtercode.values.astype('U2'))
    else:
        d=d[((d.quality.astype('int64')&0x17)==0)&(d.detected.astype(bool))&(d.mag_err<99)&(d.mag_err>0)&np.isfinite(d.mag)&np.isfinite(d.bjd)]
        a=dict(t=d.bjd.values-2450000,m=d.mag.values,e=d.mag_err.values,cam=(d.camera.astype(str)+'_'+d.band.astype(str)).values.astype('U12'),b=d.band.astype(str).values.astype('U2'))
    return t,'ok',(a,len(b))
todo=[t for t in z.target if st.get(t)!='ok']; print(sv,len(z),'todo',len(todo),flush=True); buf={}; by=0; n=0
def flush():
    global buf
    if buf: pickle.dump(buf,open(O+f'/lc_{int(time.time()*10)}.pkl','wb'),4); buf={}
    json.dump(st,open(SF,'w'))
with ThreadPoolExecutor(8) as p:
    for i in range(0,len(todo),200):
        if time.time()-t0>lim: break
        for t,s,a in p.map(rd,todo[i:i+200]):
            st[t]=s
            if a: buf[t]=a[0]; by+=a[1]
        flush(); print(i+200,round(time.time()-t0),'s',round(by/1e6),'MB',pd.Series(list(st.values())).value_counts().to_dict(),flush=True)
print('END',datetime.datetime.now().isoformat(timespec='minutes'))
