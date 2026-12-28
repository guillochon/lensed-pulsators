# ASAS-SN Sky Patrol light curves (official API) of the Miras and delta Scuti stars with the highest expected rate; only nightly/visit reductions are kept
import pandas as pd,numpy as np,urllib.request,urllib.parse,urllib.error,time,json,sys,io,pickle,os,shutil
tok=[l.split('=',1)[1].strip().strip('"\'') for l in open('.env',encoding='utf8') if l.startswith('ASASSNV3_TOKEN=')][0]
z=pd.read_pickle('work/md/rate.pkl'); z=z[z.survey=='asassn'].drop_duplicates('star').sort_values('rate',ascending=False); last=[0.]
def req(p):
    for k in range(4):
        time.sleep(max(0,last[0]+.55-time.time())); last[0]=time.time(); r=urllib.request.Request('https://asassn-v3.ifa.hawaii.edu/v3/'+p,headers={'Authorization':'Bearer '+tok,'User-Agent':'python-client'})
        try: return urllib.request.urlopen(r,timeout=60).read().decode()
        except urllib.error.HTTPError as e:
            if e.code in(401,403): print('token refused',e.code); sys.exit()
            if e.code==404: return ''
            time.sleep(10*(k+1))
        except Exception: time.sleep(5*(k+1))
    return ''
lim=int(sys.argv[1]) if len(sys.argv)>1 else 0; t0=time.time()
for cl,n in(('mira',1500),('dsct',500)):
    f=f'work/md/asn/{cl}.pkl'; D=pickle.load(open(f,'rb')) if os.path.exists(f) else {}; q=z[z.cls==cl].iloc[:lim or n]; 
    for i,(_,r) in enumerate(q.iterrows()):
        if r.id in D: continue
        b=req('stars/cone?'+urllib.parse.urlencode(dict(ra=round(r.ra,6),dec=round(r.de,6),r=6,limit=10,format='json'))); R=json.loads(b)['rows'] if b else []
        # the variable is the brightest entry within 4 arcsec
        R=[x for x in R if x['sep_arcsec']<4]
        if not R: D[r.id]=None; continue
        s=min(R,key=lambda x:x['mag'] or 99); b=req(f"stars/{s['star_id']}/lc?format=csv")
        if not b: D[r.id]=None; continue
        L=pd.read_csv(io.StringIO(b),comment='#'); 
        if lim and i==0: print(L.columns.tolist(),len(b)); print(L.head(2).to_string()); print(L.quality.value_counts().head().to_dict() if 'quality' in L else '')
        D[r.id]=dict(meta={k:s[k] for k in('star_id','mag','sep_arcsec')},P=float(r.per),l=r.l,b=r.b,L=L if lim else None)
        c={x.lower():x for x in L.columns}; tcol=[x for x in L.columns if 'jd' in x.lower()][0]; ok=L[c['mag_err']].between(0,.3) if 'mag_err' in c else np.ones(len(L),bool)
        if 'detected' in c: ok&=L[c['detected']].astype(str).isin(['True','1','true','t'])
        K=L[ok]; D[r.id].update(t=K[tcol].values.astype('f8'),m=K[c['mag']].values.astype('f4'),e=K[c['mag_err']].values.astype('f4'),cam=pd.factorize(K[c['camera']])[0].astype('i2'),b=np.array([str(x)[-1] for x in K[[k for k in L.columns if k.lower() in('filter','band','phot_filter')][0]]]),q=K[c['quality']].astype(str).values if 'quality' in c else None); D[r.id].pop('L')
        if i%50==0:
            print(cl,i,round(time.time()-t0),'s',flush=True); pickle.dump(D,open(f,'wb'))
            if shutil.disk_usage('C:/').free<15e9: print('low disk'); sys.exit()
    if not lim: pickle.dump(D,open(f,'wb'))
    print(cl,'done',len(D),sum(v is not None for v in D.values()),flush=True)
