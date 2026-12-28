# ZTF / ASAS-SN pilots: Miras with mira.py, delta Scuti stars with extscan/extgp.  usage: mdext.py ztf|asn mira|dsct scan|src N
import sys; av=sys.argv[1:]; sys.path.insert(0,'py'); import pickle
import mira as M; from mira import *
def arr(d,sv):
    k=(d['e']<.3)&(d['e']>0)&np.isfinite(d['m'])
    if sv=='asn': k&=np.array(d['q'])=='0'; bn=np.array([{'V':0,'g':1}.get(q,9) for q in d['b']]); t=d['t']-(2450000 if np.nanmedian(d['t'])>2e6 else 0)
    else: bn=np.where(d['b']=='zr',0,9); t=d['t']
    k&=bn<9; m=d['m'].astype(float).copy()
    if not k.any(): return None
    for b in np.unique(bn[k]):   # common zero point for cameras / fields: median difference on shared nights is unavailable for all, so use medians of quasi-simultaneous data
        s=k&(bn==b); cs,cn=np.unique(d['cam'][s],return_counts=True); ref=cs[cn.argmax()]; r=s&(d['cam']==ref); o=np.argsort(t[r]); tr,mr=t[r][o],m[r][o]
        for c in cs:
            if c==ref: continue
            q=s&(d['cam']==c); i=np.clip(np.searchsorted(tr,t[q]),1,len(tr)-1); i=np.where(np.abs(tr[i]-t[q])<np.abs(tr[i-1]-t[q]),i,i-1); near=np.abs(tr[i]-t[q])<4
            if near.sum()>=8: m[np.where(q)[0]]-=np.median(m[q][near]-mr[i][near])
            else: k[np.where(q)[0]]=False
    x=np.c_[t[k],m[k],d['e'][k],bn[k]]; return x[np.argsort(x[:,0])]
_ld=M.load
def ld(st,n): return st if isinstance(st,np.ndarray) else _ld(st,n)
M.load=ld
def one(a):
    sv,cl,kind,n,d,seed,w=a
    if cl=='mira':
        x=arr(d,sv)
        if x is None or len(x)<50: return dict(id=n,few=0)
        return M.job((x,n,d['P'],kind,seed,45 if 12<d['l']<348 else 22))
    from extgp import job
    d=dict(d); 
    if sv=='asn': k=np.array(d['q'])=='0'; d.update({q:np.asarray(d[q])[k] for q in('t','m','e','cam','b')}); d['t']=d['t']-(2450000 if len(d['t']) and np.median(d['t'])>2e6 else 0); u=np.isin(d['b'],['V','g']); d.update({q:d[q][u] for q in('t','m','e','cam','b')}); d['cam']=d['cam']*2+(d['b']=='g')
    d['m']=d['m'].astype(float); d['e']=d['e'].astype(float); r=job((n,d,d['P'],seed,'real' if kind=='scan' else kind,45 if 12<d['l']<348 else 22)); r['ok']=r.get('s1',False); r.update({k:v for k,v in r.get('s',{}).items() if k in('d','n','span')}); return r
def init2():
    sys.argv=['x','a','b']; M.init()
if __name__=='__main__':
    import pandas as pd; sv,cl,kind=av[:3]; D=pickle.load(open(f'work/md/{sv}/{cl}.pkl','rb')); D={k:v for k,v in D.items() if isinstance(v,dict) and np.isfinite(v['P'])}; z=pd.read_pickle('work/md/rate.pkl').drop_duplicates('id').set_index('id').rate; ids=list(D); t0=time.time()
    if kind!='scan': rng=np.random.default_rng(4); w=z[ids].fillna(0).values; ids=list(rng.choice(ids,min(int(av[3]),len(ids)),replace=False,p=w/w.sum()))
    sys.argv=['x','a','b']
    with Pool(int(os.environ.get('NW','4')),init2) as p: R=list(p.imap_unordered(one,[(sv,cl,kind,k,D[k],i*13+1,0) for i,k in enumerate(ids)],2))
    json.dump(R,open(f'work/md/{sv}_{cl}_{kind}.json','w')); q=[r for r in R if 'd' in r]; e=[r for r in R if 'err' in r]; N=sum(z[r['id']]*r['span']/365.25 for r in q if np.isfinite(z[r['id']])); GG=lambda r:'det' in r and r['det']>=100 and r['source']>=25 and r['shape']>=10 and r['nl']+r['nr']>=5
    print(sv,cl,kind,'N',len(R),'usable',len(q),'err',len(e),[x['err'] for x in e[:2]],'stage1',sum(r['ok'] for r in q),'det',sum(r.get('det',0)>=100 for r in q),'pass',sum(map(GG,q)),'N(u0<1) %.4f'%N,round(time.time()-t0),'s')
    if kind=='scan':
        for r in sorted([r for r in q if r.get('det',0)>=100],key=lambda r:-r['shape'])[:15]: print('PASS' if GG(r) else '   ',r['id'],*(f'{k}={r[k]:.4g}' for k in('d','det','source','shape','gt0','gte','gu0','nl','nr','chi')))
