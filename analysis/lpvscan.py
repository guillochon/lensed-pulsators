import sys; sys.path.insert(0,'py'); from scan import *; import tarfile,io
def job(a):
    i,b,ps,inj=a
    try:
        d=np.array(b.split(),float).reshape(-1,3); d=d[(d[:,2]<.3)&(d[:,1]<30)]; t,m,e=d.T
        if len(t)<60: return None
        fl=mag(m-np.median(m)); er=fl*np.maximum(e,.003)*.921; out={}
        if inj is not None:
            rng=np.random.default_rng(inj); te=float(np.exp(rng.normal(np.log(22),.75))); u=float(rng.uniform(.01,1)); t0=float(rng.uniform(t.min(),t.max())); g=A(np.hypot(u,(t-t0)/te)); fl=fl*g; er=er*np.sqrt(g); out=dict(ite=te,iu=u,it0=t0)
        out.update(scan(t,fl,er,ps)); 
        # sharpness relative to star's own long-term behaviour
        out['id']=i; out['p2p']=float(np.subtract(*np.percentile(m,[97.5,2.5]))); return out
    except Exception as x: return dict(id=i,err=str(x)[:60])
def mag(x): return 10**(-.4*x)
if __name__=='__main__':
    tgz,out,every,inj,cls=sys.argv[1:6]; every=int(every); inj=int(inj); P={}
    for f in cls.split(','):
        for l in open('dl/cat/'+f):
            q=l.split(); v=[float(x) for x in (q[3::2] if len(q)>5 else q[3:4]) if x!='-']; P[q[0]]=(v+[])[:3]
    def gen():
        n=0
        with tarfile.open(tgz,'r|gz') as T:
            for x in T:
                if not x.isfile() or '/I/' not in x.name: continue
                i=x.name.split('/')[-1][:-4]
                if i not in P: continue
                n+=1
                if n%every: continue
                yield (i,T.extractfile(x).read(),P[i],n if inj else None)
    with Pool(4,init) as p: R=[r for r in p.imap_unordered(job,gen(),100) if r]
    json.dump(R,open(out,'w')); print(out,len(R),'err',sum('err' in r for r in R),[r['err'] for r in R if 'err' in r][:2])
