# correlated-noise tests (DETECT, SOURCE, SHAPE, COLOR) on ZTF / ASAS-SN survivors, and end-to-end injections drawn with weight = expected rate
# usage: survey real | survey src|nbr|dust N
import sys; sys.path.insert(0,'py'); from gp import *; import gp; from extscan import prep,refine,resid,tail,ok; from scan import init; import pickle,pandas as pd,time
KD={'zr':1.,'zg':1.34,'V':1.,'g':1.2}   # extinction relative to the reference band
class F2(Fit):
    def res(f,p,kind,full=False):   # bounded widths so that sparse data cannot overflow the model
        p=np.array(p,float)
        if kind=='dust': p[1]=np.clip(p[1],-5,8); p[2:]=np.clip(p[2:],-3,7)
        elif len(p): p[1]=np.clip(p[1],-3,7)
        return Fit.res(f,p,kind,full)
    def Y(f,z,p,kind):
        if kind!='dust' and kind!='col': return Fit.Y(f,z,p,kind)
        if kind=='col': k=np.exp(p[3]) if z.kd>1 else 1.; return z.X*(f.A(z,p[:3])**np.clip(k,.05,8))[:,None]
        x=z.t-p[0]; w=np.where(x<0,np.exp(p[2]),np.exp(p[3])); return z.X*mag(-p[1]*z.kd*np.exp(-.5*(x/w)**2))[:,None]
def gpfit(t,f,e,b,c,P,T0,TE,color=False):
    Z=[]
    for q in np.unique(b):
        s=b==q
        if s.sum()<45: continue
        cs=np.unique(c[s]); tt,cc=t[s],c[s]; nh=6 if s.sum()>200 else 4
        ex=(lambda y,X,cc=cc,cs=cs: np.array([(cc==x).astype(float) for x in cs[1:]]).T) if len(cs)>1 else None
        z=Set(q,tt,f[s],np.maximum(e[s],.004*f[s]),[P],nh,extra=ex); z.kd=KD[q]; Z.append(z)
    F=F2(Z,'18:00:00','-29:00:00',T0,min(TE,120)); lt=np.log(TE); st=[[T0,lt+d,u] for d,u in((0,.2),(0,.7),(-.5,.4))]
    n=F.go('null',None,None)['chi']; S=F.go('src0',st,[1,.1,.1]); N=F.go('nbr',st,[1,.1,.1]); D=F.go('dust',[[T0,q,lt+w,lt+w] for q,w in((.4,-.5),(.9,-.5),(.4,.2))],[1,.1,.1,.1]); x=S['x']
    o=dict(det=n-S['chi'],source=N['chi']-S['chi'],shape=D['chi']-S['chi'],gt0=float(x[0]),gte=float(np.exp(x[1])),gu0=float(abs(x[2])),chi=S['chi'],nn=int(sum(len(z.t) for z in Z)))
    y=(t-x[0])/np.exp(x[1]); fl=np.floor(t).astype(int); o['nl']=len(np.unique(fl[(y>-1)&(y<=0)])); o['nr']=len(np.unique(fl[(y<1)&(y>0)])); o['dcov']=o['nl']+o['nr']
    if len(Z)>1 and color:
        C=F.go('col',[[*x,0.],[*x,.3]],[1,.1,.1,.1])
        if C: o['ratio']=float(np.exp(C['x'][3]))
        if C: o['rsd']=float(C['sd'][3]*o['ratio'])
    return o
def job(a):
    tg,L,P,seed,kind,med=a; o=dict(id=tg,kind=kind)
    try:
        t,f,e,b,c=prep(L)
        if len(t)<60: o['few']=len(t); return o
        if kind!='real':
            rng=np.random.default_rng(seed); te=float(np.exp(rng.normal(np.log(med),.75))); u0=float(rng.uniform(.01,1)); t0=float(rng.uniform(t.min(),t.max())); o.update(te=te,iu=u0,it0=t0)
            if kind=='src': g=A(np.hypot(u0,(t-t0)/te)); f=f*g; e=e*np.sqrt(g)
            elif kind=='nbr': g=(A(np.hypot(u0,(t-t0)/te))-1)*float(10**rng.uniform(-1,.5)); f2=f+g; e=e*np.sqrt(f2/f); f=f2
            else:
                am=float(rng.uniform(.1,1.)); w1=float(np.exp(rng.uniform(np.log(8),np.log(120)))); w2=w1*float(np.exp(rng.normal(0,.4))); x=t-t0; k=np.array([KD[q] for q in b]); g=10**(.4*am*k*np.exp(-.5*(x/np.where(x<0,w1,w2))**2)); f=f*g; e=e*np.sqrt(g); te=max(w1,w2)
        P=refine(t,f,e,b,P); r,sg,g=resid(t,f,e,b,c,P); s=tail(t[g],r[g],sg[g]); o['s']=s; o['P']=P
        o['s1']=bool(ok(s) and (kind=='real' or abs(s['t0']-t0)<max(5,te)))
        if o['s1']: o.update(gpfit(t,f,e,b,c,P,s['t0'],s['te'],kind=='real'))
        return o
    except Exception as x: o['err']=repr(x)[:90]; return o
G=lambda r:'det' in r and r['det']>=100 and r['source']>=25 and r['shape']>=10
if __name__=='__main__':
    sv,kind=sys.argv[1:3]; t0=time.time(); z=pd.read_pickle('work/ext/rate.pkl'); z=z[z.survey==sv].drop_duplicates('target').set_index('target'); fs=sorted(glob.glob(f'work/ext/{sv}/lc_*.pkl')); med=lambda k:22 if min(z.l[k],360-z.l[k])<10 else 45
    if kind=='real': want={r['id'] for r in json.load(open(f'work/ext/{sv}_scan.json')) if r.get('ok')}; J=[]
    else:
        S=[r['id'] for r in json.load(open(f'work/ext/{sv}_scan.json')) if 'd' in r]; w=z.rate[S].values; rng=np.random.default_rng(5+len(kind)); want=set(rng.choice(S,int(sys.argv[3]),replace=False,p=w/w.sum())); J=[]
    for fn in fs:
        B=pickle.load(open(fn,'rb')); J+=[(k,B[k],z.period_days[k],int(z.source_id[k]%10**8)+len(kind),kind,med(k)) for k in B if k in want]
    with Pool(5,init) as p: R=list(p.imap_unordered(job,J,2))
    json.dump(R,open(f'work/ext/{sv}_gp_{kind}.json','w')); q=[r for r in R if r.get('s1')]
    print(sv,kind,'N',len(R),'stage1',len(q),'err',sum('err' in r for r in R),[r['err'] for r in R if 'err' in r][:2],'det',sum(r.get('det',0)>=100 for r in q),'pass',sum(map(G,q)),round(time.time()-t0),'s')
    if kind=='real':
        for r in sorted(filter(G,q),key=lambda r:-r['shape']): print(r['id'],z.star_class[r['id']],'G%.1f b%.1f'%(z.g_mag[r['id']],z.b[r['id']]),*(f"{k}={r[k]:.4g}" for k in('det','source','shape','gt0','gte','gu0','chi','nn','nl','nr')),'ratio %.2f+-%.2f'%(r.get('ratio',np.nan),r.get('rsd',np.nan)),'sec/d %.2f'%(r['s']['sec']/r['s']['d']))
