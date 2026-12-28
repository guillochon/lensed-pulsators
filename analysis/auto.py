import sys; sys.path.insert(0,sys.argv[1]); from fit import *; from sel import ok; import warnings; warnings.filterwarnings('ignore')
def job(a):
    i,p,ps,te,t0=a
    try:
        t,m,e=load(p); f=10**(-.4*(m-np.median(m))); er=f*e*.921
        w=(np.abs(t-t0)<900)|(np.arange(len(t))%max(1,len(t)//1500)==0); t,f,er=t[w],f[w],er[w]
        o=fit(t,f,er,ps[0],te,t0,nh=min(8,max(3,len(t)//25))); b=o['src']; T0,TE_,U=b['t0'],b['te'],b['u0']
        k=np.abs(t-T0)<TE_; near=np.abs(t-T0)<2*TE_; nn=lambda q:float(np.mean(np.minimum(np.abs(q['r'][near]),6)**2)) if near.any() else 99
        # null with same scale
        X=fourier(t-7000,[ps[0]],min(8,max(3,len(t)//25))); s=np.hypot(er,.003*f)*o['s']; c=np.linalg.lstsq(X/s[:,None],f/s,rcond=None)[0]; r0=np.minimum(np.abs((f-X@c)/s),6); 
        Fb=b['c'][-1]; Fs=b['c'][0]
        return dict(id=i,n=len(t),t0=T0,te=TE_,u0=U,fs=Fs/(Fs+Fb),src=b['chi2'],nbr=o['nbr']['chi2'],null=float((r0**2).sum()),rc=nn(b),rn=nn(o['nbr']),nin=int(k.sum()),lo=int(((t<T0)&near).sum()),hi=int(((t>T0)&near).sum()),nights=int(len(set(np.floor(t[k])))),scale=o['s'],nu=float(min(o['nbr']['te'],999)))
    except Exception as x: return dict(id=i,err=str(x)[:90])
if __name__=='__main__':
    D=sys.argv[2]; P=periods(D,'blg_'); P.update(periods(D,'gd_')); J=[]
    for s,d in (('scan_rr','blg_rrlyr/phot/I'),('scan_o3rr','o3rr/phot/I')) if len(sys.argv)<5 else [tuple(x.split(':')) for x in sys.argv[4:]]:
        for r in json.load(open(D+'/../work/'+s+'.json')):
            if 'd' in r and r['d']>0 and ok(r): J.append((r['id'],f"{D}/x/{d}/{r['id']}.dat",P[r['id']],r['te'],r['t0']))
    with Pool(5,init) as p: R=p.map(job,J,8)
    json.dump(R,open(sys.argv[3],'w')); G=[r for r in R if 'err' not in r]; print(len(J),len(G))
    good=[r for r in G if min(r['rc'],r['rn'])<3 and r['nights']>=4 and r['lo']>=2 and r['hi']>=2 and r['null']-min(r['src'],r['nbr'])>60 and 1<r['te']<500 and r['u0']<1.5]
    print('good',len(good))
    for r in sorted(good,key=lambda r:min(r['src'],r['nbr'])-r['null'])[:70]: print(r['id'],'n%d t0 %.1f tE %.1f u0 %.2f fs %.2f | null %.0f src %.0f nbr %.0f | red.chi2 near src %.2f nbr %.2f nights %d'%tuple(r[k] for k in ('n','t0','te','u0','fs','null','src','nbr','rc','rn','nights')))
