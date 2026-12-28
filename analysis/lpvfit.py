# point-lens test on long-period variables: frozen-GP fit of lens x pulsation against bump x pulsation and lensed neighbour
import sys,tarfile; sys.path.insert(0,'py'); from gp import *; from scan import init
def job(a):
    i,b,ps,r=a
    try:
        d=np.array(b.split(),float).reshape(-1,3); d=d[(d[:,2]<.3)&(d[:,1]<30)]; t,m,e=d.T; f=mag(m-np.median(m)); ps=[p for p in ps if 0<p<2000][:3]
        z=Set('OGLE_I',t,f,np.maximum(f*e*.921,.003*f),ps or [1e5],2)
        t0,te=r['t0'],r['te']; F=Fit([z],'18:00:00','-29:00:00',t0,te); lt=np.log(te); R={'null':F.go('null',None,None)}
        st=[[t0,lt+q,u] for q,u in((0,.2),(0,.7),(-.5,.4),(.4,.4))]
        R['src0']=F.go('src0',st,[1,.1,.1]); R['nbr']=F.go('nbr',st[:3],[1,.1,.1]); R['dust']=F.go('dust',[[t0,q,lt+w,lt+w] for q in(.3,.9) for w in(-.5,.2)],[1,.1,.1,.1])
        n=R['null']['chi']; x=R['src0']['x']; xx=(z.t-x[0])/np.exp(x[1]); q=np.abs(xx)
        return dict(id=i,**{k:float(n-R[k]['chi']) for k in('src0','nbr','dust')},chi=R['src0']['chi'],n=len(t),t0=float(x[0]),te=float(np.exp(x[1])),u0=float(abs(x[2])),nin=int((q<.5).sum()),nl=int(((xx>-1.5)&(xx<0)).sum()),nr=int(((xx<1.5)&(xx>0)).sum()),gs=float(z.p[0]),rho=float(z.p[1]),p2p=r['p2p'],I=float(np.median(m)))
    except Exception as x: return dict(id=i,err=repr(x)[:80])
if __name__=='__main__':
    tgz,sc,out,cls=sys.argv[1:5]; S={}
    for r in json.load(open(sc)):
        if 'd' in r and r['d']>100 and r['amp']>.12 and r['amp']>3*r['rms'] and r['neg']<.12*r['d'] and r['sec']<.25*r['d']: S[r['id']]=r
    P={}
    for f in cls.split(','):
        for l in open('dl/cat/'+f):
            q=l.split()
            if q[0] in S: P[q[0]]=[float(x) for x in (q[3::2] if len(q)>5 else q[3:4]) if x!='-']
    print('selected',len(S),flush=True); J=[]
    with tarfile.open(tgz,'r|gz') as T:
        for x in T:
            i=x.name.split('/')[-1][:-4]
            if x.isfile() and '/I/' in x.name and i in S: 
                b=T.extractfile(x).read(); J.append((i,b,P.get(i,[]),S[i]))
                if i[-6:] in('057214','060766','106003','129987','140709','158792','165822','211236','241546'): open('dl/x/lpv8/'+i+'.dat','wb').write(b)
    with Pool(6,init) as p: R=list(p.imap_unordered(job,J,4))
    json.dump(R,open(out,'w')); print(out,len(R),'err',sum('err' in r for r in R),[r for r in R if 'err' in r][:2])
