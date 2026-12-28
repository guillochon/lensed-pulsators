# FLAT: with the event modelled, largest other point-lens-like excursion in any season of any data set (OGLE-III, OGLE-IV, MOA, KMTNet)
import sys; sys.path.insert(0,'py'); from gp import *; from scan import init; init()
S='OGLE-BLG-RRLYR-'; P2={l.split()[0][-5:]:float(l.split()[3]) for f in('ab','c') for l in open(f'dl/cat/blg_RR{f}.dat')}; C=[('02330',S+'02330',P2['02330'],7183.,4.6,1.198,['blg_rrlyr'],[],None,'18:00:00','-29:00:00'),('65530',S+'65530',P2['65530'],8330.,.5,.3,['blg_rrlyr'],[],None,'18:00:00','-29:00:00'),('14277',S+'14277',.28249177,6425.31,31.7,.422,['blg_rrlyr','o3rr'],['gb14-R-10-0-1'],None,'18:08:26.85','-26:40:54.0'),
('29501',S+'29501',.28348449,7601.8,33.2,.564,['blg_rrlyr','o3rr'],[],'KB161194','17:47:55.82','-23:48:28.6'),
('23912',S+'23912',.50362202,8249.2,36,.322,['blg_rrlyr','o3rr'],[],'KB182535','17:38:27.13','-24:30:22.7'),
('15613',S+'15613',.7102429,4950.08,36.5,.095,['blg_rrlyr','o3rr'],['gb17-R-9-2-14778'],None,'18:12:54.67','-27:01:09.3'),
('05506',S+'05506',.64551560,2511.6,31.5,.906,['blg_rrlyr','o3rr'],['gb5-R-5-6-1093182'],None,'17:52:29.85','-29:55:34.7'),
('04308',S+'04308',.51199999,3344.3,107,.71,['blg_rrlyr','o3rr'],['gb1-R-9-4-173'],None,'17:50:45.35','-33:58:01.4'),
('04646','OGLE-BLG-DSCT-04646',(.06552789,.05083342),10441.74,16.7,.117,['blg_dsct'],[],'KB240789','17:56:06.36','-28:15:59.6')]
c=[q for q in C if q[0]==sys.argv[1]][0]; n,star,P,t0,te,u0,dirs,mo,km,ra,de=c; P=list(P) if isinstance(P,tuple) else [P]
def ref(t,f,s,P0,ex=None):
    T=np.ptp(t); b=(1e9,P0); k=np.abs(t-t0)>2.5*te
    for d in np.linspace(-1,1,161)*P0*P0/T*1.5:
        X=fourier(t[k]-7000,[P0+d]+P[1:],4); q=np.median(np.abs(f[k]-X@np.linalg.lstsq(X,f[k],rcond=None)[0])); b=min(b,(q,P0+d))
    return b[1]
Z=[]
for d in dirs:
    fn=f'dl/x/{d}/phot/I/{star}.dat'
    if not os.path.exists(fn): print('  no',d); continue
    t,m,e=load(fn)
    if len(t)<45: print('  few',d,len(t)); continue
    f=mag(m-np.median(m)); p=ref(t,f,e,P[0]); Z.append(Set(d,t,f,np.maximum(f*e*.921,.002*f),[p]+P[1:],8 if len(t)>200 else 4))
for q in mo:
    z=moa(q,P,6); p=ref(z.t,z.f,z.s,P[0]); Z.append(moa(q,[p],6))
if km: Z+=[z for z in kmt(km,P,4) if np.ptp(z.t)>0]
for z in Z:
    z.noise(t0,te)
    if z.nk=='borrowed': continue
    a=A(np.hypot(u0,(z.t-t0)/te)); B=z.X*a[:,None]; B=np.c_[B,np.ones(len(z.t))]; W=z.wh(B); Q,_=np.linalg.qr(W); r=z.wf-Q@(Q.T@z.wf); base=np.maximum(z.X@np.linalg.lstsq(W,z.wf,rcond=None)[0][:-1],.2 if 'MOA' not in z.name else -1e9)
    best=(0,0,0,0,0); neg=0
    for tE in (8,15,30,60,100):
        G=np.arange(z.t.min(),z.t.max(),tE/3); G=G[np.abs(G-t0)>2.5*max(te,tE)]
        for i in range(0,len(G),200):
            g=G[i:i+200]; T=(A(np.hypot(.6,(z.t[:,None]-g)/tE))-1); nn=(np.abs(z.t[:,None]-g)<tE).sum(0); T=T*base[:,None]; Tw=z.wh(T); Tw=Tw-Q@(Q.T@Tw); s=(Tw**2).sum(0); am=np.divide(Tw.T@r,s,out=np.zeros(len(g)),where=(s>1e-9)&(nn>=5)); dc=am*am*s
            k=np.where(am>0,dc,0).argmax(); 
            if am[k]>0 and dc[k]>best[0]: best=(float(dc[k]),float(g[k]),tE,float(am[k]),int(nn[k]))
            neg=max(neg,float(np.where(am<0,dc,0).max()))
    print(n,z.name,'n',len(z.t),'span %.0f-%.0f'%(z.t.min(),z.t.max()),'max other excursion dchi2 %.1f at %.0f (tE %g, A-1 scale %.3f, n %d); max negative %.1f'%(*best,neg),flush=True)
