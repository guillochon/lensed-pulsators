import sys; sys.path.insert(0,sys.argv[1]); from scan import *; from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D=sys.argv[2]
E=[('KB182073','OGLE-BLG-DSCT-03534',8241.14,192.5,.012,[.07156161,.09139062]),('KB240789','OGLE-BLG-DSCT-04646',60441.75,19.46,.094,[.06552789,.05083342]),('KB161194','OGLE-BLG-RRLYR-29501',7601.62,46.3,.356,[.28348449]),('KB182535','OGLE-BLG-RRLYR-23912',8249.04,51.15,.173,[.50362202])]
fig,ax=plt.subplots(5,2,figsize=(13,14))
for n,(k,star,t0,te0,u0,ps) in enumerate(E):
    T,F,S,I=[],[],[],[]
    for j,f in enumerate(sorted(glob.glob(D+'/kmt/'+k+'/*_I.pysis'))):
        d=np.genfromtxt(f,comments='#',usecols=(0,1,2,5,6)); t=d[:,0]; t=np.where(t>2400000,t-2450000 if t0<50000 else t-2400000,t)
        g=(d[:,3]>0)&(d[:,3]<7)&(d[:,2]<4*np.nanmedian(d[:,2]))&(d[:,2]>0)&np.isfinite(d[:,1]); T.append(t[g]);F.append(-d[g,1]);S.append(d[g,2]);I.append(np.full(g.sum(),j))
    t,f,s,I=map(np.concatenate,(T,F,S,I)); 
    if t0>50000: off=50000
    C=np.array([(I==j).astype(float) for j in range(I.max()+1)]).T
    Xp=fourier(t-t0,ps,4 if len(ps)<2 or 1 else 4)[:,1:]
    def lin(p,kind,ret=False,w=None):
        a=A(np.hypot(np.exp(p[2]),(t-p[0])/np.exp(p[1]))); 
        Y={'src':np.c_[C,a,Xp*a[:,None]],'nbr':np.c_[C,a,Xp],'nopuls':np.c_[C,a]}[kind]
        c,*_=np.linalg.lstsq(Y*w[:,None],f*w,rcond=None); r=(f-Y@c)*w; return (r,c,a) if ret else r
    w=1/s; ok=np.ones(len(t),bool); res={}
    q=least_squares(lin,[t0,np.log(te0),np.log(u0)],args=('src',False,w),loss='soft_l1'); r,c,a=lin(q.x,'src',True,w)
    ss=np.ones(len(t))
    for j in range(I.max()+1): ss[I==j]=max(1.4826*np.median(np.abs(r[I==j])),.3)
    w=1/(s*ss); w=np.where(np.abs(r/ss)<5,w,w*1e-6)
    for kind in ('src','nbr','nopuls'):
        q=least_squares(lin,q.x,args=(kind,False,w)); r,c,a=lin(q.x,kind,True,w); res[kind]=(float(r@r),q.x,c,a)
    nc=C.shape[1]; c=res['src'][2]; Fs=c[nc]; amp=np.ptp(fourier(np.linspace(0,ps[0],200),ps[:1],4)[:,1:]@c[nc+1:nc+9]); cn=res['nbr'][2]; an=np.ptp(fourier(np.linspace(0,ps[0],200),ps[:1],4)[:,1:]@cn[nc+1:nc+9])
    x=res['src'][1]; print(k,star,'n',len(t),'chi2 src %.0f nbr %.0f nopuls %.0f'%tuple(res[z][0] for z in ('src','nbr','nopuls')),'| t0 %.2f tE %.1f u0 %.3f Amax %.1f'%(x[0],np.exp(x[1]),np.exp(x[2]),res['src'][3].max()),'| lensed flux %.0f; puls p2p/lensed flux: src %.3f, nbr %.3f'%(Fs,amp/Fs,an/cn[nc]))
    a=res['src'][3]; b=res['nopuls']; rr=(f-np.c_[C,b[3]]@b[2]); hi=(a>max(2,.35*a.max()))&(w>1e-3*np.median(w)); lo=(a<1.1)&(w>1e-3*np.median(w)); ph=(t/ps[0])%1
    for q_,(g,l) in enumerate(((lo,'baseline'),(hi,'magnified'))):
        ax[n,q_].plot(np.r_[ph[g],ph[g]+1],np.r_[rr[g],rr[g]],'.',ms=2,color='0.6'); bb=np.arange(0,1,.05); mm=[np.median(rr[g&(ph>=z)&(ph<z+.05)]) if (g&(ph>=z)&(ph<z+.05)).sum()>2 else np.nan for z in bb]; ax[n,q_].plot(np.r_[bb,bb+1]+.025,mm*2,'ro-'); ax[n,q_].set_title(f'{k} {star} {l} n={g.sum()} residual flux vs pulsation phase',fontsize=8); y=np.nanmax(np.abs(rr[g])) if g.sum() else 1; ax[n,q_].set_ylim(-4*np.std(rr[g]) if g.sum()>2 else -1,4*np.std(rr[g]) if g.sum()>2 else 1)
plt.tight_layout(); plt.savefig(sys.argv[3],dpi=55)
