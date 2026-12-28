import sys; OUT=sys.argv[1]
import sys; sys.path.insert(0,'py'); from gp import *; from scan import init; init()
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as p
p.rcParams.update({'font.family':'serif','font.size':8,'axes.linewidth':.6,'xtick.direction':'in','ytick.direction':'in','axes.edgecolor':'#666666','pdf.fonttype':42,'mathtext.fontset':'cm'})
B,O,Q,K='#257de0','#f47230','#00b894','#191919'
C=[('RRLYR-14277','14277',['OGLE:blg_rrlyr','MOA:gb14-R-10-0-1'],[.28249177],6425.31,31.71,.422,8),
('RRLYR-15613','15613',['MOA:gb17-R-9-2-14778'],[.7102429],4950.08,36.48,.095,8),
('RRLYR-29501','29501',['OGLE:blg_rrlyr','KMT:KB161194'],[.28348449],7601.8,33.24,.564,4),
('RRLYR-23912','23912',['KMT:KB182535'],[.50362202],8249.2,35.98,.322,5),
('DSCT-04646','04646',['KMT:KB240789'],[.06552789,.05083342],10441.74,16.72,.117,4)]
def sets(star,L,P,nh):
    o=[]
    for s in L:
        k,v=s.split(':')
        if k=='OGLE': o.append(ogle('OGLE-BLG-'+star,v,'I',P,nh))
        elif k=='MOA': o.append(moa(v,P,nh))
        else: o+=kmt(v,P,nh)
    return o
nm=lambda z:'OGLE' if z.name.startswith('OGLE') else 'MOA' if z.name.startswith('MOA') else 'KMTNet'
col={'OGLE':B,'MOA':O,'KMTNet':Q}
DD={};PP={}
f,a=p.subplots(5,2,figsize=(7.1,8.6),gridspec_kw=dict(width_ratios=[2.3,1],hspace=.33,wspace=.27)); out={}
for r,(star,i,L,P,t0,te,u0,nh) in enumerate(C):
    S=sets(star,L,P,nh); F=Fit(S,'18:00:00','-29:00:00',t0,te); q=F.go('src',[[t0,np.log(te),u0]],[1,.1,.1]); x=q['x']; t0,te,u0=x[0],np.exp(x[1]),abs(x[2]); ax,bx=a[r]; w=2.6*te; seen=set(); al={}
    for z,(c,Y) in sorted(zip(S,q['C']),key=lambda v:nm(v[0])!='MOA'):
        n=z.X.shape[1]; pul=z.X@c[:n]; con=c[n] if len(c)>n else 0; am=(z.f-con)/pul; er=z.s/np.abs(pul); k=(np.abs(z.t-t0)<w)&(er<.35)&(pul>.2*c[0]); 
        DD.setdefault(star+'|'+nm(z),[]).append(np.c_[z.t[k],2.5*np.log10(np.maximum(am[k],.3))]); ax.plot(z.t[k],2.5*np.log10(np.maximum(am[k],.3)),'.',ms=2 if k.sum()>300 else 3.2,color=col[nm(z)],alpha=.55 if k.sum()>300 else .9,label=nm(z) if nm(z) not in seen else None,rasterized=True,mew=0); seen.add(nm(z))
        A_=A(np.hypot(u0,(z.t-t0)/te)); tm=z.X[:,1:]@c[1:n]; 
        for lo,hi in ((1,1.03),(1.03,1.34),(1.34,1.8),(1.8,2.6),(2.6,4),(4,7),(7,12)):
            kk=(A_>=lo)&(A_<hi)&(z.s<4*np.median(z.s))
            if kk.sum()<12: continue
            M=np.c_[np.ones(kk.sum()),A_[kk],tm[kk]] if hi>1.03 else np.c_[np.ones(kk.sum()),tm[kk]]; e=np.hypot(z.p[2]*z.s[kk],np.hypot(z.p[3],z.p[0])); W=M/e[:,None]; v=np.linalg.pinv(W.T@W); b=v@(W.T@(z.f[kk]/e)); al.setdefault((nm(z),lo),[]).append((b[-1],np.sqrt(v[-1,-1]),A_[kk].mean()))
    g=np.linspace(t0-w,t0+w,600); ax.plot(g,2.5*np.log10(A(np.hypot(u0,(g-t0)/te))),color=K,lw=1); ax.set_xlim(t0-w,t0+w); top=2.5*np.log10(A(u0)); ax.set_ylim(-.22,top*1.12+.1); ax.set_title('OGLE-BLG-'+star,fontsize=8,loc='left',pad=3); ax.legend(frameon=False,loc='upper right',fontsize=7,markerscale=3,handletextpad=.1)
    for h in {k[0] for k in al}:
        X=[];Yy=[];E=[]
        for (hh,lo),v in sorted(al.items()):
            if hh!=h: continue
            v=np.array(v); wt=1/v[:,1]**2; e=1/np.sqrt(wt.sum()); 
            if e<.8: X.append((v[:,2]*wt).sum()/wt.sum()); Yy.append((v[:,0]*wt).sum()/wt.sum()); E.append(e)
        bx.errorbar(X,Yy,E,fmt='o',ms=4,color=col[h],lw=1,mec='w',mew=.5,zorder=3); out[star+' '+h]=[list(map(float,q_)) for q_ in(X,Yy,E)]
    PP[star]=[float(t0),float(te),float(u0)]; mx=A(u0)*1.15; bx.plot([1,mx],[1,mx],color=K,lw=1); bx.plot([1,mx],[1,1],color='#666666',lw=1,ls='--'); bx.set_xlim(.8,mx); bx.set_ylim(0,mx*1.1); bx.set_ylabel('Pulsation amplitude',fontsize=8)
    if r==0: bx.text(1.05,mx*.86,'pulsator lensed',ha='left',fontsize=7,color=K); bx.text(mx*.97,.55,'neighbour lensed',ha='right',fontsize=7,color='#666666')
np.savez_compressed(OUT+'/events.npz',**{k:np.vstack(v).astype(np.float32) for k,v in DD.items()}); json.dump(dict(par=PP,amp=out),open(OUT+'/events.json','w'))
