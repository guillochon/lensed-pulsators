import sys; OUT=sys.argv[1]
import sys; sys.path.insert(0,'py'); from gp import *; from scan import init; init()
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as p
p.rcParams.update({'font.family':'serif','font.size':8,'axes.linewidth':.6,'xtick.direction':'in','ytick.direction':'in','axes.edgecolor':'#666666','pdf.fonttype':42,'mathtext.fontset':'cm'})
B,O,Q,K='#257de0','#f47230','#00b894','#191919'
def extra(P): return lambda tt,X: np.c_[tuple((tt/3000.)**2*g(k*2*np.pi*tt/P) for k in(1,2) for g in(np.cos,np.sin))]
CC={}
f,a=p.subplots(1,2,figsize=(7.1,2.7),gridspec_kw=dict(wspace=.2))
for ax,(i,P,t0,te,u0,nh,w,ra,de) in zip(a,(('04308',.51199989,3344.35,107,.7,8,330,'17:50:45.35','-33:58:01.4'),('05506',.64551560,2511.6,31.5,.9,10,110,'17:52:29.85','-29:55:34.7'))):
    z=ogle('OGLE-BLG-RRLYR-'+i,'o3rr','I',[P],nh,extra(P)); F=Fit([z],ra,de,t0,te); st=[[t0,np.log(te)+d,u] for d in(0,-.3) for u in(u0,.4)]
    s=F.go('src0',st,[1,.1,.1]); d=F.go('dust',[[t0,q,np.log(te)+v,np.log(te)+v] for q in(.4,.8) for v in(-.4,0)],[1,.1,.1,.1]); sp=min((F.go('src0',[[s['x'][0],s['x'][1]-.2,g*.5,.15,.15],[s['x'][0],s['x'][1]-.2,g*.5,-.15,.15]],[1,.1,.1,.1,.1]) for g in(1,-1)),key=lambda q:q['chi'])
    b=z.X@s['C'][0][0]; k=np.abs(z.t-t0)<w; print(i,s['chi'],d['chi'],sp['chi'])
    CC[i]=dict(t=z.t[k].tolist(),y=(2.5*np.log10(z.f[k]/b[k])).tolist(),e=(1.086*z.s[k]*z.p[2]/z.f[k]).tolist(),t0=t0,w=w,lens=list(map(float,s['x'])),bump=list(map(float,d['x'])))
    ax.errorbar(z.t[k],2.5*np.log10(z.f[k]/b[k]),1.086*z.s[k]*z.p[2]/z.f[k],fmt='o',ms=3.2,color=B,lw=.6,mec='w',mew=.3,zorder=2,label='OGLE-III $I$')
    g=np.linspace(t0-w,t0+w,900); ax.plot(g,2.5*np.log10(A(np.hypot(s['x'][2],(g-s['x'][0])/np.exp(s['x'][1])))),color=K,lw=1.4,label='point lens')
    if i=='04308':
        dn,de_=earth(ra,de,g,t0); x=sp['x']; gg=np.hypot((g-x[0])/np.exp(x[1])+x[3]*dn+x[4]*de_,x[2]-x[3]*de_+x[4]*dn); CC[i]['par']=[g.tolist(),(2.5*np.log10(A(gg))).tolist()]; ax.plot(g,2.5*np.log10(A(np.hypot((g-x[0])/np.exp(x[1])+x[3]*dn+x[4]*de_,x[2]-x[3]*de_+x[4]*dn))),color=O,lw=1.4,label='point lens + parallax')
    x=d['x']; y=g-x[0]; ax.plot(g,x[1]*np.exp(-.5*(y/np.where(y<0,np.exp(x[2]),np.exp(x[3])))**2),color=Q,lw=1.4,ls='--',label='smooth bump'); ax.set_title('OGLE-BLG-RRLYR-'+i,fontsize=8,loc='left',pad=3); ax.set_xlabel('HJD $-$ 2450000'); ax.set_ylim(-.08,.55); ax.set_xlim(t0-w,t0+w)
json.dump(CC,open(OUT+'/candidates.json','w'))
D=np.load('work/rrl_d.npy'); l,b,d=D.T; k=(np.abs(b)<6)&(np.abs(l)<8); h,e=np.histogram(d[k],np.arange(0,40.1,1)); json.dump(dict(n=h.tolist(),edges=e.tolist()),open(OUT+'/distance.json','w'))
E={}
for s in('o3','o4'): E[s]=[[r['te'],bool(r['s1']),bool(r.get('det',0)>=100 and r['source']>=25),bool(r.get('det',0)>=100 and r['source']>=25 and r['shape']>=10)] for r in json.load(open(f'work/if_{s}_src.json'))]
json.dump(E,open(OUT+'/efficiency.json','w'))
