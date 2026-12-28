import sys; sys.path.insert(0,'py'); from gp import *; from scan import init; init()
EV={'15613':dict(ra='18:12:54.67',de='-27:01:09.3',P=.7102429,t0=4950.17,te=40,src=None,moa='gb17-R-9-2-14778',nh=8),
'14277':dict(ra='18:08:26.85',de='-26:40:54.0',P=.28249177,t0=6425.5,te=32,src='blg_rrlyr',nh=8,moa='gb14-R-10-0-1'),
'29501':dict(ra='17:47:55.82',de='-23:48:28.6',P=.28348449,t0=7601.8,te=33,src='blg_rrlyr',nh=8,kmt='KB161194',kh=4),
'05506':dict(ra='17:52:29.85',de='-29:55:34.7',P=.64551560,t0=2511.7,te=32,src='o3rr',nh=10),
'04308':dict(ra='17:50:45.35',de='-33:58:01.4',P=.51199999,t0=3342.,te=100,src='o3rr',nh=8),
'23912':dict(ra='17:38:27.13',de='-24:30:22.7',P=.50362202,t0=8249.2,te=36,src=None,kmt='KB182535',kh=5),
'04646':dict(ra='17:56:06.36',de='-28:15:59.6',P=.06552789,t0=10441.72,te=17,src=None,kmt='KB240789',kh=4,P2=.05083342)}
i=sys.argv[1]; v=EV[i]; opt=sys.argv[2:] ; star=('OGLE-BLG-DSCT-' if i=='04646' else 'OGLE-BLG-RRLYR-')+i
P=v['P']
def refine(P):
    if not v['src']: return P
    t,m,e=load(f"dl/x/{v['src']}/phot/I/{star}.dat"); f=mag(m-np.median(m)); k=np.abs(t-v['t0'])>2.5*v['te']; best=(1e99,P); T=np.ptp(t)
    for d in np.linspace(-1,1,81)*P*P/T*.6:
        X=fourier(t[k]-7000,[P+d],6); r=f[k]-X@np.linalg.lstsq(X,f[k],rcond=None)[0]; s=np.median(np.abs(r)); 
        if s<best[0]: best=(s,P+d)
    return best[1]
P=refine(P); extra=None
def dX(tt,X): # secular period change: t^2 derivative of leading harmonics
    w=2*np.pi*tt/P; q=(tt/3000.)**2; return np.c_[q*np.cos(w),q*np.sin(w),q*np.cos(2*w),q*np.sin(2*w)]
if 'blazhko' in opt:
    # strongest side-peak of the residuals, out of event
    t,m,e=load(f"dl/x/{v['src']}/phot/I/{star}.dat"); f=mag(m-np.median(m)); k=np.abs(t-v['t0'])>2.5*v['te']; X=np.c_[fourier(t-7000,P,v['nh']) if 0 else fourier(t-7000,[P],v['nh'])]; X=np.c_[X,dX(t-7000,X)]; c=np.linalg.lstsq(X[k],f[k],rcond=None)[0]; r=f-X@c; g=k&(np.abs(r)<4*1.48*np.median(np.abs(r[k]))); fr=np.arange(1/900,1/6,1/12000); best=(0,)
    for sg in (1,-1):
        for q in fr:
            y=2*np.pi*(1/P+sg*q)*(t[g]-7000); a=2*np.mean(r[g]*np.cos(y)); b=2*np.mean(r[g]*np.sin(y)); A2=np.hypot(a,b)
            if A2>best[0]: best=(A2,1/q,sg)
    print('Blazhko side-peak amplitude %.4f (rms %.4f) period %.1f d side %+d'%(best[0],np.std(r[g]),best[1],best[2])); PB=best[1]
    def extra(tt,X): 
        o=[dX(tt,X)]
        for h in (0,1,2,3):
            for sg in (1,-1):
                if h==0 and sg==-1: continue
                y=2*np.pi*tt*(h/P+sg/PB); o.append(np.c_[np.cos(y),np.sin(y)])
        return np.hstack(o)
elif 'pdot' in opt or i in('05506','14277','29501','04308'): extra=dX if v['src'] else None
S=[]; 
if v['src']: S.append(ogle(star,v['src'],'I',[P],v['nh'],extra))
if 'onlymoa' in opt: S=[]
if v.get('kmt') and 'nokmt' not in opt: S+=kmt(v['kmt'],[P,v['P2']] if 'P2' in v else [P],v['kh'])
if v.get('moa') and 'nomoa' not in opt: S.append(moa(v['moa'],[P],v['nh'],dX))
_f=fourier
F=Fit(S,v['ra'],v['de'],v['t0'],v['te']); out={'star':star,'P':P}
for z in S: print(i,z.name,'n',len(z.t),'in-event',int((np.abs(z.t-v['t0'])<v['te']).sum()),'GP sigma %.4f rho %.1f d, white x%.2f, jitter %.4f (%s)'%(*z.p,z.nk),flush=True)
lt=np.log(v['te']); t0=v['t0']; sc3=[1,.1,.1]; sc5=[1,.1,.1,.1,.1]
st=[[t0,lt+d,u_] for d in (0,-.4) for u_ in (.2,.6,1.)]
R={}
R['null']=F.go('null',None,None)
R['src0']=F.go('src0',st,sc3); R['src']=F.go('src',[list(R['src0']['x'])]+st[:3],sc3); R['nbr']=F.go('nbr',st,sc3)
R['dust']=F.go('dust',[[t0,a,lt+d,lt+d] for a in (.4,.9) for d in (-.6,0,.4)],[1,.1,.1,.1])
def pst(x): return [[x[0],x[1],s*max(abs(x[2]),.15),a,b] for s in (1,-1) for a,b in ((.15,.1),(-.15,.1),(.15,-.1),(-.15,-.1))]
fams={}
for kind in ('src0','src','nbr'):
    sols=[]
    for s in (1,-1):
        q=F.go(kind,[p for p in pst(R[kind]['x']) if np.sign(p[2])==s],sc5)
        if q: sols.append(q)
    for q in sols: fams.setdefault(kind,[]).append(q)
    R[kind+'_par']=min(sols,key=lambda q:q['chi'])
n0=R['null']['chi']
for k,q in R.items():
    if k=='null': print('null chi2 %.1f'%q['chi']); continue
    x=q['x']; ex=''
    if k.startswith('src') and not k.startswith('src0') and v['src']: ex=' fs %.3f+-%.3f'%F.fs(q)
    out[k]=dict(d=n0-q['chi'],x=list(map(float,x)),sd=list(map(float,q['sd'])))
    if k=='dust': print('dust  gain %.1f  t0 %.1f peak %.3f mag widths %.1f/%.1f d'%(n0-q['chi'],x[0],x[1],np.exp(x[2]),np.exp(x[3])))
    else: print(k,'gain %.1f t0 %.2f tE %.2f+-%.2f u0 %.3f+-%.3f'%(n0-q['chi'],x[0],np.exp(x[1]),np.exp(x[1])*q['sd'][1],x[2],q['sd'][2]),('piN %.3f+-%.3f piE %.3f+-%.3f'%(x[3],q['sd'][3],x[4],q['sd'][4]) if len(x)>3 else ''),ex,flush=True)
for k,L in fams.items(): print('families',k,[('u0 %+.2f tE %.0f piN %.2f piE %.2f gain %.1f'%(q['x'][2],np.exp(q['x'][1]),q['x'][3],q['x'][4],n0-q['chi'])) for q in L])
# colour: V brightening exponent kappa relative to I
Vs=[]
if v['src']:
    Pv=P; n=len(load(f"dl/x/{v['src']}/phot/V/{star}.dat")[0]); 
    if n>25: Vs.append(ogle(star,v['src'],'V',[P],3 if n<60 else 5))
if v.get('kmt') and 'nokmt' not in opt: Vs+=kmt(v['kmt'],[P,v['P2']] if 'P2' in v else [P],2 if i!='23912' else 3,'V')
if Vs and np.sum([(np.abs(z.t-t0)<1.5*v['te']).sum() for z in Vs])>0:
    b=R['src0']; G=Fit(Vs,v['ra'],v['de'],t0,v['te']); ks=np.linspace(0,3,61); tot=np.zeros(61)
    for z in Vs:
        a=G.A(z,b['x'])
        for m_,kk in enumerate(ks):
            Y=z.X*(a**kk)[:,None]; Y=np.c_[Y,np.ones(len(z.t))] if z.offset else Y; Y=z.wh(Y); r=z.wf-Y@np.linalg.lstsq(Y,z.wf,rcond=None)[0]; tot[m_]+=r@r
    c=np.polyfit(ks[max(0,tot.argmin()-4):tot.argmin()+5],tot[max(0,tot.argmin()-4):tot.argmin()+5],2); kb=-c[1]/2/c[0]; ke=1/np.sqrt(c[0]); print('COLOUR V/I brightening ratio %.3f +- %.3f ; -2lnL penalty: lens(1) %.1f dust(1.8) %.1f ; V points in event %d'%(kb,ke,np.interp(1,ks,tot)-tot.min(),np.interp(1.8,ks,tot)-tot.min(),sum((np.abs(z.t-t0)<v['te']).sum() for z in Vs))); out['kappa']=[float(kb),float(ke)]
json.dump(out,open('work/ev_'+i+'_'+'_'.join(opt)+'.json','w'))
