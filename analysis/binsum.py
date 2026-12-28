# summary: refine best two-source/two-lens models, companion limits, injection check. usage binsum.py mode event
import sys,os,numpy as np,json,io,contextlib; mode0,e=sys.argv[1:3]; KM=e in('29501','23912','04646'); PRE='f_' if KM else ''; ARGV=sys.argv
sys.argv=['x',mode0,e,'t']; src=open('py/binf2.py' if KM else 'py/binf.py').read().split("if __name__=='__main__':")[0]; exec(src)
from scipy.optimize import least_squares
mode='src'; c0,p0=lm(x0,None,8); mode=mode0; T=25.
R=np.array([r for j in range(4) for r in json.load(open(f'work/bin/{PRE}{mode}_{e}_{j}.json'))['r']]); B=R[np.argsort(R[:,3])]
if mode=='src': f=lambda x:res(x[:3],(np.exp(x[3]),x[4],np.exp(x[5]))); st=lambda r:[*r[4:7],np.log(r[0]),r[1],np.log(r[2])]
else: f=lambda x:res(x[:3],(np.exp(x[3]),np.exp(x[4]),x[5],r[7])); st=lambda r:[*r[4:7],np.log(r[0]),np.log(r[1]),r[2]]
LG=np.log; lo,hi=([-np.inf]*3+[LG(.05),-10,LG(1e-3)],[np.inf]*3+[LG(6),10,LG(3)]) if mode=='src' else ([-np.inf]*3+[LG(.1),LG(1e-5),-10],[np.inf]*3+[LG(6),LG(1.01),10])
best=[]
for r in B[:4]:
    q=least_squares(f,st(r),x_scale=[1,.1,.1,.1,.1,.3],max_nfev=20,diff_step=1e-4,bounds=(lo,hi)); best.append((2*q.cost-c0,[round(float(v_),3) for v_ in np.r_[q.x[:3],np.exp(q.x[3]),q.x[4],q.x[5]]]))
print(mode,e,'n',sum(len(z.t) for z in F.S),'grid min %.1f'%B[0,3],'refined',min(best)[0].round(1),min(best)[1],flush=True)
b=min(best); rows=[]
ss=np.unique(R[:,0]); k2=2 if mode=='src' else 1; qs=np.unique(R[:,k2])
print('   fraction of angles excluded (dchi>25), rows s, columns q=',qs)
for s in ss: 
    fr=[float((R[(R[:,0]==s)&(R[:,k2]==q),3]>T).mean()) for q in qs]; rows.append(fr); print('   s %.2f'%s,np.round(fr,2))
json.dump(dict(s=ss.tolist(),q=qs.tolist(),f=rows,best=[float(b[0]),b[1]]),open(f'work/bin/sum_{mode}_{e}.json','w'))
if mode=='src': # inject companions into the real light curve; does the grid point recover them?
    rg=np.random.default_rng(1); base=[z.f.copy() for z in F.S]; cc=[np.linalg.lstsq(z.wh(np.c_[model(z,p0,None),np.ones(len(z.t))]),z.wf,rcond=None)[0] for z in F.S]; o=[]
    for s,q in((.3,.1),(.7,.1),(1.5,.1),(3.,.3)):
        d=[]
        for pa in rg.uniform(0,2*np.pi,4):
            for z,f0,c in zip(F.S,base,cc): u=np.hypot((z.t-p0[0])/np.exp(p0[1])-s*np.cos(pa),p0[2]-s*np.sin(pa)); z.wf=z.wh(f0+q*c[0]*(A(np.maximum(u,1e-6))-1))
            d.append(lm(p0,None,8)[0]-lm(p0,(s,pa,q),5)[0])
        o.append((s,q,np.round(d,0).tolist()))
    print('   injected (s,q): gain of two-source model',o)
