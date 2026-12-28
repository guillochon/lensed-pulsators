# 29501 without the CTIO night of poor seeing (HJD-2450000 = 7595.4-7595.8)
import sys,json,numpy as np; sys.argv=['x','src','29501','t']; src=open('py/binf2.py').read().split("if __name__=='__main__':")[0]
src=src.replace("import VBMicro","S=[z if 'KMTC' not in z.name else (lambda k:Set(z.name,z.t[k],z.f[k],z.s[k],[P],4,offset=True))((z.t<7595.3)|(z.t>7595.9)) for z in S]; F=Fit(S,v['ra'],v['de'],v['t0'],v['te']); import VBMicro",1); exec(src)
from scipy.optimize import least_squares
c0,p0=lm(x0,None,8); R=np.array([r for j in range(4) for r in json.load(open(f'work/bin/f_src_29501_{j}.json'))['r']]); B=R[np.argsort(R[:,3])][:8]; LG=np.log
f=lambda x:res(x[:3],(np.exp(x[3]),x[4],np.exp(x[5]))); out=[]
for r in list(B)+[[.583,1.898,.0023,0,7602.036,3.506,.564]]:
    q=least_squares(f,[*r[4:7],LG(r[0]),r[1],LG(max(r[2],.0011))],x_scale=[1,.1,.1,.1,.1,.3],max_nfev=20,diff_step=1e-4,bounds=([-np.inf]*3+[LG(.05),-10,LG(1e-3)],[np.inf]*3+[LG(6),10,LG(3)])); out.append((round(2*q.cost-c0,1),q.x.round(2).tolist()))
print('29501 night dropped: n',sum(len(z.t) for z in F.S),sorted(out)[:3])
