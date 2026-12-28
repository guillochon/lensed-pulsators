# 29501 without the CTIO night of poor seeing (HJD-2450000 = 7595.4-7595.8)
import sys,json,numpy as np; sys.argv=['x','lens','29501','t']; src=open('py/binf2.py').read().split("if __name__=='__main__':")[0]
src=src.replace("import VBMicro","S=[z if 'KMTC' not in z.name else (lambda k:Set(z.name,z.t[k],z.f[k],z.s[k],[P],4,offset=True))((z.t<7595.3)|(z.t>7595.9)) for z in S]; F=Fit(S,v['ra'],v['de'],v['t0'],v['te']); import VBMicro",1); exec(src)
from scipy.optimize import least_squares
mode='src'; c0,p0=lm(x0,None,8); mode='lens'; R=np.array([r for j in range(4) for r in json.load(open(f'work/bin/f_lens_29501_{j}.json'))['r']]); B=R[np.argsort(R[:,3])][:8]; LG=np.log
out=[]
for r in list(B)+[[.965,.0046,4.461,0,7602.007,3.501,.567,0.]]:
    f=lambda x:res(x[:3],(np.exp(x[3]),np.exp(x[4]),x[5],r[7]))
    q=least_squares(f,[*r[4:7],LG(r[0]),LG(r[1]),r[2]],x_scale=[1,.1,.1,.1,.1,.3],max_nfev=20,diff_step=1e-4,bounds=([-np.inf]*3+[LG(.1),LG(1e-5),-10],[np.inf]*3+[LG(6),LG(1.01),10])); out.append((round(2*q.cost-c0,1),q.x.round(2).tolist()))
print('29501 night dropped: n',sum(len(z.t) for z in F.S),sorted(out)[:3])
