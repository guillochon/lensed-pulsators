# unrestricted two-source fit of 15613: reproduce the runaway solution
import sys; sys.argv=['x','src','15613','t']; src=open('py/binf.py').read().split("if __name__=='__main__':")[0]; exec(src); mode='src'
from scipy.optimize import least_squares
c0,p0=lm(x0,None,8); best=[]
for s,pa,q in((4,0,1),(4,np.pi,1),(4,np.pi/2,1),(4,-np.pi/2,1),(5,.4,3),(5,3.5,3)):
    f=lambda v:res(v[:3],(np.exp(v[3]),v[4],np.exp(v[5]))); r=least_squares(f,[*p0,np.log(s),pa,np.log(q)],x_scale=[1,.1,.1,.1,.1,.3],max_nfev=60,diff_step=1e-4); print('gain %.1f'%(c0-2*r.cost),'s %.1f pa %.2f q %.1f'%(np.exp(r.x[3]),r.x[4],np.exp(r.x[5])),flush=True)
