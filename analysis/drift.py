import sys,io,contextlib; sys.argv=['x','15613']; src=open('py/events.py').read().split("lt=np.log(v['te'])")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
z=F.S[0]; t0=4950.08
def go(ex,tag):
    from scipy.optimize import least_squares
    def r(p,g=1.,full=0):
        a=F.A(z,p); Y=np.c_[a,z.X[:,1:]*(a**g)[:,None],np.ones(len(z.t))]; Y=np.c_[Y,ex] if ex is not None else Y; Y=z.wh(Y); return z.wf-Y@np.linalg.lstsq(Y,z.wf,rcond=None)[0]
    q=least_squares(r,[t0,np.log(36.48),.0955],x_scale=[1,.1,.1]); gs=np.linspace(.9,1.1,21); c=np.array([(r(q.x,g)**2).sum() for g in gs]); k=np.polyfit(gs,c,2); nb=least_squares(lambda p:r(p,0.),q.x,x_scale=[1,.1,.1]); print(tag,'chi %.1f'%(2*q.cost),'t0 %.2f tE %.2f u0 %.4f'%(q.x[0],np.exp(q.x[1]),abs(q.x[2])),'exponent %.3f+-%.3f'%(-k[1]/2/k[0],1/np.sqrt(k[0])),'over neighbor %.0f'%(2*nb.cost-2*q.cost))
x=(z.t-t0)/1000; s=((np.abs(z.t-t0)<150)*1.)
go(None,'no drift'); go(np.c_[x],'linear, whole baseline'); go(np.c_[s,s*x],'offset+slope within 150 d')
