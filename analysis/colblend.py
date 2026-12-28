# colour rule: loss of real events when unmagnified light has another colour; total-light V/I brightening ratio
import numpy as np; rg=np.random.default_rng(2); A=lambda u:(u*u+2)/(u*np.sqrt(u*u+4))
N=200000; u=rg.uniform(.01,1,N); a=A(u)
for lab,fI in(('share 0.8-1',rg.uniform(.8,1,N)),('share 0.5-1',rg.uniform(.5,1,N))):
    for dc in(-.5,.5,1.):   # blend V-I minus star V-I
        b=(1-fI)/fI; fV=1/(1+b*10**(-.4*dc)); r=np.log(1+fV*(a-1))/np.log(1+fI*(a-1)); print(lab,'blend redder by %+.1f'%dc,'ratio 5-95%% %.3f-%.3f'%tuple(np.percentile(r,[5,95])),'fail 3 sigma if error .01/.03/.1:',[round(float((abs(r-1)>3*s).mean()),3) for s in(.01,.03,.1)])
