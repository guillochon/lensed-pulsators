# distance of DSCT-04646 from J, Ks (VIRAC2, ESO safcat.VVVX_VIRAC_V2_SOURCES, sourceid 13464565010183, 0.26" from the OGLE position) and the fundamental-mode P-L relations of Bloom (2026, Table 2, DR4 bias-subtracted)
import numpy as np
P=0.06552789*24; P1=0.05083342*24; lp=np.log10(P/2.23)
J,H,K=16.90896,16.407522,16.00555; MJ,MH,MK=1.166-3.309*lp,1.041-3.374*lp,1.009-3.356*lp
EJK=(J-K)-(MJ-MK); EHK=(H-K)-(MH-MK)
print('period ratio %.4f'%(P1/P),'P0 %.3f h'%P,'M_J %.3f M_Ks %.3f'%(MJ,MK),'E(J-Ks) %.3f E(H-Ks) %.3f'%(EJK,EHK))
D=lambda mu:10**(mu/5-2)
for n,r in(('Alonso-Garcia 2017',.428),('Nishiyama 2009',1/(3.02-1))): print(n,'A_Ks/E %.3f A_Ks %.2f D %.2f kpc'%(r,r*EJK,D(K-MK-r*EJK)))
rng=np.random.default_rng(1);n=400000
# common offset 0.27 mag (Bloom), dust ratio uniform 0.39-0.50, 0.05 mag calibration per band (assumed), [Fe/H] offset -0.3+-0.3 with -0.17 mag/dex (assumed)
r=rng.uniform(.39,.50,n); ej=EJK+rng.normal(0,.05*2**.5,n)
for z,s in((0,0),(-.3,.3)):
    mu=K+rng.normal(0,.05,n)-MK+.17*(z+s*rng.normal(size=n))-r*ej-rng.normal(0,.27,n); q=np.percentile(D(mu),[16,50,84]); print('metallicity offset %.1f+-%.1f'%(z,s),'D 16/50/84',q.round(2),'half-width %.2f'%((q[2]-q[0])/2))
# optical check: PS1 r,i of the same calibration to V,I (Tonry et al. 2012) with A_I/E(V-I)=1.1-1.5
g,rr,i=1.950-2.863*lp,1.855-3.031*lp,1.901-3.044*lp; V=rr+.006+.474*(g-rr); I=i-.366-.136*(g-rr); E=20.712-18.577-(V-I)
print('V,I check: M_V %.2f M_I %.2f'%(V,I),[(k,round(D(18.577-I-k*E),1)) for k in(1.1,1.3,1.5)],'E(J-Ks)/E(V-I) %.2f'%(EJK/E))
print('if 30%% of the Ks light is blended: %.1f kpc'%(D(K-MK-.445*EJK)*.7**-.5))
