# rule 4 with blending: V/I ratio that ordinary dust clearing (1.8 on the star) gives in the total light
import numpy as np
from scipy.optimize import brentq
E={'14277':(.983,.006,.86,1.005,.020),'29501':(.85,.09,.70,1.01,.11),'23912':(1.05,.13,1.27,.80,.05)}
for n,(r,e,pk,fI,ef) in E.items():
    for f in sorted({round(min(fI,1),2),round(min(fI,1)-ef,2),round(min(fI,1)-2*ef,2),round(min(fI,1)-3*ef,2)},reverse=True):
        aI=(10**(.4*pk)-1)/f+1; aV=aI**1.8; R=lambda fV:np.log(1+fV*(aV-1))/np.log(1+f*(aI-1)); hi=r+3*e
        fV=brentq(lambda q:R(q)-hi,1e-4,1) if R(1.)>hi else 1; dc=-2.5*np.log10((1-fV)/(1-f)*f/fV) if f<1 and fV<1 else np.nan
        print(n,'I share %.2f: dust ratio with same-colour blend %.2f; observed %.2f+-%.2f (upper 3 sigma %.2f); needs V share < %.2f, i.e. blend bluer by > %.2f mag'%(f,R(f),r,e,hi,fV,-dc if dc==dc else np.nan))
