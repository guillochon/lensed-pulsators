import sys; sys.path.insert(0,'py'); from scan import *
for i,d,t0,te in (('14277','blg_rrlyr',6425.5,31.9),('29501','blg_rrlyr',7601.8,32.7),('05506','o3rr',2511.7,31.7),('04308','o3rr',3342,117)):
    t,m,e=load(f'dl/x/{d}/phot/V/OGLE-BLG-RRLYR-{i}.dat'); k=np.abs(t-t0)<2*te; print(i,'V total',len(t),'in 2tE',k.sum(),[(round(a,2),b,c) for a,b,c in zip(t[k],m[k],e[k])][:40])
for k in ('KB161194','KB182535','KB240789'):
    for f in sorted(glob.glob(f'dl/kmt/{k}/*_V.pysis')): d=np.genfromtxt(f,comments='#'); print(f,d.shape)
