import sys,numpy as np,json,io,contextlib,glob; sys.argv=['binf.py','src','29501','t']
src=open('py/binf.py').read().split("if __name__=='__main__':")[0]; exec(src)
c0,p0=lm(x0,None,8); r0=res(p0,None); idx=np.cumsum([0]+[len(z.t) for z in F.S])
al=[]
for z,a,b in zip(F.S,idx,idx[1:]):
    Y=z.wh(np.c_[model(z,p0,None),np.ones(len(z.t))]); c=np.linalg.lstsq(Y,z.wf,rcond=None)[0]; raw=z.f-np.c_[model(z,p0,None),np.ones(len(z.t))]@c; fl=c[0]; r=r0[a:b]; n=np.floor(z.t+(.2 if 'KMTC' in z.name else .7 if 'KMTA' in z.name else .4)); z.raw=raw/fl
    # night-coherent whitened residual: sum r / sqrt n
    N=[(k,(n==k).sum(),r[n==k].sum()/np.sqrt((n==k).sum()),(r[n==k]**2).sum(),np.median(raw[n==k])/fl) for k in np.unique(n) if (n==k).sum()>=3]; X=np.array(N); inn=np.abs(X[:,0]-p0[0])<100
    print(z.name,'nights',len(X),'sd of night score %.2f'%X[:,2].std(),'top by |score|',[(int(q[0]),int(q[1]),round(q[2],1),round(q[4],3)) for q in sorted(N,key=lambda q:-abs(q[2]))[:5]],'top by chi2/n',[(int(q[0]),int(q[1]),round(q[3]/q[1],1)) for q in sorted(N,key=lambda q:-q[3]/q[1])[:4]])
for z in F.S:
    k=np.abs(z.t-7595.6)<2.6; print(z.name,'GP',z.p.round(4)); print('   ',[(round(float(t),2),round(float(x),3),round(float(s/np.median(z.s)*1),2)) for t,x,s in zip(z.t[k],z.raw[k],z.s[k])])
f=[g for g in glob.glob('dl/kmt/KB161194/*C19_I.pysis')][0]; print(open(f).readline().strip()); d=np.genfromtxt(f,comments='#'); k=np.abs((d[:,0]%1e5 if d[0,0]<1e5 else d[:,0]-2450000)-7595.6)<1.6; print(d[k])
