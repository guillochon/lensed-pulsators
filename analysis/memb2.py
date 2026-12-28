import csv,numpy as np; from scipy.optimize import minimize
for f in('vari_rrlyrae','vari_summary','vari_classifier_result'):
    for r in csv.DictReader(open(f'work/spec/dr4_{f}.csv')):
        if '4052499384268721152' in r.values(): print(f,{k:v[:12] for k,v in r.items() if v and (k in('pf','p1_o','pf_error','best_classification','best_class_name','best_class_score','num_clean_epochs_g','int_average_g','metallicity') or 'class' in k)})
X=np.load('work/spec/far.npy'); print('cols',X.shape,X[0].round(3)); d=X[:,[0,2]]; cv=lambda a,b,r:np.array([[a*a,r*a*b],[r*a*b,b*b]]); E=np.array([cv(x[1],x[3],x[4]) for x in X]); I=np.eye(2)
G=lambda d,V:np.exp(-.5*np.einsum('ni,nij,nj->n',d,np.linalg.inv(V),d))/(2*np.pi*np.sqrt(np.linalg.det(V)))
def nll(p): f=1/(1+np.exp(-p[6])); return -np.log(f*G(d-p[:2],E+np.exp(2*p[2])*I)+(1-f)*G(d-p[3:5],E+np.exp(2*p[5])*I)+1e-300).sum()
p=minimize(nll,[-2.7,-1.2,-1.4,-3,-4,.9,.7],method='Nelder-Mead',options=dict(maxiter=6000,maxfev=6000,xatol=1e-3,fatol=1e-3)).x; f=1/(1+np.exp(-p[6]))
def P(o,C,t): a=f*G((o-p[:2])[None],(C+np.exp(2*p[2])*I)[None])[0]; b=(1-f)*G((o-p[3:5])[None],(C+np.exp(2*p[5])*I)[None])[0]; print('%-48s pm %.2f %.2f  offset %.2f  P=%.4f'%(t,*o,np.hypot(*(o-p[:2])),a/(a+b)))
o=np.array([-2.5578,-1.3117]); s=np.array([.1557,.1271]); C=cv(*s,.4331813); sp=.2568682; c=np.array([.3545514,.355256])*s*sp
P(o,C,'as published')
tr=1/26.7; on=o+c/sp**2*(tr-1.0034014); Cn=C-np.outer(c,c)/sp**2; P(on,Cn,'given true parallax 0.037'); print('  conditional errors',np.sqrt(np.diag(Cn)).round(3))
k=(1.0034-tr)/sp; P(on,C*k*k,'same, errors scaled so parallax is 1 sigma (x%.1f)'%k); P(o,C*k*k,'published pm, scaled errors x%.1f'%k)
g=X[:,8]<1.4; w=X[:,5]/X[:,6]; print('comparison stars: ruwe<1.1 %d of %d; significant parallax >3.9 with ruwe<1.1: %d; |plx/err|>3.9 %d'%((X[:,8]<1.1).sum(),len(X),((w>3.9)&(X[:,8]<1.1)).sum(),(abs(w)>3.9).sum())); near=np.hypot(*(d-p[:2]).T)<.8; print('  those four: pm offset from Sgr mean',np.hypot(*(d[w>3.9]-p[:2]).T).round(2),'ruwe',X[w>3.9,8].round(2))
