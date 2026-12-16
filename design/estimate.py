"""Use the saved estimators. Usage: python estimate.py readings.csv joint18 0.005"""
from pathlib import Path
import csv,sys
import numpy as np
root=Path(__file__).resolve().parent
def estimate(path,scheme='joint18',sigma=.005):
    with (root/('custom.csv' if scheme=='custom' else 'weights.csv')).open(encoding='utf8') as f:
        wt=[r for r in csv.DictReader(f) if r['name']==scheme and float(r['sigma'])==sigma]
    if not wt:raise ValueError('Unknown scheme or noise level')
    with Path(path).open(encoding='utf-8-sig') as f:
        obs=list(csv.DictReader(f))
    if len(obs)!=sum(int(r['nF']) for r in wt):raise ValueError('Wrong run count')
    ans=np.array([float(wt[0]['intercept_beta']),float(wt[0]['intercept_b0'])])
    for r in wt:
        p=float(r['p'])
        def mean(c,sign):
            a=[float(z[c]) for z in obs if abs(float(z['p'])-sign*p)<1e-8 and z[c].strip()]
            if 2*len(a)!=int(r['n'+c]) or not np.all(np.isfinite(a)):raise ValueError((p,c,sign))
            return np.mean(a) if a else 0.
        jl=lambda s:-s*(.4+.1*(-1/np.expm1(-s)-1/s))
        bl=.01*(1/(2*p*np.tanh(.5*p))-1/p**2)
        x=(.5*(mean('F',1)-mean('F',-1))-p*bl)/.0009
        jp,jm=mean('J',1),mean('J',-1)
        y=(.5*(jp+jm-jl(p)-jl(-p)))/.04 if int(r['nJ']) else 0.
        ans+=np.array([float(r[k+'F'])*x+float(r[k+'J'])*y for k in ['beta','b0']])
    return ans*1.e-4+[0,.01/12]
if __name__=='__main__':
    print('beta, b0',estimate(sys.argv[1],sys.argv[2],float(sys.argv[3])))
