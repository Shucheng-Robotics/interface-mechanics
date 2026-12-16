"""Reproduce the equal-potential inverse study. No experimental data.
Python >=3.10; numpy, scipy, matplotlib. Outputs in this directory only.
"""
from pathlib import Path
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import csv
import numpy as np
from scipy.integrate import solve_bvp, simpson
from scipy.linalg import null_space
from scipy.optimize import least_squares
from scipy.stats import norm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
ROOT=Path(__file__).resolve().parent
PI=np.pi
BETA=.006
SEED=20261216
REPS=200
P0=np.array([.5,1.,2.,3.,4.,6.,8.,10.,13.,16.,19.,22.])
P=np.r_[-P0[::-1],P0]                # signed, controlled V. R0=a=1
H=np.array([-21.,-15.,-9.,-5.,-1.5,1.5,5.,9.,15.,21.])
S=np.linspace(0,1,1001)
SIG_F=.18
SIG_J=8.
LEVELS=(.001,.005,.01,.02)
def save(name,header,rows):
    with (ROOT/(name+'.csv')).open('w',encoding='utf8',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

def g(s,kind):
    if kind=='local':
        return .25+.215*np.exp(-((s-.33)/.105)**2)+.082*np.exp(-((s-.69)/.075)**2)
    sign=1. if kind=='wave' else -1.
    return .25+.2*np.sin(PI*s)**2*(1+sign*.8*np.sin(2*PI*s))

def direct(kind,p):
    """Use the original first order boundary value problem. No Fourier fit here."""
    def rhs(x,u,q): return -q[0]-p*(u+g(x,kind))
    def bc(u0,u1,q): return np.array([u0[0],u1[0]])
    z=np.linspace(0,1,100)
    sol=solve_bvp(rhs,bc,z,np.zeros((1,len(z))),p=[-.34*p],
                  tol=1.e-9,bc_tol=1.e-11,max_nodes=25000)
    if not sol.success: raise ValueError(sol.message)
    x=np.linspace(0,1,4097)
    c=g(x,kind)+sol.sol(x)[0]
    J=sol.p[0]
    F=BETA*p-simpson(c*sol.sol(x,1)[0],x=x)
    assert min(c)>0 and max(c)<1
    assert abs(F*p-BETA*p*p-simpson((J+p*c)**2,x=x))<2e-8
    return J,F

def matrix(p,n):
    """J=A theta, F=p beta + W (theta**2). Convention constant, cos, sin."""
    k=np.arange(1,n+1)*2*PI
    h=p[:,None]/(p[:,None]+1j*k)
    w=.5*p[:,None]*(1-h.real)
    return -p[:,None]*np.c_[np.ones(len(p)),h.real,h.imag],np.c_[np.zeros(len(p)),w,w]

def features(x,n):
    a=2*PI*x[:,None]*np.arange(1,n+1)
    return np.c_[np.ones(len(x)),np.cos(a),np.sin(a)]

def fit(J,F,p,n,sj,sf,reg):
    """Flux linear estimate; then simultaneous raw observations, beta>=0.
    Ridge is a fixed curvature penalty on all nonconstant Fourier harmonics.
    """
    A,W=matrix(p,n)
    k=np.arange(1,n+1)
    r=np.r_[0,k*k,k*k]/.18 if reg else np.zeros(1+2*n)
    t=np.linalg.lstsq(np.vstack((A/sj,np.diag(r))),
                      np.r_[J/sj,np.zeros(len(r))],rcond=None)[0]
    def project(x):
        return max(0.,p@(F-W@(x*x))/(p@p))
    def resid(v):
        x=v[:-1]
        return np.r_[(A@x-J)/sj,(W@(x*x)+v[-1]*p-F)/sf,r*x]
    def jac(v):
        return np.c_[np.vstack((A/sj,W*(2*v[:-1])/sf,np.diag(r))),
                     np.r_[np.zeros(len(p)),p/sf,np.zeros(len(r))]]
    sol=least_squares(resid,np.r_[t,max(1e-8,project(t))],jac=jac,
                      bounds=(np.r_[np.full(len(t),-np.inf),0.],np.inf),
                      ftol=1.e-10,xtol=1.e-10,gtol=1.e-10,max_nfev=250)
    if not sol.success: raise RuntimeError(sol.message)
    return [('sequential',t,project(t)),('joint',sol.x[:-1],sol.x[-1])]

def test_alias():
    # Symmetric and antisymmetric signed-speed observations.
    for m in (1,2,3,5,8):
        p=np.arange(1,m+1)*1.71
        k=np.arange(1,m+3)
        M=p[:,None]**2/(p[:,None]**2+(2*PI*k)**2)
        c=null_space(np.vstack((k*0+1,M)))[:,0]
        c*=.05/(2*PI*np.sum(abs(k*c)))
        assert max(abs(M@c))<1e-12 and abs(sum(c))<1e-12
        assert .1-2*PI*np.sum(abs(k*c))>0
    # A known slope and a fixed, asymmetric pair of monotone profiles.
    x=S
    d=.003*(np.cos(2*PI*x)-np.cos(4*PI*x))
    for v in [-10.,0.,10.]:
        w=np.exp(v*x)
        z=simpson(w,x=x)
        out=[simpson(w*(.4+.1*x+pm*d),x=x)/z for pm in [1,-1]]
        expect=.006*(v*v/(v*v+4*PI**2)-v*v/(v*v+16*PI**2))
        assert abs(out[0]-out[1]-expect)<1e-9
    # Distinct profiles hidden even with joint noisy data. Sum of cosines vanishes at endpoints.
    n=8
    A,W=matrix(P,n)
    G=null_space(np.ones((1,n)))
    _,_,vt=np.linalg.svd(A[:,1:n+1]@G,full_matrices=False)
    c=G@vt[-1]*np.sqrt(2)*.035
    base=np.r_[.35,np.zeros(2*n)]
    d=np.r_[0.,c,np.zeros(n)]
    profiles=[features(S,n)@(base+sgn*d) for sgn in [1,-1]]
    assert min(map(np.min,profiles))>0 and max(map(np.max,profiles))<1
    assert np.allclose(W@((base+d)**2),W@((base-d)**2))
    gap=np.linalg.norm(2*A@d)
    save('hidden-pair','s g_plus g_minus',zip(S,*profiles))
    save('hidden-modes','k coeff',enumerate(c,1))
    vals=[]
    for eta in LEVELS:
        sd=eta*SIG_J
        vals.append([eta,gap,sd,gap/sd,norm.cdf(-gap/(2*sd))])
    print('hidden',vals[0])
    save('hidden-test','noise gap_l2 sigma_J mahalanobis min_equal_prior_error',vals)

def run():
    test_alias()
    sv=[]
    for n in (1,2,3,4,5,6,7,8):
        A,_=matrix(P,n)
        x=np.linalg.svd(A,compute_uv=False)
        sv.extend([n,k+1,y,x[0]/x[-1]] for k,y in enumerate(x))
    save('singular-values','N index sigma condition',sv)
    results=[]; trials=[]; curve=[]; obs=[]; targets=[]; seeds=[]
    for qi,kind in enumerate(['wave','local']):
        t=g(S,kind)
        rms=lambda x:np.sqrt(simpson(x*x,x=S))
        scale=rms(t-simpson(t,x=S))
        btrue=scale**2
        p=np.r_[P,H]
        j,f=np.array([direct(kind,v) for v in p]).T
        targets.extend([kind,'train' if k<len(P) else 'holdout',v,y,w]
                       for k,(v,y,w) in enumerate(zip(p,j,f)))
        if kind=='wave':
            z=np.array([.35,-.1,0.,.08,-.04])
            A,W=matrix(p,2)
            assert np.max(abs(j-A@z))<1.e-9 and np.max(abs(f-p*BETA-W@(z*z)))<1.e-9
            mirror=np.array([direct('mirror',v) for v in P])
            assert np.max(abs(mirror[:,1]-f[:len(P)]))<1.e-9
            for eta in LEVELS:
                gap=np.linalg.norm(mirror[:,0]-j[:len(P)])/(eta*SIG_J)
                seeds.append([eta,.5,gap,norm.cdf(-gap/2)])
        print(kind,'equilibrium diffusion drag',btrue,flush=True)
        for li,eta in enumerate(LEVELS):
            sj=eta*SIG_J;sf=eta*SIG_F
            rng=np.random.default_rng(SEED+qi*100+li)
            Jobs=j[:len(P)]+rng.normal(0,sj,(REPS,len(P)))
            Fobs=f[:len(P)]+rng.normal(0,sf,(REPS,len(P)))
            obs.extend([kind,eta,v,Jobs[0,i],Fobs[0,i],sj,sf] for i,v in enumerate(P))
            for n,reg in [(2,False),(6,True)]:
                mats=features(S,n)
                Ah,Wh=matrix(H,n)
                estimates={'sequential':[],'joint':[]}
                metrics={'sequential':[],'joint':[]}
                for i,(J,F) in enumerate(zip(Jobs,Fobs)):
                    for method,theta,b in fit(J,F,P,n,sj,sf,reg):
                        gh=mats@theta
                        bd=.5*(theta[1:]@theta[1:])
                        val=[rms(gh-t)/scale,abs(b-BETA)/BETA,abs(bd-btrue)/btrue,
                             abs((b+bd)-(BETA+btrue))/(BETA+btrue),
                             np.sqrt(np.mean((Ah@theta-j[len(P):])**2))/SIG_J,
                             np.sqrt(np.mean((Wh@(theta*theta)+H*b-f[len(P):])**2))/SIG_F,
                             int(gh.min()<0 or gh.max()>1)]
                        estimates[method].append(gh)
                        metrics[method].append(val)
                        trials.append([kind,eta,n,method,i,b,bd,*val])
                for method in estimates:
                    vals=np.array(metrics[method])
                    row=[kind,eta,n,method,REPS,*np.quantile(vals[:,:6],[.5,.95],axis=0).T.flatten(),
                         vals[:,6].mean()]
                    results.append(row)
                    if method=='joint' and eta==.005: print('summary',row,flush=True)
                    if eta==.005:
                        lo,med,hi=np.quantile(estimates[method],[.05,.5,.95],axis=0)
                        curve.extend([kind,n,method,x,q,l,m,h] for x,q,l,m,h in zip(S,t,lo,med,hi))
    save('truth','case subset p J F',targets)
    save('observed','case noise p J F sd_J sd_F',obs)
    save('mirror-test','noise min_error_force joint_mahalanobis min_error_joint',seeds)
    save('summary','case noise N method replicates '+' '.join(k+q for k in
         ('profile','beta','drag','total','predJ','predF') for q in ('50','95'))+' invalid',results)
    save('trials','case noise N method repeat beta drag err_g err_beta err_drag err_total predJ predF invalid',trials)
    save('bands','case N method s truth q05 q50 q95',curve)
    print(len(trials),'fitted models',flush=True)
if __name__=='__main__':
    run()
