"""Independent forward solutions, raw-measurement simulations and universal bounds."""
from design import *
from scipy.integrate import solve_bvp,simpson
from scipy.optimize import root,brentq
from functools import lru_cache
def read(fname):
    with (base/(fname+'.csv')).open(encoding='utf-8-sig') as file:
        return list(csv.DictReader(file))
def schemes():
    wt=read('weights')
    for row in read('designs'):
        lines=[l for l in wt if (l['name'],l['sigma'])==(row['name'],row['sigma'])]
        arr=lambda k: np.array([float(l[k]) for l in lines])
        W=np.stack([np.r_[arr('betaF'),arr('betaJ')],np.r_[arr('b0F'),arr('b0J')]])
        n=arr('nF').astype(int); nj=arr('nJ').astype(int)
        p=arr('p'); sig=float(row['sigma'])
        rms,offset,bias,std=upper(p,n,W,sig,nj,4096)
        assert abs(norm(rms)*U-float(row['upper_joint']))<1.e-14
        assert np.max(abs(offset-[float(lines[0][k]) for k in ('intercept_beta','intercept_b0')]))<1e-12
        if row['name'].startswith('joint'):
            cs=[v for v in read('dual') if v['name']==row['name']]
            Y=np.array([[float(v['y1']),float(v['y2'])] for v in cs]).T
            lb=partition_bound(Y,n[0])[0]
            assert lb<=norm(rms)+1.e-10 and norm(rms)/lb<1.00001
        yield row['name'],p,n,nj,W,sig,offset,bias,std
# Smooth profiles inside A, including both parities and an all-high alias.
amp=.05/w
ratio=(4*w*w+P*P)/(4*(w*w+P*P))
alias_A=amp/(1+4*ratio)
truth={
 'ramp':([],[]),
 'sin_plus':([],[amp]),
 'sin_minus':([],[-amp]),
 'mixed':([.001,-.001],[.002,-.0009,.00025]),
 'cos_pair':([.0026,-.0026],[]),
 'alias_plus':([],[alias_A,-2*ratio*alias_A]),
 'alias_minus':([],[-alias_A,2*ratio*alias_A]),
 'third':([],[0,0,.05/(3*w)])}
def g(s,kind):
    c,b=truth[kind]
    return .4+d*s+sum(z*np.cos(w*i*s) for i,z in enumerate(c,1))+sum(z*np.sin(w*i*s) for i,z in enumerate(b,1))
def b_ramp(p):
    return d*d*(1/(2*p*np.tanh(p/2))-1/p**2)
def j_ramp(p):
    return -p*(.4+d*(-1/np.expm1(-p)-1/p))
def beta(kind):
    db=0.
    return .006+{'alias_plus':db,'alias_minus':-db}.get(kind,0)
def target(kind):
    x=np.linspace(0,1,8193)
    return np.array([beta(kind),simpson((g(x,kind)-.45)**2,x=x)])
@lru_cache(None)
def direct(p,kind):
    def rhs(s,u,flux):
        return -flux[0]-p*(u+g(s,kind))
    def bc(l,r,flux):
        return np.array([l[0],r[0]])
    grid=np.linspace(0,1,81)
    sol=solve_bvp(rhs,bc,grid,np.zeros((1,len(grid))),p=[-.45*p],tol=1.e-9,bc_tol=1.e-11,max_nodes=16000)
    assert sol.success
    x=np.linspace(0,1,4097)
    C=sol.sol(x)[0]+g(x,kind)
    J=sol.p[0]
    F=beta(kind)*p+simpson((J+p*C)**2,x=x)/p
    assert abs(J+p*simpson(C,x=x))<1e-9
    return F,J
def predict(p,W,offset,Z):
    # Z consists of the positive- and negative-speed raw means, in that order.
    Fp,Fm,Jp,Jm=Z
    xf=(.5*(Fp-Fm)-p*b_ramp(p))/(S*sf)
    xj=(.5*(Jp+Jm)-.5*(j_ramp(p)+j_ramp(-p)))/(S*sj)
    return (np.concatenate([xf,xj],axis=-1)@W.T+offset)*U+[0,d*d/12]
def simulations():
    rows=[];details=[];size=30000;gen=np.random.default_rng(170126)
    for kind,(c,b) in truth.items():
        assert abs(sum(c))<1.e-14
        assert w*(sum(i*abs(z) for i,z in enumerate(c,1))+sum(i*abs(z) for i,z in enumerate(b,1)))<=a+1e-12
    for p in (22.,-22.):
        assert norm(np.array(direct(p,'alias_plus'))-direct(p,'alias_minus'))<1e-10
    for name,p,n,nj,W,sig,offset,bias,std in schemes():
        for kind in truth:
            fp,jp=np.array([direct(x,kind) for x in p]).T
            fm,jm=np.array([direct(-x,kind) for x in p]).T
            # Average raw observations for each sign. Unobserved channels have zero weight.
            raw=[fp,fm,jp,jm]
            noisy=[]
            for i,(vals,count) in enumerate(zip(raw,(n,n,nj,nj))):
                sd=sig*(sf if i<2 else sj)
                y=np.zeros((size,len(p)))
                for k,m in enumerate(count):
                    if m>0:
                        y[:,k]=vals[k]+sd*gen.standard_normal((size,m//2)).mean(1)
                noisy.append(y)
            T=target(kind)
            bias0=predict(p,W,offset,raw)-T
            assert np.all(np.abs(bias0)<=U*bias+1e-11)
            err=predict(p,W,offset,noisy)-T
            rmse=np.sqrt(np.mean(err**2,axis=0))
            expected=np.hypot(bias0,std*U)
            assert np.max(abs(rmse/expected-1))<.025
            details.append(dict(name=name,sigma=sig,truth=kind,beta=T[0],b0=T[1],bias_beta=bias0[0],bias_b0=bias0[1],
                beta_mc=rmse[0],b0_mc=rmse[1],joint_mc=norm(rmse),joint_exact=norm(expected)))
        last=details[-len(truth):]
        rms=lambda key:sqrt(np.mean([x[key]**2 for x in last]))
        rows.append(dict(name=name,sigma=sig,repeats_per_profile=size,beta_mc=rms('beta_mc'),b0_mc=rms('b0_mc'),
            joint_mc=rms('joint_mc'),joint_exact=rms('joint_exact'),max_exact=max(x['joint_exact'] for x in last)))
        print(name,sig,*(round(v*1.e5,4) for v in list(rows[-1].values())[3:]),flush=True)
    put('simulation',rows);put('by_profile',details)
def universal(sig=S,N=24):
    # Bayesian information inequality in the genuine physical family
    A=2*d*a/w**2; B=.003; c=w*w/(8*d*d)
    tau=sig*sf/(w*np.sqrt(N))
    rho=w*sf/(2*d*sj)
    lam=(2*c*A)**2*(1/3-2/pi**2)
    D=np.diag([(pi*tau/B)**2,(pi*tau/A)**2])
    V=P*P/(P*P+w*w)
    H=lambda v:np.array([[v/(1-v),v],[v,(1+lam)*v*(1-v)+rho**2*v**2]])
    M=np.linalg.inv(D+H(V))
    Q=M@M
    h=(1+lam-rho**2)*Q[1,1]
    t=np.clip(1-(Q[0,0]/h)**(1/3),0,V)
    val=Q[0,0]/(1-t)**2+2*Q[0,1]+(1+lam)*Q[1,1]-2*h*t
    assert val>0
    old=D+np.mean([H(x*x/(x*x+w*w)) for x in vel],axis=0)
    return dict(sigma=sig,rms_all=tau*np.sqrt(np.trace(M)),rms_base=tau*np.sqrt(np.trace(np.linalg.inv(old))),min_slope=val)
def bounded():
    # Symmetric piecewise-linear witnesses for the deterministic-noise variant
    R=lambda p,r:np.cosh((.375-r)*p)/(2*np.cosh(p/8)*np.cosh(p/4))
    def eq(X):
        p,r=X;b=.375-r
        return R(p,r)-.9,b*np.tanh(p*b)-.125*np.tanh(p/8)-.25*np.tanh(p/4)
    ps,rs=root(eq,[15.38,.00545],tol=1.e-13).x
    assert norm(eq((ps,rs)))<1.e-12 and R(P,rs)>.5
    grid=np.arange(1,7,.5)
    maxF=np.max(2*d*a*(2*R(grid+.5,rs)-1)/grid-.00004*grid)
    assert maxF<.0009
    val=lambda r:4*d*a*((.5-r)**3-(.25-r)**3-1/16)/3
    ker=lambda x,p: (x*x-x+1/6)/4 if not p else np.cosh(p*(x-.5))/(4*p*np.sinh(p/2))-1/(2*p**2)
    rows=[]
    for p in [ps,16.]:
        r=brentq(lambda r:R(p,r)-.9,0,.1)
        diff=lambda q:ker(r,q)-ker(r+.25,q)
        alpha=diff(0)/diff(p)
        assert alpha>0
        rows.append(dict(p=p,r=r,alpha=alpha,t_lower=val(rs),upper_b=val(r)+a*a/96,
                      maxF_mid=maxF))
    put('bounded',rows)
if __name__=='__main__':
    put('universal',[universal(sig) for sig in [.001,S,.01,.02]])
    bounded()
    simulations()
