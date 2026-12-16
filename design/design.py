"""Design on raw paired F,J with unknown monotone interface. No experimental data."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[k]='1'
from pathlib import Path
import csv
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize_scalar
from scipy.linalg import norm
from math import pi,sqrt
import warnings
base=Path(__file__).resolve().parent
w=2*pi
S=.005
sf,sj=.18,8.
U=1.e-4
P=22.
a,d=.05,.1
cv=np.sqrt(8)*d*a/U
cu=a*a/U
f=U/(S*sf)
j=-U/(2*d*S*sj)
vel=np.array([.5,1,2,3,4,6,8,10,13,16,19,22.])
def put(name,rows):
    with (base/(name+'.csv')).open('w',encoding='utf8',newline='') as fh:
        wr=csv.DictWriter(fh,fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
def mats(p,K):
    p=np.asarray(p,float)
    x=(w*np.arange(1,K+1))**-2
    v=cv*x
    u=cu*x
    r=1/(1+p[:,None]**2*x)
    Ar=f*p[:,None]*np.c_[np.ones(len(p)),r*v,r*u]
    Jr=j*p[:,None]**2*np.c_[np.zeros(len(p)),r*v,np.zeros_like(r)]
    T=np.zeros((2,2*K+1))
    T[0,0]=1
    T[1,1:K+1]=v
    T[1,K+1:]=u
    return np.vstack([Ar,Jr]),T
# Entries of W multiply normalized differences. Rows are beta and b0.
def fit(p,n=None,nj=None,sigma=S,K=44,N=24,model='paired'):
    m=len(p)
    A,T=mats(p,K)
    W=cp.Variable((2,2*m))
    E=cp.Variable(T.shape)
    extra=(model=='limited' and n is None and 0<nj<N)
    if extra:
        F0=cp.Variable((2,m))
        total=W+cp.hstack([F0,np.zeros((2,m))])
    else: total=W
    eq=E==T-total@A
    cons=[eq,E[:,0]==0]
    e=E[:,1+K:]
    D=cp.norm(E[:,1:1+K],axis=1)+.5*(cp.pos(cp.max(e,axis=1))+cp.pos(cp.max(-e,axis=1)))
    if n is None:
        if extra:
            nz=cp.square(cp.sum(cp.norm(cp.vstack([W[:,:m],W[:,m:]]),axis=0)))/nj+cp.square(cp.sum(cp.norm(F0,axis=0)))/(N-nj)
        elif model=='limited' and nj==0:
            nz=cp.square(cp.sum(cp.norm(W[:,:m],axis=0)))/N
            cons.append(W[:,m:]==0)
        elif model=='paired':
            nz=cp.square(cp.sum(cp.norm(cp.vstack([W[:,:m],W[:,m:]]),axis=0)))/N
        else:
            nz=cp.square(cp.sum(cp.norm(W[:,:m],axis=0)))/N+cp.square(cp.sum(cp.norm(W[:,m:],axis=0)))/float(nj)
    else:
        n=np.r_[n,n if nj is None else nj].astype(float)
        empty=np.flatnonzero(n==0)
        if len(empty):cons.append(W[:,empty]==0)
        nz=cp.sum_squares(cp.multiply(W,np.maximum(n,1)**-.5))
    risk=cp.sum_squares(D)+(sigma/S)**2*nz
    prob=cp.Problem(cp.Minimize(risk),cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",UserWarning)
        prob.solve(solver='CLARABEL',tol_gap_abs=2.e-10,tol_gap_rel=2.e-10,tol_feas=1.e-10,max_iter=200)
    assert prob.status in ('optimal','optimal_inaccurate')
    Y=-eq.dual_value
    W=W.value
    if extra:
        return W,Y,sqrt(max(0,prob.value)),F0.value
    if n is not None: W[:,empty]=0.
    imax=np.argmax(np.abs(A[:,0])*(np.ones(2*m) if n is None else (n>0)))
    W[:,imax]+=(T[:,0]-W@A[:,0])/A[imax,0]
    return W,Y,sqrt(max(0,prob.value))
def allocation(W,N=24):
    i=W.shape[1]//2
    l=norm(np.vstack([W[:,:i],W[:,i:]]),axis=0)
    return l*N/l.sum()
def upper(p,n,W,sigma=S,nj=None,K=1024):
    p=np.asarray(p)
    A,T=mats(p,K)
    E=T-W@A
    assert abs(E[:,0]).max()<1e-11
    m=len(p)
    # exact upper and lower brackets for the missing modes using |r|<=1
    L=np.array([0.,1.])+abs(W[:,:m])@(p*f)
    L2=L+abs(W[:,m:])@(p*p*abs(j))
    vec2=(E[:,1:1+K]**2).sum(1)+(cv*L2/(w*w))**2/(3*K**3)
    tail=cu*L/(w*(K+1))**2
    lo=np.minimum(-tail,E[:,K+1:].min(1))
    hi=np.maximum(tail,E[:,K+1:].max(1))
    bias=np.sqrt(vec2)+.5*(hi-lo)
    offset=.5*(hi+lo)
    counts=np.r_[n,n if nj is None else nj]
    assert norm(W[:,counts==0])<1e-10
    var=(sigma/S)**2*(W**2/np.maximum(counts,1)).sum(1)
    return np.sqrt(bias**2+var),offset,bias,np.sqrt(var)
def supcert(Y,step=.005,left=.5,right=P):
    # Interpolation remainder for Frobenius norm (paired or separate).
    K=(Y.shape[1]-1)//2
    x=(w*np.arange(1,K+1))**-2
    Cv=Y[:,1:K+1]*(cv*x)
    Cu=Y[:,K+1:]*(cu*x)
    t=np.linspace(left,right,round((right-left)/step)+1)
    R=1/(1+x[:,None]*t**2)
    F=f*t*(Y[:,0,None]+(Cv+Cu)@R)
    J=j*t**2*(Cv@R)
    ddF=6*f*norm(Cv+Cu,axis=0)@np.sqrt(x)
    ddJ=2*abs(j)*norm(Cv,axis=0).sum()
    h=t[1]-t[0]
    return np.array([norm(C,axis=0).max()+b*h*h/8 for C,b in [(np.vstack([F,J]),np.hypot(ddF,ddJ)),(F,ddF),(J,ddJ)]])
def lower(Y,sigma=S,N=24,M=None,p=None,n=None,nj=None):
    K=(Y.shape[1]-1)//2
    _,T=mats([1],K)
    Du=Y[:,K+1:]
    s=np.maximum.reduce([norm(Y[:,1:K+1],axis=1),2*np.maximum(Du,0).sum(1),2*np.maximum(-Du,0).sum(1)])
    if p is None:
        h,hf,hj=supcert(Y)
        z=N*h*h if M is None else N*hf**2+M*hj**2
    else:
        A,T=mats(p,K)
        z=np.sum((Y@A.T)**2*np.r_[n,n if nj is None else nj])
    return abs(np.sum(T*Y))/np.sqrt(s@s+(S/sigma)**2*z)


def checkbound(Y,z,sigma=S):
    K=(Y.shape[1]-1)//2
    _,T=mats([1],K)
    u=Y[:,1+K:]
    s=np.maximum.reduce([norm(Y[:,1:K+1],axis=1),2*np.maximum(u,0).sum(1),2*np.maximum(-u,0).sum(1)])
    return abs(np.sum(T*Y))/sqrt(s@s+(S/sigma)**2*z)
def partition_bound(Y,low,step=.001):
    L=supcert(Y,step=step,left=0,right=12)[0]
    H=supcert(Y,step=step,left=12,right=22)[0]
    if low==20: assert L<H
    if low==18: assert L>H
    return checkbound(Y,low*L**2+(24-low)*H**2),L,H
def make(name,p,n,nj=None,sig=S,K=104):
    p,n=np.asarray(p),np.asarray(n,int)
    if nj is None:nj=n.copy()
    nj=np.asarray(nj,int)
    assert np.all(n%2==0) and np.all(nj%2==0) and n.sum()==24 and np.all(nj<=n)
    W,Y,r=fit(p,n,nj,sigma=sig,K=K)
    rm,offset,bias,std=upper(p,n,W,sig,nj,K=4096)
    fixed=lower(Y,sig,p=p,n=n,nj=nj)
    assert norm(rm)+1e-8>=fixed
    return dict(name=name,p=p,n=n,nj=nj,W=W,Y=Y,sig=sig,offset=offset,bias=bias,std=std,
                bound=rm,risk=norm(rm),fixed=fixed)
def propose():
    # Sparse continuous relaxation on a mesh. A certificate uses the full interval.
    rows=[]
    grid=np.r_[np.arange(.5,22,.15),22.]
    for sig,nj in [(S,24),(.001,24),(.01,24),(.02,24),(S,8),(S,0)]:
        ans=fit(grid,nj=nj,sigma=sig,K=56,model='limited' if nj<24 else 'paired')
        W,Y,r=ans[:3]
        hb,hf,_=supcert(Y,left=0)
        lb=checkbound(Y,nj*hb**2+(24-nj)*hf**2,sig)
        if nj:
            groups=[('both',allocation(W,nj))]
            if nj<24:
                ng=norm(ans[3],axis=0);groups.append(('force',ng*(24-nj)/ng.sum()))
        else:groups=[('force',allocation(W))]
        for kind,q in groups:
            for pp,qq in zip(grid,q):
                if qq>1.e-3:
                    rows.append(dict(sigma=sig,M=nj,mode=kind,p=pp,continuous_count=qq,relaxed_mesh=r*U,lower=lb*U))
    put('relaxation',rows)
    return {(r['sigma'],r['M']):r['lower']/U for r in rows}
def solve_all():
    lows=propose()
    schemes=[]; cert=[]
    def opt(count,sig=S,jcount=None):
        n=np.array([count,24-count])
        res=minimize_scalar(lambda x:fit([x,22],n,jcount,sigma=sig,K=76)[2],bounds=(2.,9.),method='bounded',options={'xatol':.00003})
        return round(res.x,3)
    for count in [20,18]:
        p=opt(count)
        plan=make('joint'+str(count),[p,P],[count,24-count],K=148)
        lb,sl,sh=partition_bound(plan['Y'],count)
        cert.append(dict(low_count=count,p=p,low_sensitivity=sl,high_sensitivity=sh,
                   class_lower=U*lb,upper=U*plan['risk'],relative_gap=plan['risk']/lb-1))
        schemes.append(plan)
    put('certificates',cert)
    global_lb=min(r['class_lower']/U for r in cert)
    lows[S,24]=max(lows[S,24],global_lb)
    # two supplementary allocations with limited or no flux
    schemes.extend([make('baseline',vel,[2]*12),make('high',[22],[24]),
        make('limited8',[4.25,5.05,22],[14,6,4],[0,6,2]),
        make('forceonly',[opt(20,jcount=[0,0]),22],[20,4],[0,0])])
    # Enumerate all co-located subsets of four original opposite-speed pairs.
    from itertools import combinations
    def subset(ids):
        nj=np.zeros(12,int);nj[list(ids)]=2
        return nj
    n0=np.full(12,2)
    best=min(combinations(range(12),4),key=lambda i:fit(vel,n0,subset(i),K=32)[2])
    schemes.append(make('baseline8',vel,n0,subset(best)))
    for sig,count in [(.001,18),(.01,18),(.02,16)]:
        schemes.append(make('baseline',vel,[2]*12,sig=sig))
        if sig==.001: plan=make('tuned',[3.5,14.6,22],[18,2,4],sig=sig)
        else: plan=make('tuned',[opt(count,sig),P],[count,24-count],sig=sig)
        schemes.append(plan)
    desc=[];weights=[];dual=[]
    for a0 in schemes:
        m=len(a0['p']); sig=a0['sig']; M=sum(a0['nj']); l=lows[sig,M]
        info=dict(name=a0['name'],sigma=sig)
        print(a0['name'],sig,a0['p'].tolist(),a0['nj'].tolist(),a0['bound'].round(5),round(a0['risk'],6),round(l,6),flush=True)
        desc.append(dict(**info,flux=M,upper_joint=U*a0['risk'],upper_beta=U*a0['bound'][0],upper_b0=U*a0['bound'][1],
               sd_beta=U*a0['std'][0],sd_b0=U*a0['std'][1],bias_beta=U*a0['bias'][0],bias_b0=U*a0['bias'][1],
               fixed_lower=U*a0['fixed'],global_lower=U*l,ratio_to_lb=a0['risk']/l))
        for i,(p,n,nj) in enumerate(zip(a0['p'],a0['n'],a0['nj'])):
            W=a0['W']
            weights.append(dict(**info,p=p,nF=n,nJ=nj,betaF=W[0,i],betaJ=W[0,i+m],b0F=W[1,i],b0J=W[1,i+m],
                intercept_beta=a0['offset'][0],intercept_b0=a0['offset'][1]))
        if a0['name'].startswith('joint'):
            for idx,col in enumerate(a0['Y'].T):
                dual.append(dict(**info,index=idx,y1=col[0],y2=col[1]))
    put('designs',desc);put('weights',weights);put('dual',dual)
    return schemes
if __name__=='__main__':
    solve_all()
