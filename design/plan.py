"""Generate a paired, integer design and a continuous-design lower bound."""
from design import *
import argparse
def round_pairs(mass,budget):
    if budget==0:return np.zeros_like(mass,dtype=int)
    raw=mass/mass.sum()*(budget//2)
    out=np.floor(raw).astype(int)
    missing=budget//2-out.sum()
    out[np.argsort(-(raw-out))[:missing]]+=1
    return 2*out

def plan(N=24,M=24,sigma=.005):
    if N<=0 or N%2 or M%2 or M<0 or M>N or not np.isfinite(sigma) or sigma<=0:
        raise ValueError('Use even counts, N>0, 0<=M<=N, and a positive finite sigma.')
    grid=np.r_[np.arange(.5,22,.15),22.]
    ans=fit(grid,nj=M,sigma=sigma,K=56,N=N,model='limited' if M<N else 'paired')
    W,Y,_=ans[:3]
    hb,hf,_=supcert(Y,left=0)
    lb=checkbound(Y,M*hb**2+(N-M)*hf**2,sigma)
    dual=allocation(W,M)
    single=norm(ans[3],axis=0) if 0<M<N else allocation(W,N-M)
    nj=round_pairs(dual,M)
    nf=nj+round_pairs(single,N-M)
    mask=nf>0
    p,n,m=grid[mask].copy(),nf[mask],nj[mask]
    # Coordinate updates, followed by one pair exchange at each active support.
    def risk(p,n,m):
        mask=n>0
        return fit(p[mask],n[mask],m[mask],sigma=sigma,K=48)[2]
    for iteration in range(2):
        for i in range(len(p)):
            def loss(v):
                t=p.copy()
                t[i]=v
                return risk(t,n,m)
            a1=max(.5,p[i]-1.8);b1=min(22.,p[i]+1.8)
            v=minimize_scalar(loss,bounds=(a1,b1),method='bounded',options={'xatol':.0003})
            p[i]=min([v.x,p[i],a1,b1],key=loss)
        best=(risk(p,n,m),n,m)
        for i0 in range(len(p)):
            for i1 in range(len(p)):
                if i0==i1:continue
                for sync in (True,False):
                    if (m[i0] if sync else n[i0]-m[i0])<2:continue
                    u=np.zeros_like(n);u[i0]-=2;u[i1]+=2
                    q=n+u;t=m+u if sync else m
                    value=risk(p,q,t)
                    if value < best[0]-1e-8:best=value,q,t
        _,n,m=best
        mask=n>0;p,n,m=p[mask],n[mask],m[mask]
    # Aggregate support points before computing final weights.
    ps,idx=np.unique(p.round(3),return_inverse=True)
    nf=np.bincount(idx,n).astype(int);nj=np.bincount(idx,m).astype(int)
    assert nf.sum()==N and nj.sum()==M and np.all(nj<=nf)
    W,_,_=fit(ps,nf,nj,sigma=sigma,K=104)
    rm,offset,*_=upper(ps,nf,W,sigma,nj,4096)
    assert norm(rm)+1e-8>=lb
    print('p, nF, nJ (split each count equally between signs)')
    data=[]
    for i,(v,k,l) in enumerate(zip(ps,nf,nj)):
        print(v,k,l)
        data.append(dict(name='custom',sigma=sigma,p=v,nF=k,nJ=l,betaF=W[0,i],betaJ=W[0,i+len(ps)],
          b0F=W[1,i],b0J=W[1,i+len(ps)],intercept_beta=offset[0],intercept_b0=offset[1]))
    put('custom',data)
    print('row upper bounds:',rm*U,'joint upper:',norm(rm)*U)
    print('robust lower:',lb*U,'upper/lower:',norm(rm)/lb)
    return data
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runs',type=int,default=24)
    parser.add_argument('--flux',type=int)
    parser.add_argument('--sigma',type=float,default=.005)
    args=parser.parse_args()
    plan(args.runs,args.runs if args.flux is None else args.flux,args.sigma)
