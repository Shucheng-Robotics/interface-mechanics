"""Independent minimax lower bounds for the true slope class and a small comparison family."""
from design import *
def t(p,r):
    p=np.asarray(p,np.longdouble)
    R=np.cosh((.375-r)*p)/(2*np.cosh(p/8)*np.cosh(p/4))
    return np.asarray(2*d*a*(2*R-1)/p**2,float)
def t0(r):
    return 4*d*a*((.5-r)**3-(.25-r)**3-1/16)/3
def affine(r,q,baseline=False):
    def features(p):
        p=np.asarray(p)
        v=np.c_[np.full(len(p),.003),sqrt(q)*t(p,r),sqrt(1-q)*t(p,0.)]
        F=p[:,None]*v/sf
        J=-p[:,None]**2*v/(2*d*sj);J[:,0]=0
        return np.stack([F,J],axis=1)
    H=np.array([[.003,0,0],[0,sqrt(q)*t0(r),sqrt(1-q)*t0(0)]])
    p=vel if baseline else np.array([5.439546,22.])
    n=np.full(len(p),2.) if baseline else 24*np.array([.79992609,.20007391])
    D=features(p)
    M=np.eye(3)+np.einsum('ijk,ijl,i->kl',D,D,n)/S**2
    Y=np.linalg.solve(M,H.T)
    if baseline:
        val=sqrt(np.trace(H@Y))
        return dict(scope='old_affine',r=r,q=q,lower=val)
    h=.001
    grid=np.linspace(h,P,round(P/h))
    # include the zero observation implicitly
    z=norm(features(grid)@Y,axis=(1,2)).max()
    dd=(d*a/6)*np.hypot(6/(w*sf),2/(2*d*sj))*norm(Y[1:])
    den=sqrt(norm(Y)**2+24*(z+h*h*dd/8)**2/S**2)
    return dict(scope='any_affine',r=r,q=q,lower=np.trace(H@Y)/den)
def sine():
    T=P**2/(P**2+w**2)
    R=1-T
    gamma=d/pi
    alpha=(sf/(sj*(gamma+a/w)))**2
    b=R+alpha*T
    c=R*(1+b*b);e=(1+R**2)*(1-alpha);d0=(1-R**2)*b-2*R
    assert 2*sqrt(c*e)+d0-e>.018
    def risk(p):
        t=p**2/(w*w+p*p)
        H=np.array([[np.sum(t/(1-t)),np.sum(t)],[np.sum(t),np.sum(t+(alpha-1)*t**2)]])
        return S*sf/w*sqrt(np.trace(np.linalg.inv(H)))
    return [dict(scheme='all_high',local_cr=risk(np.full(24,P))),dict(scheme='baseline',local_cr=risk(np.repeat(vel,2)))]
if __name__=='__main__':
    rows=[affine(.03965,.9405,True),affine(.05276739,.72247099)]
    put('affine',rows)
    put('sine',sine())
    print(rows,sine())
