"""Numerical tests of the formal matching formulas. Python 3, NumPy, SciPy.
No fit, experiment or time-dependent PDE solver is used here.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import expit

OUT = Path(__file__).resolve().parent


def integrate(fn, bound=45.0):
    return quad(fn, -bound, bound, epsabs=2e-13, epsrel=2e-13, points=[0])[0]


def verify(label, observed, expected, tol=1e-10):
    if not np.allclose(observed, expected, rtol=0, atol=tol):
        raise AssertionError((label, observed, expected))
    print(f"PASS  {label}   {observed:.11g}   abs.err {abs(observed-expected):.2e}")


def profile(z, lam):
    y = z / np.sqrt(lam)
    return expit(y), expit(y) * expit(-y) / np.sqrt(lam)


def isotropic_tube():
    R = 2.0
    lam = b = 1.0
    gamma = np.sqrt(lam)/6
    beta = b/(6*np.sqrt(lam))
    energy = lambda z: lam*profile(z,lam)[1]**2
    verify("planar surface energy", integrate(energy), gamma)
    verify("kinetic coefficient", integrate(lambda z:b*profile(z,lam)[1]**2), beta)
    verify("sphere signed speed", -2*gamma/(beta*R), -1)
    rows=[]
    for delta in [0.01,0.005,0.0025,0.00125,0.000625]:
        # Outward sphere, H=-1/R, matching tube |d|<sqrt(delta).
        L=1/np.sqrt(delta)
        actual=integrate(lambda z: energy(z)*(1+delta*z/R)**2,L)
        err=abs(actual-gamma)
        order=np.log2(rows[-1][2]/err) if rows else None
        rows.append([delta,actual,err,order])
    with (OUT/"surface-energy.csv").open("w",encoding="utf-8",newline="") as fp:
        out=csv.writer(fp,lineterminator="\n")
        out.writerow(["delta","tube_energy","abs_error","observed_order"])
        out.writerows(rows)
    for row in rows:
        print("tube",*row)
    verify("geometric quadrature order",rows[-1][3],2,2e-6)
    verify("midpoint 2 eps f_ex(0) at lambda=1",2*energy(0),1/8)
    short=integrate(energy,1)
    print("finite interval |z|<1 truncates the tails:",short)


def anisotropic_test():
    # Independent ways of computing the projected forcing on a sphere.
    # A(q)=q.B.q/2. c is computed by integration of the singular stress.
    B=np.diag([1.,2.,4.])
    R=2.0
    unit=lambda x: x/np.linalg.norm(x)
    n=unit(np.array([1.,2.,2.]))
    t1=unit(np.cross(n,[0.,0.,1.]))
    t2=np.cross(n,t1)
    lam=n@B@n
    gamma=integrate(lambda z:lam*profile(z,lam)[1]**2,80)
    beta=integrate(lambda z:profile(z,lam)[1]**2,80)
    def c(r):
        m=unit(r)
        a=m@B@m
        return -integrate(lambda z:profile(z,a)[1]**2,80)*(B@m-a*m)
    step=1e-5
    divc=sum(t@(c(R*n+step*t)-c(R*n-step*t))/(2*step) for t in (t1,t2))
    force=-2*gamma/R+divc
    # Compare with minus the surface divergence of B n/(6 sqrt(lambda)).
    ref=-(np.trace(B)-np.dot(B@n,B@n)/lam)/(6*np.sqrt(lam)*R)
    verify("anisotropic gamma",gamma,5/18)
    verify("tangential shear",n@c(R*n),0)
    verify("anisotropic stiffness, finite difference",force,ref,1e-9)
    verify("anisotropic signed speed",force/beta,-1.88,1e-8)
    print("2 H gamma, div_s c, net:", -2*gamma/R,divc,force)


def elastic_jump():
    # Inner leading state: F=diag(1,1,T/k), f=k*(F:F)/2+a*(C-r)^2/2.
    T,a,mu=1.,2.,.5
    def state(eta):
        s=eta**2*(3-2*eta)
        k,r=1+s,1+.4*s
        F=np.diag([1.,1.,T/k])
        P=k*F
        C=r+mu/a
        f=k*np.sum(F**2)/2+a*(C-r)**2/2
        Cnn=f-mu*C-F[:,2]@P[:,2]
        feta=6*eta*(1-eta)*(np.sum(F**2)/2-.4*a*(C-r))
        return Cnn,feta
    jump=state(1)[0]-state(0)[0]
    value=integrate(lambda z:state(profile(z,1)[0])[1]*profile(z,1)[1])
    verify("finite-strain coherent jump",jump,1.05)
    verify("Fredholm projection versus jump",value,jump)



def transport_limit():
    # u = phi(z). With r(phi)=6 phi**2(1-phi)**2, r dz = dS(u).
    def S(u):
        return u*u*(3-2*u)
    def w(u):
        return 6*u*(1-u)
    def avg(fn, t=1.0):
        return quad(fn, 0, t, epsabs=2e-13, epsrel=2e-13)[0]
    def moments(C):
        return [avg(lambda u: w(u)*C(u)**k) for k in range(3)]
    beta = 1/6
    R0,R1,R2=moments(lambda u:1+u)
    verify("concentrated resistance",R0,1)
    verify("weighted concentration",R1/R0,1.5)
    verify("weighted variance contribution",R2-R1**2/R0,1/20)
    verify("linear total resistance",beta+R2-R1**2/R0,13/60)
    # Resolving the non-constant inner chemical potential.
    # f0=(C-1-eta)**2/2+Q*S(eta), endpoints mu=0.
    # Integrate dmu/du=-S'(u)*(J+V*(1+u+mu)); determine J by mu(1)=0.
    rows=[]
    for V in (1.,0.1,0.01,0.001):
        weight=lambda u:w(u)*np.exp(V*S(u))
        J=-V*avg(lambda u:weight(u)*(1+u))/avg(weight)
        mu=lambda u:-np.exp(-V*S(u))*avg(lambda t:weight(t)*(J+V*(1+t)),u)
        C=lambda u:1+u+mu(u)
        R0,R1,R2=moments(C)
        Q=beta*V+avg(mu)
        bdiff=R2-R1**2/R0
        diss=beta*V**2+avg(lambda u:w(u)*(J+V*C(u))**2)
        verify("end value mu(1)",mu(1.),0)
        verify("relative flux",J,-R1/R0*V)
        verify("projection vs resistance Q/V",Q/V,beta+bdiff)
        verify("total power",Q*V,diss)
        rows.append([V,J,mu(.5),Q,Q/V,abs(Q/V-13/60)])
    verify("low speed limit",rows[-1][4],13/60,1e-8)
    with (OUT/"transport-limit.csv").open("w",encoding="utf-8",newline="") as fp:
        out=csv.writer(fp,lineterminator="\n")
        out.writerow(["V","J","mu_at_phi_half","Q","Q_over_V","abs_error_linear_coefficient"])
        out.writerows(rows)


if __name__=="__main__":
    isotropic_tube()
    anisotropic_test()
    elastic_jump()
    transport_limit()
