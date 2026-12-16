"""Stability moduli for a moving layer. Run python check.py, then python plot.py."""
from pathlib import Path
import csv
from math import erf, sqrt
import numpy as np
import mpmath as mp
from numpy.polynomial.legendre import leggauss

BASE = Path(__file__).resolve().parent
mp.mp.dps = 100
P = 22
SF, SJ = mp.mpf('.18'), 8
freq = lambda k: 2*mp.pi*k
squares = lambda ks: [freq(k)**2 for k in ks]
M = mp.mpf
prod, add = mp.fprod, mp.fsum
kappa = M('.00003')
vels = np.array([.5,1,2,3,4,6,8,10,13,16,19,22])
def output(name, rows):
    with (BASE / (name+'.csv')).open('w', encoding='utf-8', newline='') as f:
        wr=csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        for r in rows:
            wr.writerow({k: mp.nstr(x,15) if isinstance(x,mp.mpf) else x for k,x in r.items()})
def check(a,b):
    # Agree to at least 20 significant digits, even for the cancelled data.
    assert abs(a-b) < M('1e-20')*max(abs(a),abs(b),mp.eps),(a,b)
def split(n,verify=False):
    # lambda by exact integer products. Values of x_j differ by a common factor from k_j^-2.
    L=4*n*n
    ks=[L//j for j in range(1,n+1)]+[2*L,3*L]
    d=squares(ks)
    A=kappa/n**2
    q=M(P)**2
    E=prod(q/(q+z) for z in d)
    # Both pE and E/p increase on [0,P] for the selected n.
    assert 2*add(z/(q+z) for z in d)>1
    gap=max(2*A*A*P*E/SF,2*A*freq(L)**2*E/P/SJ)
    if not verify: return gap
    lam=[M((k*k)**(len(ks)-1))/prod_int(k*k-i*i for i in ks if k!=i) for k in ks]
    r=[(M(L)/k)**2 for k in ks]
    u=[A*li*ri for li,ri in zip(lam,r)]
    v=[A/ri for ri in r]
    slope=freq(1)*sum(v)+add(freq(k)*(abs(a)+abs(b)) for k,a,b in zip(ks,u,v))
    assert slope <= M('.05') and abs(sum(u))<mp.eps**M('.6')
    for p in [M('0.5'),M('11'),M(P)]:
        t=p*p
        e=prod(t/(t+z) for z in d)
        # Direct Fourier sums for g+ and g-, minus their common baseline.
        yp,ym=[add((b+sign*a)*t/(t+z) for a,b,z in zip(u,v,d)) for sign in (1,-1)]
        bp,bm=[-sign*A*A+add((b+sign*a)**2*z/(t+z)/2 for a,b,z in zip(u,v,d)) for sign in (1,-1)]
        check(yp-ym,-2*A*freq(L)**2*e/t)
        check(bp-bm,-2*A*A*e)
    check(2*add(a*b for a,b in zip(u,v)),2*A*A)
    return dict(n=n,gap=gap,delta_beta=2*A*A,delta_b0=2*A*A,scaled=n**4*2*A*A,slope_budget=slope)
def prod_int(a):
    import math
    return math.prod(a)

def total(n,epsilon,verify=False):
    # Normalize the null direction u before choosing the force polynomial.
    ks=list(range(n+1,3*n+1))
    d=squares(ks)
    c=[M((k*k)**(2*n-2))/prod_int(i*i-k*k for i in ks if k!=i)/freq(1)**2 for k in ks]
    rho=M('.01')/add(freq(k)*abs(ci) for k,ci in zip(ks,c))
    q=M(P)**2
    assert 4*n-1 > 2*add(q/(q+z) for z in d)
    jgap=2*rho*P*q**(2*n-1)/prod(q+z for z in d)/SJ
    if not verify: return jgap
    u=[rho*a for a in c]
    assert abs(add(u))<mp.eps**M('.6')
    delta=SF*epsilon
    # T_(2n-1)(i t)/i=(-1)^(n-1) sinh((2n-1) asinh(t)).
    b=[delta*(-1)**(n-1)*mp.sinh((2*n-1)*mp.asinh(mp.sqrt(z)/P))/mp.sqrt(z)/
       prod(1-z/t for t in d if z!=t) for z in d]
    v=[bi/(2*ui) for bi,ui in zip(b,u)]
    slope=M('.01')+add(freq(k)*abs(a) for k,a in zip(ks,v))+freq(1)*abs(add(v))
    assert slope <= M('.05') and jgap<=epsilon
    for p in [M('.5'),M('11'),M(P)]:
        t=p*p
        check(2*add(a*t/(t+z) for a,z in zip(u,d)),2*rho*t**(2*n-1)/prod(t+z for z in d))
        check(2*p*add(a*y*z/(t+z) for a,y,z in zip(u,v,d)),delta*mp.chebyt(2*n-1,p/P)/prod(1+t/z for z in d))
    answer=delta*(2*n-1)/P
    check(abs(2*add(a*y for a,y in zip(u,v))),answer)
    return dict(n=n,epsilon=epsilon,J_gap_scaled=jgap,delta_B0=answer,amplification=answer/epsilon,slope_budget=slope)
def profile(n,verify=False):
    # n even. Kill moments 0..n-5. Taylor remainder around 1/2; Z(p) >= exp(p/2).
    a=M(P)/2
    upper=M('.1')*P/SJ/(2*(n+3))*mp.exp(a)*a**(n-4)/mp.factorial(n-4)
    if not verify: return upper
    def I(k): return mp.besseli(k,a)
    moment=mp.pi/(32*(n+3))*(3*I(n)-2*(I(n-2)+I(n+2))+(I(n-4)+I(n+4))/2)
    gap=M('.1')*P/SJ*abs(moment)*a/mp.sinh(a)
    t,weights=leggauss(n+6)
    norm=.1*np.sqrt(np.sum(weights*(1-t*t)**3*np.cos(n*np.arccos(t))**2)/2)/(2*(n+3))
    assert gap<=upper
    if n<=60:
        val=mp.quad(lambda x: mp.exp(a*mp.cos(x))*mp.sin(x)**4*mp.cos(n*x),[i*mp.pi/10 for i in range(11)])/(4*(n+3))
        check(val,moment)
    return dict(n=n,gap_bound=upper,J_at_P_scaled=gap,delta_g=norm,scaled=norm*n)

def discrete():
    d=[M(k*k) for k in range(1,15)]
    xs=[(M(float(p))/freq(1))**2 for p in vels]
    r=[prod(-z-x for x in xs)/prod(y-z for y in d if z!=y) for z in d]
    c=256
    m=add(z+c/z for z in d)/14
    f=[z+c/z-m for z in d]
    scale=lambda v:M('.025')/add(freq(i+1)*abs(a) for i,a in enumerate(v))
    al,et=scale(r),scale(f)
    assert abs(sum(r))<M('1e-80') and abs(sum(f))<M('1e-80')
    dbeta=2*al*et
    db=2*al*et*add(a*b for a,b in zip(f,r))
    dg=al*mp.sqrt(2*add(a*a for a in r))
    def H(x): return prod(x-i for i in xs)/prod(x+z for z in d)
    check(dbeta+db,dbeta*c*H(0))
    for x in xs+[M('.4'),M('8')]:
        y=add(x*a/(x+z) for a,z in zip(r,d))
        b=1+add(z*a*b/(x+z) for a,b,z in zip(f,r,d))
        assert abs(y-x*H(x))<M('1e-80') and abs(b-(x*x+m*x+c)*H(x))<M('1e-80')
    h=[v/add(map(abs,r)) for v in r]
    bh=lambda x:M('.15')**2/2*add(a*a*z/(x+z) for a,z in zip(h,d))
    bf=bh(xs[-1])
    df=max(float(p)*abs(bh(x)-bf) for p,x in zip(vels,xs))
    assert df/(2*SF)<M('.005')
    return [dict(model='slope_bound',alpha=al,eta=et,delta_B0=dbeta+db,delta_beta=dbeta,delta_b0=db,delta_g=dg,max_F=0,max_J=0),
            dict(model='multi_peak',alpha='',eta='',delta_B0=bh(0)-bf,delta_beta=-bf,delta_b0=bh(0),delta_g=mp.sqrt(bh(0)),max_F=df,max_J=0)]


def finite_noise():
    # Gaussian as in the preceding study. Likelihood ratio in whitened coordinates.
    p=np.r_[-vels,vels]
    w=2*np.pi
    amp=.002
    r=w*w/(p*p+w*w)
    db=-2*.1*amp/np.pi
    dbe=-db*np.dot(p*p,r)/np.dot(p,p)
    df=p*(dbe+db*r)
    dj=2*amp*p*p*w/(p*p+w*w)
    assert w*amp<.05
    out=[]
    rng=np.random.default_rng(20261216)
    for sigma in [.001,.005,.01,.02]:
        direction=np.r_[df/.18,dj/8]
        D=np.linalg.norm(direction)/sigma
        err=(1-erf(D/(2*sqrt(2))))/2
        count=0
        for i in range(20):
            signs=rng.choice([-1,1],size=5000)
            data=rng.standard_normal((len(signs),len(direction))) * sigma + signs[:,None]*direction/2
            count+=int(np.sum((data@direction)*signs<0))
        assert abs(count/1e5-err)<6*sqrt(err*(1-err)/1e5)+1e-5
        out.append(dict(sigma=sigma,D=D,oracle_error=err,simulated=count/1e5,
                   max_scaled_half_gap=np.max(abs(direction))/2,delta_B0=db+dbe,
                   delta_beta=dbe,delta_b0=db,delta_g=amp*sqrt(2)))
    return out

def filter_test():
    out=[]
    for m in [1,2,3,4,6,8,12,16,24,32]:
        qs=[M(P)**2/4*(1+M(3)*i/(2*m-1)) for i in range(2*m)]
        d=squares(range(1,m+1))
        D=1/freq(m+1)**2
        def Q(x):
            if x==0:return M(1)
            return prod(1-x*t for t in d)*(1-mp.chebyt(m,1-2*x/D))/(2*m*m*x/D)
        weights=[Q(-1/q)/prod(1-t/q for t in qs if q!=t) for q in qs]
        check(add(weights),M(1))
        vals=[]
        for k in range(1,5*m*m+6):
            x=1/freq(k)**2
            h=Q(x)/prod(1+t*x for t in qs)
            if k in (1,m,m+1,2*m*m):
                assert abs(add(w/(1+t*x) for w,t in zip(weights,qs))-h)<M('1e-45')
            vals.append(x*abs(h))
        assert max(vals)<=D/m**2*(1+M('1e-25'))
        amp=add(abs(a) for a in weights)
        out.append(dict(m=m,bias_bound=D/m**2,sampled_max=max(vals),noise_gain=amp))
    return out

def main():
    mp.mp.dps=125
    profile(32,True)
    for name,rows in [('fixed',discrete()),('gaussian',finite_noise())]:
        output(name,rows)
    ts,ss,gs,tab=[],[],[],[]
    nt,ns,ng=8,3,6
    for exponent in [40,60,80,100,150,200,300,400]:
        mp.mp.dps=2*exponent+150
        eps=M(10)**-exponent
        while total(nt,eps)>eps: nt+=1
        while split(ns)>eps: ns+=1
        while profile(ng)>eps: ng+=2
        t=total(nt,eps,True)
        s=split(ns,True)
        g=profile(ng,True)
        ts.append(t);ss.append(s);gs.append(g)
        K=mp.log(1/eps)/mp.log(mp.log(1/eps))
        tab.append(dict(exponent=exponent,K=K,nt=nt,ns=ns,ng=ng,
           gap_B0=t['delta_B0'],gap_beta=s['delta_beta'],gap_b0=s['delta_b0'],gap_g=g['delta_g'],
           B0_ratio=t['delta_B0']/eps/K,split_ratio=s['delta_beta']*K**4,g_ratio=K*g['delta_g']))
        print('OK',exponent,nt,ns,ng,flush=True)
    for name,rows in [('total',ts),('split',ss),('profile',gs),('matched',tab),('filter',filter_test())]:
        output(name,rows)


def finite_bounds():
    # Same bounded, deterministic 0.5% noise for all four targets.
    p=np.r_[-vels,vels]
    w=2*np.pi
    A=.0068
    d_b=-2*.1*A/np.pi
    r=w**2/(p*p+w*w)
    d_beta=-d_b*np.dot(p*p,r)/np.dot(p,p)
    dF=p*(d_beta+d_b*r)
    dJ=2*A*p*p*w/(p*p+w*w)
    eta=.005
    radius=max(np.max(abs(dF))/.18,np.max(abs(dJ))/8)/2
    assert w*A<=.05 and radius<=eta
    lo=np.array([abs(d_beta+d_b), d_beta,-d_b,np.sqrt(2)*A])/2
    uB=.18*eta/3+.15**2/24*9/(w*w+9)
    us=.18*eta/P+.2*8*eta/P**2+.05**2/2/(P**2+w**2)
    hi=[uB,us,uB+us,.05/w]
    assert np.all(hi>=lo)
    output('brackets',[dict(target=k,eta=eta,midpoint_radius=radius,lower=l,upper=u,factor=u/l)
        for k,l,u in zip(['B0','beta','b0','g'],lo,hi)])

def risk():
    with (BASE/'gaussian.csv').open() as f:
        r=list(csv.DictReader(f))[1]
    sigma=float(r['sigma'])
    err=float(r['oracle_error'])
    lower=np.abs([float(r['delta_'+x]) for x in ['B0','beta','b0','g']])*np.sqrt(2*err)/2
    w=2*np.pi
    stdB=.18*sigma/(3*np.sqrt(2))
    stds=np.hypot(.18*sigma/P,.2*8*sigma/P**2)/np.sqrt(2)
    biasB=.15**2/24*9/(w*w+9)
    biass=.05**2/2/(P**2+w**2)
    upper=[np.hypot(stdB,biasB),np.hypot(stds,biass),
           np.sqrt(stdB**2+stds**2+(biasB+biass)**2),.05/w]
    output('rms',[dict(target=k,sigma=sigma,lower=l,upper=u) for k,l,u in
        zip(['B0','beta','b0','g'],lower,upper)])

if __name__=='__main__':
    main()
    finite_bounds()
    risk()
