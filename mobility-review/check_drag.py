"""Dimensionless *inner* transport checks. Python 3.12, NumPy, SciPy, Matplotlib.
No empirical data and no time-dependent phase field solver. Positive and negative speeds.
Run: python check_drag.py. Files are written alongside this script.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_bvp, simpson
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

OUT=Path(__file__).resolve().parent
pi=np.pi
BETA=1/6
profiles={
    'one':lambda s: 1+np.sin(pi*s)**2,
    'two':lambda s: 1+np.sin(2*pi*s)**2,
    'left':lambda s: 1+np.sin(pi*s)**2*(1+.8*np.sin(2*pi*s)),
    'right':lambda s: 1+np.sin(pi*s)**2*(1-.8*np.sin(2*pi*s)),
    'ramp':lambda s: 1+s,
}

def theory(name,p):
    k=2*pi
    q=np.asarray(p,dtype=float)
    if name in ('one','two'):
        n=1 if name=='one' else 2
        return 1/8/(1+(q/(n*k))**2)
    if name in ('left','right'):
        return .205/(1+(q/k)**2)+.02/(1+(q/(2*k))**2)
    # Sum over modes for g=1+s, including the removable singularity at zero.
    w=np.where(abs(q)<1.e-3,1.,q)
    return np.where(abs(q)<1.e-3,1/12-q*q/720+q**4/30240,
                    .5/(w*np.tanh(w/2))-1/w**2)

def solve(name,p):
    # Unknown u=mu/a and q=J for a=R0=1. No Fourier expansion enters this BVP.
    g=profiles[name]
    def rhs(x,y,q):
        return np.array([-q[0]-p*(g(x)+y[0])])
    def ends(y0,y1,q):
        return np.array([y0[0],y1[0]])
    mesh=np.linspace(0,1,101)
    z=solve_bvp(rhs,ends,mesh,np.zeros((1,len(mesh))),p=[-1.5*p],
                tol=2e-9,bc_tol=1e-11,max_nodes=30000)
    if not z.success:
        raise RuntimeError((name,p,z.message))
    x=np.linspace(0,1,4097)
    u=z.sol(x)[0]
    c=g(x)+u
    mean=simpson(c,x=x)
    drag=simpson((c-mean)**2,x=x)
    # Drag by projection and by dissipation should agree.
    Fd=-simpson(c*z.sol(x,1)[0],x=x)
    J=z.p[0]
    weighted=simpson(np.exp(p*x)*g(x),x=x)/simpson(np.exp(p*x),x=x)
    residuals=[abs(drag-float(theory(name,p))),abs(J+p*weighted),
               abs(Fd-p*drag),abs(J+p*mean),max(abs(u[0]),abs(u[-1]))]
    return [name,p,p/(2*pi),J,mean,drag,BETA+drag,Fd,*residuals]

def checks():
    data=[]
    for name in profiles:
        for p in [0.,.05,.5,2.,pi,2*pi,3*pi,4*pi,6*pi,10*pi]:
            for v in ([p,-p] if p else [0.]):
                data.append(solve(name,v))
    with (OUT/'bvp-results.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('profile p p_over_2pi J Cstar b_diff B_total force_diff err_spectrum err_flux err_projection err_mass err_ends'.split())
        w.writerows(data)
    errors=np.max(np.array([d[-5:] for d in data]),axis=0)
    print(len(data),'BVPs. Maximum errors:',errors)
    assert np.max(errors)<2e-7
    def at(name,speed): return next(d for d in data if d[0]==name and d[1]==speed)
    for name in profiles:
        print('p=2pi',at(name,2*pi)[:8])
    assert abs(at('one',0.)[5]-at('two',0.)[5])<1e-10
    assert abs(at('two',2*pi)[5]/at('one',2*pi)[5]-1.6)<1e-8
    for d in data:
        if d[0]=='left':
            r=at('right',d[1])
            assert abs(r[5]-d[5])<1e-8
            assert abs(r[3]+at('left',-d[1])[3])<1e-8
    # Same full endpoint flux matrix, different splits between beta and variance.
    # Earlier sharp-limit example: r dz = 6u(1-u)du, g=1+u.
    u=np.linspace(0.,1.,4097)
    for b,g in [(1/6,1+u),(13/60,1.5+0*u)]:
        r=6*u*(1-u)
        R=[simpson(r*g**i,x=u) for i in range(3)]
        A=np.array([[R[0],R[1]],[R[1],b+R[2]]])
        assert np.allclose(A,[[1,1.5],[1.5,37/15]],rtol=0,atol=2e-12)
    # Same endpoints as well: linear vs cubic concentration with a uniform measure.
    for b,g in [(1/6,1+u),(9/70,1+3*u**2-2*u**3)]:
        R=[simpson(g**i,x=u) for i in range(3)]
        assert np.allclose([R[0],R[1],R[2]+b],[1,1.5,2.5],rtol=0,atol=2e-12)
    # Stress scan with fixed r, beta and profile. Distinct positive swelling coefficients,
    # alpha_1=1, alpha_2=1+0.5 cos(2 pi s); both averages equal 1.
    for eps in [0.,.5]:
        alpha=1+eps*np.cos(2*pi*u)
        B=[]
        for T in [-.2,0.,.2]:
            geq=1+u+T*alpha
            cm=simpson(geq,x=u)
            assert abs(cm-(1.5+T))<1e-11
            B.append(BETA+simpson((geq-cm)**2,x=u))
        assert abs((B[0]-2*B[1]+B[2])/.04-eps**2)<1e-10
    print('PASS: equal linear matrices, finite-speed split and mirror degeneracy')
    return data

def chart(data):
    def cjk():
        fonts={f.name for f in font_manager.fontManager.ttflist}
        return next((x for x in ('Microsoft YaHei','Noto Sans CJK SC','SimHei','SimSun') if x in fonts),None)
    cn=cjk()
    def tx(a,b): return a if cn else b
    plt.rcParams.update({'font.family':[cn,'DejaVu Sans'] if cn else ['DejaVu Sans'],
                         'font.size':11,'svg.hashsalt':'drag-check','axes.unicode_minus':False})
    fig,axes=plt.subplots(1,3,figsize=(13,4.12),layout='constrained')
    colors=['#00766e','#bd4d24']
    x=np.linspace(0,1,501)
    t=np.linspace(0,4,501)
    for i,name in enumerate(['one','two']):
        lab=tx(['单峰','双峰'][i],['One peak','Two peaks'][i])
        axes[0].plot(x,profiles[name](x),lw=2.6,color=colors[i],label=lab)
        b=theory(name,2*pi*t)
        axes[1].plot(t,b,color=colors[i],lw=2.6)
        axes[2].plot(t,2*pi*t*b,color=colors[i],lw=2.6)
        pts=np.array([[r[2],r[5],r[7]] for r in data if r[0]==name and 0<=r[2]<=4])
        for j in (1,2):
            axes[j].plot(pts[:,0],pts[:,j],'o',markeredgewidth=1.6,color=colors[i],
                         markerfacecolor='white',markersize=5,zorder=3)
        axes[1].annotate(['0.0625','0.1000'][i],(1.,theory(name,2*pi)),(5,7),
                         textcoords='offset points',fontsize=10,color=colors[i])
    names=[tx('相同的低速系数','Equal linear coefficients'),
           tx('有限速度下阻力不同','Drag coefficients diverge'),
           tx('拖曳力的峰值位置不同','Different peak speeds')]
    for i,ax in enumerate(axes):
        ax.set_title(names[i],loc='left',fontweight='bold',pad=18,fontsize=13,color='#17334b')
        ax.spines[['top','right','left']].set_visible(False)
        ax.grid(axis='y',color='#dde5e8')
        ax.set_axisbelow(True)
        ax.set_xlim(0,1 if i==0 else 4)
        if i==1: ax.set_ylim(0,.138)
        if i==2: ax.set_ylim(0,.86)
        ax.set_xlabel(tx('累计阻力坐标  $s$','Resistance coordinate $s$') if not i else
                      tx('无量纲速度  $p/(2\\pi)$','Scaled speed $p/(2\\pi)$'),color='#17334b')
        ax.set_ylabel(['$g(s)$','$b_{\\mathrm{diff}}$','$V b_{\\mathrm{diff}}$'][i])
    axes[0].legend(frameon=False,loc='upper center',ncol=2,bbox_to_anchor=(.5,1.024),fontsize=9)
    axes[0].set_ylim(.94,2.22)
    axes[1].axvline(1,color='#95a2ad',lw=.9,ls=':',zorder=0)
    fig.savefig(OUT/'drag-spectrum.svg',metadata={'Date':None})
    fig.savefig(OUT/'drag-spectrum.png',dpi=120)
    plt.close(fig)
if __name__=='__main__': chart(checks())
