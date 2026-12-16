"""Moving planar layer. Run with Python 3.10+, NumPy, SciPy and Matplotlib.
All results use prescribed synthetic inputs. No network or data download.
"""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "mathtext.fontset": "dejavusans",
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8,
    "svg.hashsalt": "moving-planar-layer-v1", "svg.fonttype": "path",
})
INK, GREEN, ORANGE, GRAY, PALE = "#17334A", "#007367", "#B44325", "#546D80", "#D9E4EB"


def shape(p, x):
    """Normalized concentration and derivative, valid for |p| <= 100."""
    if p == 0:
        return x, np.ones_like(x)
    return np.expm1(-p*x)/np.expm1(-p), -p*np.exp(-p*x)/np.expm1(-p)


def variance(p):
    """Var(shape) on 0..1. Use the Taylor series near zero."""
    if abs(p) < 0.08:
        return 1/12 + p*p*(-1/720 + p*p*(1/30240 - p*p/1209600))
    return (0.5/np.tanh(p/2) - 1/p)/p


def response(p):
    return p * variance(p)


def invert(f):
    """Normalized force-controlled speed, restricted to |Pe| <= 100."""
    if abs(f) > response(100.0):
        raise ValueError("Force outside the numerical bracket")
    return brentq(lambda p: response(p)-f, -100.0, 100.0, xtol=1e-13)


def state(x, p, h, a, D, cm, dc, rm, dr):
    """x=(zeta+epsilon)/h. Concentrations and linear target specified by
    their left endpoint and change. D is the mobility in j=-D mu'."""
    s, ds = shape(p, x)
    V = p*a*D/h
    c = cm+dc*s
    mu = a*(c-rm-dr*x)
    j = -a*D/h*(dc*ds-dr)
    return c, mu, j, j-V*c


def write_csv(name, header, data):
    with (OUT/name).open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        for row in data:
            w.writerow([f"{r:.15g}" if isinstance(r, (float, np.floating)) else r for r in row])


def setup(title, caption):
    fig, axs = plt.subplots(1, 2, figsize=(11.6, 4.85))
    fig.subplots_adjust(left=0.075, right=0.965, bottom=0.18, top=0.72, wspace=0.325)
    fig.text(0.031, 0.91, title, fontsize=17, color=INK, weight="bold")
    fig.text(0.032, 0.836, caption, fontsize=11, color=GRAY)
    for ax in axs:
        ax.set_axisbelow(True)
        ax.yaxis.grid(True, color=PALE, lw=0.75)
        ax.tick_params(colors=GRAY, length=3, labelsize=10, pad=5)
        for line in ax.spines.values():
            line.set_color("#A3B8C6")
    return fig, axs


def labels(ax, title, xlabel):
    ax.set_title(title, loc="left", pad=11, fontsize=12, color=INK, weight="bold")
    ax.set_xlabel(xlabel, color=INK, labelpad=9)


def save(fig, name):
    fig.savefig(OUT/name, format="svg", metadata={"Date": None, "Creator": "planar.py"})
    plt.close(fig)
    # Normalize SVG line endings and path continuations across platforms.
    svg = OUT / name
    lines = svg.read_text(encoding="utf-8").splitlines()
    svg.write_text("\n".join(x.rstrip() for x in lines) + "\n",
                   encoding="utf-8", newline="\n")


def case_a_fig(x, c, j, work, flux, total, diss):
    fig, (ax, bar) = setup(
        "Boundary-fed layer   /   Flux and power",
        "A     |     Dimensionless example     h = 0.2,   V = D = a = 1,   Pe = 0.2")
    labels(ax, "A1    Flux in two frames", "Position across the layer,  x")
    ax.fill_between(x, j, c, color="#E6F2EF")
    ax.plot(x, c, color=INK, lw=2.5)
    ax.plot(x, j, color=GREEN, lw=2.5)
    ax.set(xlim=(0, 1), ylim=(0.48, 2.52), yticks=np.arange(.5, 2.55, .5))
    ax.text(.06, 2.24, r"$CV$", color=INK, fontsize=12)
    ax.text(.06, .79, r"$j_n$", color=GREEN, fontsize=12)
    ax.annotate("", xy=(.64, 1+np.exp(-.028)), xytext=(.64, np.exp(-.028)),
                arrowprops={"arrowstyle": "<->", "color": INK})
    ax.text(.075, 1.48, r"$J=j_n-CV=-1$", color=INK, fontsize=12)
    labels(bar, "A2    Contributions to dissipation", "Power per unit area")
    values = [work, flux, total, diss]
    colors = [INK, ORANGE, GREEN, "#3F9288"]
    bar.barh([3,2,1,0], values, height=.51, color=colors)
    bar.yaxis.grid(False)
    bar.axvline(0, color="#8599A6", lw=.9)
    bar.set(xlim=(-.32, .55), ylim=(-.59, 3.6),
            xticks=[-.2,0,.2,.4], yticks=[])
    texts = [r"$V F_N$", r"$-[\mu]J$", "Sum", r"$\int j_n^2/D\,d\zeta$"]
    for i, (v, color, text) in enumerate(zip(values,colors,texts)):
        sign = np.sign(v)
        bar.text(v+sign*.015, 3-i, f"{v:+.4f}", ha="left" if v>0 else "right",
                 va="center", color=color, size=10, weight="bold")
        bar.text(-.025*sign, 3-i, text, ha="right" if v>0 else "left",
                 va="center", color=INK, size=11)
    bar.spines["left"].set_visible(False)
    save(fig, "boundary-power.svg")


def case_b_fig():
    fig, (ax, drag) = setup("Externally translated target   /   Force and speed",
        "B     |     Matched end potentials     \u03bc(0) = \u03bc(1) = 0     \u00b7     Constant mobility")
    labels(ax, "B1    Required force  /  (a \u0394\u00b2)", r"Signed speed,  $Pe=Vh/(aD)$")
    xs = np.linspace(-16,16,801)
    ax.plot(xs, [response(x) for x in xs], lw=2.8, color=GREEN, label="Exact")
    ax.plot(xs, xs/12, lw=1.7, ls="--", color=ORANGE, label="Linear")
    ax.axvline(0, color="#A3B8C6", lw=.8, zorder=0)
    ax.set(xlim=(-16,16), ylim=(-.55,.55), xticks=[-16,-8,0,8,16],
           yticks=[-.5,-.25,0,.25,.5])
    ax.legend(loc="upper left", frameon=False, fontsize=10)
    ax.scatter([10], [response(10)], color=INK, s=35, zorder=4)
    ax.annotate("10,  0.4000", xy=(10,response(10)), xytext=(6,.14),
                arrowprops={"arrowstyle":"-", "color": GRAY}, color=INK, fontsize=10)
    labels(drag, "B2    Effective drag  /  low-speed drag", r"Speed magnitude,  $|Pe|$")
    pos = np.linspace(0,16,401)
    drag.plot(pos, [12*variance(x) for x in pos], lw=2.8, color=GREEN)
    drag.set(xlim=(0,16), ylim=(0,1.055), xticks=[0,4,8,12,16],
             yticks=[0,.25,.5,.75,1])
    for p in (2,10):
        y = 12*variance(p)
        drag.plot([p,p],[0,y], ls=":", color=GRAY, lw=1.1)
        drag.scatter([p],[y],s=35,zorder=4,color=INK)
        drag.text(p+.56,y+.019,f"{y:.3f}", color=INK, size=10)
    save(fig, "force-speed.svg")


def profiles_fig(inputs):
    fig, (ax, potential) = setup(
        "Moving reference profile   /   Internal redistribution",
        "B     |     Dimensionless example     h = a = D = 1,   C(0) = 1,   C(1) = 2")
    labels(ax, "B1    Concentration", "Position across the layer,  x")
    labels(potential, "B2    Chemical potential", "Position across the layer,  x")
    xs = np.linspace(0,1,501)
    for p,color,style in [(0,GRAY,"--"),(-10,ORANGE,"-"),(2,INK,"-."),(10,GREEN,"-")]:
        c,mu,_,_ = state(xs,p,*inputs)
        ax.plot(xs,c,style,color=color,lw=2.1,label=f"Pe = {p}")
        potential.plot(xs,mu,style,color=color,lw=2.1)
        if p:
            i = np.argmax(np.abs(mu))
            potential.text(xs[i],mu[i]+np.sign(p)*.068,f"Pe = {p}",size=10,
                           color=color,ha="center",va="center",weight="bold")
    ax.legend(frameon=False,loc="upper left",ncol=2,fontsize=9, columnspacing=1.3)
    ax.set(xlim=(0,1),ylim=(.98,2.36),yticks=[1,1.25,1.5,1.75,2])
    potential.set(xlim=(0,1),ylim=(-.86,.86),yticks=[-.8,-.4,0,.4,.8])
    save(fig, "target-profiles.svg")


def main():
    # Independent integration of moments, endpoint terms and volume power.
    nodes,w = np.polynomial.legendre.leggauss(128)
    x,w = (nodes+1)/2, w/2
    checks, profiles, curves = [], [], []
    differences = []
    def check(case, p, name, value, target):
        err = abs(value-target)
        if not np.isfinite(err) or err>2e-10*(1+abs(target)):
            raise ArithmeticError((case,p,name,value,target,err))
        checks.append((case,p,name,value,target,err))
    a_inputs = (.2,1.,1.,1+np.exp(.1),-2*np.sinh(.1),0.,0.)
    b_inputs = (1.,1.,1.,1.,1.,1.,1.)
    cases = [("A",.2,a_inputs)]
    for p in (-16.,-4.,-2.,-1e-6,0.,1e-6,1.,2.,4.,8.,10.,16.):
        cases.extend([("B",p,b_inputs),("mixed",p,(.73,1.6,.51,1.5,-.72,.85,.4))])
    grid = np.linspace(0,1,201)
    for case,p,inputs in cases:
        h,a,D,cm,dc,rm,dr = inputs
        V = p*a*D/h
        c,mu,j,Jx=state(x,p,*inputs)
        cg,mg,jg,Jg=state(grid,p,*inputs)
        J = np.dot(w,Jx)
        dmu = mg[-1]-mg[0]
        omega = mg**2/(2*a)-mg*cg
        F = omega[-1]-omega[0] + dr*np.dot(w,mu)
        diss = h*np.dot(w,j*j)/D
        R0 = h/D
        R1 = R0*np.dot(w,c)
        R2 = R0*np.dot(w,c*c)
        cstar = R1/R0
        bdiff = h*np.dot(w,(c-cstar)**2)/D
        forcework, chem = V*F, -dmu*J
        check(case,p,"relative_flux_max_drift",np.max(np.abs(Jg-J)),0.)
        check(case,p,"end_state_left",cg[0],cm)
        check(case,p,"end_state_right",cg[-1],cm+dc)
        check(case,p,"chemical_force",-dmu,R0*J+R1*V)
        check(case,p,"force_from_energy",F,R1*J+R2*V)
        check(case,p,"dissipation",diss,forcework+chem)
        check(case,p,"sum_of_squares",diss,R0*(J+cstar*V)**2+bdiff*V**2)
        check(case,p,"weighted_mean",cstar,cm+dc*(.5+response(p)))
        check(case,p,"weighted_variance",bdiff,R0*dc**2*variance(p))
        check(case,p,"coupled_drag",F+cstar*dmu,bdiff*V)
        # Test the stationary translating-frame equation on a separate grid.
        # A fourth-order centered difference avoids using the shape derivative.
        dx=grid[1]-grid[0]
        g=(mg[:-4]-8*mg[1:-3]+8*mg[3:-1]-mg[4:])/(12*dx)
        residual=max(abs(jg[2:-2]+D/h*g))
        ratio=residual/(1+max(abs(jg)))
        if ratio>2e-6:
            raise ArithmeticError(("finite-difference flux",case,p,ratio))
        differences.append((case,p,ratio))
        if case=="A":
            check(case,p,"analytic_flux",J,-1.)
            check(case,p,"analytic_profile",np.max(abs(cg-1-np.exp(.1-.2*grid))),0.)
            check(case,p,"analytic_dissipation",diss,np.sinh(.2))
            case_a_fig(grid,cg,jg,forcework,chem,forcework+chem,diss)
        if case=="B":
            check(case,p,"actuation_force",F,a*dc**2*response(p))
            check(case,p,"inverse_speed",invert(F/(a*dc**2)),p)
        if case!="mixed":
            curves.append((case,p,V,J,cstar,bdiff,F,dmu,forcework,chem,diss))
            if case=="A" or p in (0.,2.,10.,-10.):
                profiles.extend((case,p,*r) for r in zip(grid,cg,mg,jg,Jg))
    for f in (-.4,-.16,0.,.16,.4):
        check("inverse",invert(f),"imposed_force",response(invert(f)),f)
    write_csv("checks.csv","case Pe test computed expected absolute_error",checks)
    write_csv("flux-checks.csv","case Pe scaled_max_flux_error",differences)
    write_csv("profiles.csv","case Pe x C mu j_n J",profiles)
    write_csv("balances.csv","case Pe V J C_star b_diff F_N delta_mu V_F_N minus_J_delta_mu D_s",curves)
    write_csv("force-speed.csv","Pe normalized_force normalized_linear_force drag_ratio",
              ((p,response(p),p/12,12*variance(p)) for p in np.linspace(-16,16,321)))
    case_b_fig()
    profiles_fig(b_inputs)
    print(f"{len(checks)} checks passed. Maximum absolute error: {max(r[-1] for r in checks):.3e}")
    print(f"{len(differences)} finite difference checks. Maximum scaled error: {max(r[-1] for r in differences):.3e}")
    for f in (.16,.4):
        print(f"Normalized force {f:.2f}: exact Pe={invert(f):.8f}, linear Pe={12*f:.8f}")


if __name__=="__main__":
    main()
