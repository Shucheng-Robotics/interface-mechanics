"""Power audit of Wu et al., JMPS 219, 106887, Appendix A.4 to (97).

Run with Python 3 and SymPy. All symbols refer to a reference surface.
These are algebra, scaling and regression checks, not a convergence proof.
"""
import sympy as s


def check(name, expr):
    entries = list(expr) if isinstance(expr, s.MatrixBase) else [expr]
    for item in entries:
        res = s.simplify(s.expand(item))
        if res != 0:
            raise AssertionError(f"{name}: residual {res}")
    print(f"PASS  {name}")


def dot(A, B):
    return s.trace(A.T*B)


def mat(name):
    return s.Matrix(3, 3, s.symbols(name + "0:9"))


n = s.Matrix([0, 0, 1])
I = s.eye(3)
Pi = I - n*n.T
eps, H, K, V, q, w = s.symbols("eps H K V q omega", real=True)


def kinematics():
    # Endpoint and power identities are bilinear, so one component suffices.
    u, ld, r1, r2, b1, b2, t1, t2 = s.symbols("u ld r1 r2 b1 b2 t1 t2")
    g1, g2 = 1-2*eps*H+eps**2*K, 1+2*eps*H+eps**2*K
    v1, v2 = u+eps*ld-V*r1-eps*b1, u-eps*ld-V*r2+eps*b2
    # b1,b2 denote the corresponding components of F+ n^circle, F- n^circle.
    cap = g1*v1*t1 - g2*v2*t2
    expanded = (u*(g1*t1-g2*t2) - V*(g1*r1*t1-g2*r2*t2)
                + eps*ld*(g1*t1+g2*t2) - eps*(g1*b1*t1+g2*b2*t2))
    check("01 weighted (A.7), including varying normal speed", cap-expanded)
    orig = (v1+v2)*(t1-t2)/2 - V*(r1-r2)*(t1+t2)/2
    check("02 unweighted (A.7) director omission",
          (v1*t1-v2*t2-orig).subs({b1:0,b2:0})-eps*ld*(t1+t2))
    # Typographic factor in (A.8); keep the O(eps^2) director correction.
    curve = 4*eps*H*(u*(t1+t2)/2-(v1*t1+v2*t2)/2)
    check("03 (A.9) normal product with the -4 coefficient",
          curve.subs({b1:0,b2:0})-2*eps*H*V*(r1*t1+r2*t2)
          + 2*eps**2*H*ld*(t1-t2))
    P, F, Pin = mat("P"), mat("F"), mat("Q")
    check("04 (A.10) with one and the same P",
          (F*n).dot(P*n) - dot(F,P) + dot(F*Pi,P*Pi))
    # The two stresses agree on n. The mixed replacement is not an identity.
    delta = mat("D")*Pi
    check("05 mixed bulk/layer contraction error",
          dot(F,Pin+delta)-dot(F*Pi,Pin*Pi)-(F*n).dot(Pin*n)-dot(F,delta))
    z, k1, k2 = s.symbols("z k1 k2")
    h = s.diag(k1,k2,0)
    R, Dl = F*Pi, mat("L")*Pi
    physical = (R+z*Dl)*s.diag(1/(1-z*k1),1/(1-z*k2),0)
    check("06 physical thickness derivative", physical.diff(z).subs(z,0)-Dl-R*h)
    check("07 footnote 9 with the auxiliary extension only",
          -dot(R,P)*s.trace(h) - (dot(P,-R*h)-dot(R.T*P*Pi,h)
          + 2*dot(R.T*P*Pi,h-s.trace(h)*Pi/2)))
    # Dot below denotes the material derivative, with X fixed.
    Fdot = mat("d")
    ndot = s.Matrix([s.Symbol("nd1"),s.Symbol("nd2"),0])
    ldot = Fdot*n+R*ndot
    check("08 work of normal rotation and director combines into P:Fdot",
          dot(P*Pi,Fdot*Pi) + (P*n).dot(ldot-R*ndot)-dot(P,Fdot))
    v0, ell = s.symbols("v0 ell")
    traction = g1*t1-g2*t2
    result = (cap-v0*traction).subs(u,v0+V*ell)
    result -= eps*ld*(g1*t1+g2*t2) - eps*(g1*b1*t1+g2*b2*t2)
    check("09 mechanical sweep after (74)", result-
          V*(ell*traction-(g1*r1*t1-g2*r2*t2)))


def power():
    gp,gm,jp,jm,cp,cm,mp,mm = s.symbols("Gp Gm jp jm cp cm mp mm")
    mus, st = (mp+mm)/2, s.Symbol("storage")
    Bp, Bm = jp-V*cp, jm-V*cm
    J = (gp*Bp+gm*Bm)/2
    divj = -st-gp*Bp+gm*Bm
    check("10 (84) end chemistry regrouping",
          -(gp*mp*jp-gm*mm*jm)-mus*divj-
          (mus*st-V*(gp*mp*cp-gm*mm*cm)-(mp-mm)*J))
    fp,fm,Np,Nm,psi,Cs,Cdot,Cprime,Fwork,Z,fx,axial,surf = s.symbols(
        "fp fm Np Nm psi Cs Cdot Cprime Fwork P_Fprime fexp axial surface")
    # axial = ell . [G t], surface = j_s . grad mu_s, Z = P_s:F'.
    fprime = Z/(2*eps) + mus*Cprime + fx
    free = (Fwork+mus*Cdot+2*eps*V*fprime-2*H*V*psi-V*(gp*fp-gm*fm))
    chem = (mus*(Cdot+2*eps*V*Cprime-2*H*V*Cs)-V*(gp*mp*cp-gm*mm*cm)
            -(mp-mm)*J-surf)
    mech = Fwork+V*(axial-(gp*Np-gm*Nm))
    force = (gp*(fp-mp*cp-Np)-gm*(fm-mm*cm-Nm)
             +2*H*(psi-mus*Cs)+axial-Z-2*eps*fx)
    check("11 (77),(81),(84) through corrected (91)",
          mech+chem-free-(V*force-(mp-mm)*J-surf))
    # Product rule in a local orthonormal tangent frame.
    R, Dl, S = mat("R")*Pi,mat("L")*Pi,mat("S")*Pi
    h = s.diag(H+s.Symbol("k"),H-s.Symbol("k"),0)
    ell = s.Matrix(s.symbols("l1:4"))
    divS, b = s.Matrix(s.symbols("d1:4")),s.Matrix(s.symbols("b1:4"))
    divc = -ell.dot(divS)-dot(Dl,S)
    check("12 (91) to (97), including side traction and body force",
          2*H*w-ell.dot(divS+b)-dot(S,Dl+R*h)-
          (dot(w*Pi-R.T*S,h)+divc-ell.dot(b)))


def regression():
    # Residuals are forces (coefficients of V); no division by V is needed.
    L = 4*eps*H*q
    A = 2*eps*q*Pi
    h = s.diag(H+s.Symbol("d"),H-s.Symbol("d"),0)
    Dgeo = dot(2*eps*q*I,-Pi*h)
    Dphys = dot(2*eps*q*I,-h+Pi*h)
    side = n.dot((-4*eps*H)*q*n)
    cap = 4*eps*H*(I*n).dot(q*I*n)
    check("13 uniform material: (A.9) with missing velocity offset restored",
          s.Matrix([cap-L,side+L,cap+side]))
    check("14 uniform material: splitting the -8 term at footnote 9",
          s.Matrix([Dgeo+L,Dphys,Dphys-Dgeo-L,3*L-2*L-cap]))
    # Evaluate both formulas independently, not just their difference.
    def forces(F,P):
        B = F.T*P
        T = 2*eps*(w*Pi-Pi*B*Pi)
        dev = 2*dot(2*eps*Pi*B*Pi,h-H*Pi)
        basic = dot(T,h)+dev
        wu = basic-4*eps*H*(w-dot(F,P))
        normal_only = basic-4*eps*H*(w-(F*n).dot(P*n))
        # Differentiate c(n) at the pole in both principal directions.
        x,y = s.symbols("x y")
        normal = s.Matrix([-h[0,0]*x,-h[1,1]*y,1])
        normal /= s.sqrt(normal.dot(normal))
        c = -2*eps*(I-normal*normal.T)*P.T*F*normal
        divc = (c[0].diff(x)+c[1].diff(y)).subs({x:0,y:0})
        corr = dot(T,h)+divc-4*eps*H*(w-(F*n).dot(P*n))
        return s.Matrix([wu,normal_only,corr,divc])
    homogeneous = forces(I,q*I)
    check("15 first counterexample, Wu / normal-only / corrected",
          homogeneous-s.Matrix([2*L,0,0,0]))
    F = s.diag(2,2,1)
    extra = forces(F,q*F)
    check("16 anisotropic affine test at sphere pole",
          extra-s.Matrix([5*L,-3*L,0,3*L]))
    # Uniform q det F added independently to the two phases and the layer.
    F = mat("f")
    W = q*F.det()
    P = F.applyfunc(lambda a:s.diff(W,a))
    A = Pi*F.T*P*Pi
    check("17 volume term: Eshelby and tangent tensor invariance",
          (W*I-F.T*P).col_join(W*Pi-A))
    check("18 volume term: shear vector and deviatoric part",
          (Pi*P.T*F*n).col_join(s.Matrix([dot(A,h-H*Pi)])))
    a = s.cancel((W-dot(F,P))/F.det())
    dp,dm = s.symbols("detplus detminus")
    shift = -4*eps*H*a*(dp+dm)/2
    check("19 second test: spurious volume-term shift in Wu",
          shift-8*eps*H*q*(dp+dm)/2)
    print("Forces in units of eps*H*q (columns Wu, normal-only, corrected)")
    for label,data in [("uniform",homogeneous),("affine ",extra)]:
        print(label, [s.cancel(b/(eps*H*q)) for b in data[:3]])


def attribution():
    # Check the three-term error ledger directly before using the product rule.
    Cjump,Jbar,Nav,Pav,js,A_h,A_pi,Z,ellD,X = s.symbols(
        "Cjump jbar Nav Pav js Ah Api Z ellD X")
    wu = Cjump+2*H*js-A_h+2*(A_h-H*A_pi)-4*eps*H*(Jbar-Pav)-X
    fixed = Cjump-4*eps*H*(Jbar-Nav)+2*H*js-ellD-Z-X
    R1,R2,R3 = ellD,4*eps*H*(Pav-Nav)-2*H*A_pi,Z+A_h
    check("20 three-term force difference",wu-fixed-R1-R2-R3)
    # Local, non-diagonal test of a q*det(F) perturbation. The common factor
    # q is set to one. Use the first Taylor jet, keeping the normal jumps.
    F = s.Matrix([[3,1,1],[1,2,2],[1,0,3]])
    Dl = s.Matrix([[1,4,0],[1,3,0],[2,2,0]])
    h = s.Matrix([[3,2,0],[2,1,0],[0,0,0]])
    H0 = s.trace(h)/2
    Fz = Dl+F*h
    ell = F*n
    def face(sign,vec):
        bar = F+sign*eps*Fz
        bulk = bar+s.Matrix(vec)*n.T
        P = bulk.cofactor_matrix()
        G = 1-sign*2*eps*H0
        return (G*P*n,dot(bulk,P)-(bulk*n).dot(P*n),bulk.det())
    tp,Tp,jp=face(1,[1,1,1])
    tm,Tm,jm=face(-1,[1,3,4])
    dPs=2*eps*F.cofactor_matrix()
    dA=Pi*F.T*dPs*Pi
    errors=s.Matrix([-ell.dot(tp-tm), 2*eps*H0*(Tp+Tm)-2*H0*dot(dA,Pi),
                     dot(dPs,Fz)+dot(dA,h)])
    coef=errors.diff(eps).subs(eps,0)
    target=4*H0*(jp+jm).subs(eps,0)
    check("21 local cofactor example: contributions and total",
          (coef-s.Matrix([-26,200,266])).col_join(s.Matrix([sum(coef)-target])))
    print("First-order q*det(F) error coefficients:",list(coef),"total",sum(coef))


if __name__=="__main__":
    kinematics()
    power()
    regression()
    attribution()
