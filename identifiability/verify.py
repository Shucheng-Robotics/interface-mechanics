"""Quick independent checks of exact aliases, tables, and error metrics."""
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm
ROOT=Path(__file__).resolve().parent
def data(stem):
    with (ROOT/(stem+'.csv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))

def aliases():
    # p_i=2*pi*i. The cos response is x/(x+k^2), x=(p/(2*pi))^2.
    # Partial fractions of prod_{i=1}^m (x-i^2) / prod_{k=1}^{m+2} (x+k^2).
    for m in (1,2,5,12,24):
        modes=range(1,m+3)
        c=[Q(prod(-k*k-i*i for i in range(1,m+1)),
             prod(j*j-k*k for j in modes if j!=k)) for k in modes]
        Y=lambda x:sum(y*Q(x,x+k*k) for k,y in zip(modes,c))
        assert sum(c)==0 and any(c)
        assert all(Y(i*i)==0 for i in range(1,m+1)) and Y((m+1)**2)!=0
    print('Exact rational alias check passed through 24 sampled absolute speeds')

def repeat_cell():
    g=lambda x:.3+.12*np.sin(2*np.pi*x)+.07*np.cos(4*np.pi*x)
    for v in (-4.,.5,5.):
        def y(m):
            f=lambda x: np.exp(m*v*x)
            return quad(lambda x:g(m*x)*f(x),0,1,epsabs=1e-11)[0]/quad(f,0,1)[0]
        assert abs(y(1)-y(3))<1e-12
    print('Unknown scale, repeated cell: verified by quadrature')

def tables():
    T=data('trials')
    assert len(T)==6400
    assert len(data('truth'))==68 and len(data('bands'))==8008
    for row in data('summary'):
        s=[r for r in T if all(r[k]==row[k] for k in ['case','N','noise','method'])]
        assert len(s)==200
        for k,label in zip(['err_g','err_beta','err_drag','err_total','predJ','predF'],
                           ['profile','beta','drag','total','predJ','predF']):
            q=np.percentile([float(r[k]) for r in s],[50,95])
            np.testing.assert_allclose(q,[float(row[label+'50']),float(row[label+'95'])],rtol=1e-12)
    x=data('hidden-pair')
    norm2=np.sqrt(np.mean([(float(r['g_plus'])-float(r['g_minus']))**2 for r in x[:-1]]))
    assert abs(norm2-.07)<1e-12
    for row in data('hidden-test'):
        delta=float(row['gap_l2'])/float(row['sigma_J'])
        assert abs(norm.cdf(-.5*delta)-float(row['min_equal_prior_error']))<1e-13
    print('All 32 rows, 6400 fits, L2 gap, and Gaussian pair risk passed')

if __name__=='__main__':
    aliases()
    repeat_cell()
    tables()
