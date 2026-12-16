"""Recreate the three manuscript figures in English and Chinese.

Run python generate.py in this directory. Requires NumPy and Matplotlib, and
one of the listed Chinese fonts. CSV files are unchanged copies of the study
at https://github.com/Shucheng-Robotics/interface-mechanics (d90ba15/design).
No fitting or random sampling is performed here.
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.font_manager import fontManager

ROOT = Path(__file__).resolve().parent
WIDTH, HEIGHT, DPI = 155., 65., 600
D, A_MAX, W, P = .1, .05, 2*np.pi, 22.
SIG, SF, SJ, U = .005, .18, 8., 1e-4
ink, blue, orange, guide, faint = '#17212d', '#005e89', '#bf4a0b', '#76828b', '#dce2e5'
available = {f.name for f in fontManager.ttflist}
cn_font = next((f for f in ('Microsoft YaHei', 'Noto Sans CJK SC', 'Source Han Sans SC',
                            'PingFang SC', 'SimHei') if f in available), None)
latin_font = 'Arial' if 'Arial' in available else 'DejaVu Sans'
mpl.rcParams.update({
    'font.size':8.3,'mathtext.fontset':'stix','axes.spines.top':False,
    'axes.spines.right':False,'axes.edgecolor':ink,'axes.linewidth':.62,
    'axes.labelcolor':ink,'axes.labelsize':8.5,'axes.labelpad':2.5,
    'xtick.color':ink,'ytick.color':ink,'xtick.labelsize':8,'ytick.labelsize':8,
    'xtick.major.size':2.4,'ytick.major.size':2.4,'xtick.major.pad':2.5,
    'ytick.major.pad':2.5,'xtick.major.width':.6,'ytick.major.width':.6,
    'text.color':ink,'axes.unicode_minus':False,'svg.hashsalt':'resistance-identification',
    'svg.fonttype':'path','legend.fontsize':8.0,'legend.frameon':True,'legend.framealpha':1.,'legend.edgecolor':'none','legend.fancybox':False,
    'legend.handlelength':1.9,'legend.handletextpad':.5,'legend.borderaxespad':.4,
    'legend.borderpad':.18,'legend.labelspacing':.33,'lines.solid_capstyle':'round',
    'hatch.linewidth':.4,'figure.facecolor':'white','savefig.facecolor':'white'
})


def rows(dataset, **params):
    with (ROOT/(dataset+'.csv')).open(encoding='utf-8-sig', newline='') as src:
        return [row for row in csv.DictReader(src)
                if all((float(row[k]) if isinstance(v, float) else row[k]) == v
                       for k,v in params.items())]


def one(dataset, **params):
    rec = rows(dataset, **params)
    assert len(rec) == 1, (dataset, params)
    return rec[0]


p_mid = float(rows('weights', name='joint18')[0]['p'])


def pair(lang):
    mpl.rcParams['font.family'] = [cn_font, latin_font] if lang == 'zh' else [latin_font]
    fig = plt.figure(figsize=(WIDTH/25.4, HEIGHT/25.4), dpi=150)
    a = fig.add_axes([.099, .209, .371, .707])
    b = fig.add_axes([.605, .209, .373, .707])
    for x, ax, tag in [(.006, a, '(a)'), (.510, b, '(b)')]:
        fig.text(x, .965, tag, fontsize=9.5, fontfamily='STIXGeneral',
                 fontweight='bold', ha='left', va='top')
        ax.set_axisbelow(True)
        ax.grid(axis='y', lw=.4, color=faint)
    return fig, a, b


def finish(fig, stub, lang):
    path = ROOT / f'{stub}-{lang}'
    fig.savefig(path.with_suffix('.png'), dpi=DPI)
    svg = path.with_suffix('.svg')
    fig.savefig(svg, metadata={'Date':None})
    svg.write_text('\n'.join(x.rstrip() for x in svg.read_text(encoding='utf-8').splitlines())
                   + '\n', encoding='utf-8', newline='\n')
    plt.close(fig)


def speed(ax,zh):
    ax.set_xlabel('速度绝对值  $|p|$' if zh else 'Speed magnitude  $|p|$')


def alias(lang):
    zh = lang == 'zh'
    fig, a, b = pair(lang)
    s = np.linspace(0, 1, 1001)
    p = np.linspace(0, P, 2001)
    q = (4*W**2+P**2)/(4*(W**2+P**2))
    amp = A_MAX / (W*(1+4*q))

    def gap(x):
        return 4*D*amp/W*(W**2/(W**2+x**2)-q*4*W**2/(4*W**2+x**2))

    for sign, kind, c, ls, tag in [(1,'plus',blue,'-','+'),(-1,'minus',orange,(0,(4.,1.9)),'-')]:
        g = .4+D*s+sign*amp*(np.sin(W*s)-2*q*np.sin(2*W*s))
        raw = one('by_profile', name='joint18', sigma=SIG, truth='alias_'+kind)
        b0 = float(raw['b0'])
        assert abs(b0-(D**2/12+amp**2*(1+4*q**2)/2-sign*gap(0)/2))<1e-12
        label = r'$g_{%s}\quad b_0=%.2f\times10^{-4}$' % (tag, 1.e4*b0)
        a.plot(s, g, color=c, lw=1.45, ls=ls, label=label)
    a.set(xlim=(0,1),ylim=(.395,.508),xticks=[0,.25,.5,.75,1],xticklabels=['0','0.25','0.5','0.75','1'],
          yticks=np.arange(.4,.501,.02))
    a.set_ylabel('平衡浓度  $g(s)$' if zh else 'Equilibrium concentration  $g(s)$')
    a.set_xlabel('阻力坐标  $s$' if zh else 'Resistance coordinate  $s$')
    a.legend(loc='upper left', fontsize=8.1)
    b.axvline(p_mid, color=guide, lw=.65, ls=(0,(2,2)), zorder=1)
    for arr, c, ls, lab, sym in [(p*gap(p)/(SIG*SF),blue,'-',r'$|\Delta F|/(\sigma S_F)$','o'),
                                 (p*p*gap(p)/(2*D*SIG*SJ),orange,(0,(4.,1.9)),r'$|\Delta J|/(\sigma S_J)$','s')]:
        assert abs(arr[-1]) < 1e-12
        b.plot(p, abs(arr), color=c, lw=1.4, ls=ls, label=lab)
        b.plot(p_mid, np.interp(p_mid,p,arr), marker=sym, mfc=c, mec='white', mew=.48, ms=4.6, zorder=3)
    b.plot(P,0,'o',mfc=ink,mec='white',mew=.45,ms=4.2,clip_on=False,zorder=5)
    b.set(xlim=(0,22.4),ylim=(0,.524),xticks=[0,p_mid,10,15,P],
          xticklabels=['0',f'{p_mid:.3f}','10','15','22'],yticks=np.arange(0,.51,.1))
    b.set_ylabel('归一化读数差' if zh else 'Normalised difference')
    speed(b,zh)
    b.legend(loc='upper right', fontsize=8.1)
    finish(fig,'alias',lang)


def comparison(lang):
    zh = lang=='zh'
    fig, a, b = pair(lang)
    a.set_position([.112, .209, .358, .707])
    names = ['原方案' if zh else 'Original','18 + 6']
    for n, y, col, marker in [('baseline',1,orange,'s'),('joint18',0,blue,'o')]:
        records=rows('weights',name=n,sigma=SIG)
        assert sum(int(r['nF']) for r in records)==24
        a.hlines(y,0,P,lw=.55,color=faint,zorder=1)
        for r in records:
            assert int(r['nF'])%2==0 and r['nF']==r['nJ']
            k, v = int(r['nF'])//2, float(r['p'])
            a.scatter(np.full(k,v), y+np.arange(k)*.087, marker=marker, c=col,
                      s=9 if y else 21, edgecolor='white', lw=.35, zorder=3)
    a.grid(False)
    a.spines['left'].set_visible(False)
    a.tick_params(axis='y', length=0)
    a.set(ylim=(-.09,1.18), xlim=(-.3,22.55),yticks=[1,0],yticklabels=names,
          xticks=[0,p_mid,10,15,P],xticklabels=['0',f'{p_mid:.3f}','10','15','22'])
    a.text(6.15,.47,'9 对' if zh else '9 pairs',size=8.1,ha='left',va='center',color=blue)
    a.text(20.7,.18,'3 对' if zh else '3 pairs',size=8.1,ha='right',va='center',color=blue)
    speed(a,zh)
    x = np.arange(3)
    for n, tag, col, fill, shift in [('baseline',names[0],orange,'///',-.199),('joint18',names[1],blue,'',.199)]:
        r = one('simulation',name=n,sigma=SIG)
        vals = [float(r[k])*1e5 for k in ('beta_mc','b0_mc','joint_mc')]
        assert abs(np.hypot(*vals[:2])-vals[2])<1.e-8
        bars=b.bar(x+shift, vals, width=.343, facecolor='white' if fill else col,
                   edgecolor=col, linewidth=.75, hatch=fill, label=tag)
        b.bar_label(bars,fmt='%.2f',padding=2,fontsize=7.65)
    b.set(xticks=x, xticklabels=[r'$\beta$',r'$b_0$','联合' if zh else 'Joint'],
          ylim=(0,12.0),yticks=[0,2,4,6,8,10,12],xlim=(-.51,2.51))
    b.set_ylabel(('均方根误差' if zh else 'Root mean square error')+r'  $(10^{-5})$')
    b.legend(loc='upper center',ncol=2,handlelength=1.5,columnspacing=1.25,fontsize=8)
    finish(fig,'comparison',lang)


def sensitivity(p,scheme):
    # A(p) reproduces the two rows of the saved normalised observation map.
    rows_y=rows('dual',name=scheme)
    assert all(int(r['index'])==i for i,r in enumerate(rows_y))
    Y=np.array([[float(r['y1']),float(r['y2'])] for r in rows_y]).T
    k=(Y.shape[1]-1)//2
    x=(W*np.arange(1,k+1))**-2
    v,u=(np.sqrt(8)*D*A_MAX/U)*x,A_MAX**2/U*x
    r=1/(1+p[:,None]**2*x)
    F=(U/(SIG*SF))*p[:,None]*np.c_[np.ones(len(p)),r*v,r*u]
    J=(-U/(2*D*SIG*SJ))*p[:,None]**2*np.c_[np.zeros(len(p)),r*v,np.zeros_like(r)]
    return np.sqrt(((F@Y.T)**2+(J@Y.T)**2).sum(axis=1))


def certificate(lang):
    zh = lang=='zh'
    fig, a, b=pair(lang)
    p=np.linspace(0,P,2201)
    a.axvline(12, color=guide, ls=(0,(2,2)), lw=.65,zorder=1)
    for scheme,n,label,c,ls,mark in [('joint20','20','20 + 4',orange,(0,(4.,1.9)),'s'),
                                    ('joint18','18','18 + 6',blue,'-','o')]:
        h=sensitivity(p,scheme)
        record=one('certificates',low_count=n)
        for key,mask in [('low_sensitivity',p<=12),('high_sensitivity',p>=12)]:
            assert abs(h[mask].max()-float(record[key]))<1e-5
        a.plot(p,h,color=c,lw=1.4,ls=ls,label=label)
        for idx in [np.argmax(h[p<=12]),-1]:
            a.plot(p[idx],h[idx],marker=mark,ms=4.6,mfc=c,mec='white',mew=.5,zorder=3)
    a.set(xlim=(0,22.6),ylim=(0,.427),yticks=[0,.1,.2,.3,.4],
          xticks=[0,5,12,17,22])
    speed(a,zh)
    a.set_ylabel(('对偶灵敏度' if zh else 'Dual sensitivity')+r'  $H(p)$')
    a.legend(loc='upper center',ncol=2,columnspacing=.92,fontsize=7.9,handlelength=1.6)
    sigmas=[.001,.005,.01,.02]
    x=np.array(sigmas)*100
    for scheme,c,ls,mark,tag in [('baseline',orange,(0,(4.,1.9)),'s','原方案' if zh else 'Original'),
                                 ('tuned',blue,'-','o','按噪声调整' if zh else 'Noise-specific')]:
        vals=[float(one('designs',name='joint20' if s==SIG and scheme=='tuned' else scheme,
                    sigma=s)['upper_joint'])*1.e5 for s in sigmas]
        b.plot(x,vals,marker=mark,color=c,lw=1.25,mec='white',mew=.48,ms=4.55,ls=ls,label=tag)
        if scheme=='tuned':
            b.annotate('20 + 4',xy=(x[1],vals[1]),xytext=(.99,3.),ha='center',va='center',
                       arrowprops={'arrowstyle':'-','color':blue,'lw':.6,'shrinkA':1.5,'shrinkB':3},
                       color=blue,fontsize=8.1)
    b.set(xlim=(0,2.09),ylim=(0,27),xticks=x,xticklabels=['0.1','0.5','1','2'],yticks=np.arange(0,26,5))
    b.set_xlabel(('噪声标准差占量程的比例' if zh else 'Relative noise level') + r'  $\sigma$ (%)')
    b.set_ylabel(('联合误差上界' if zh else 'Joint error bound') + r'  $\mathcal{U}\ (10^{-5})$')
    b.legend(loc='upper left',fontsize=7.9)
    finish(fig,'certificate',lang)


if __name__=='__main__':
    if cn_font is None:
        raise SystemExit('Install Noto Sans CJK SC or another supported Chinese font.')
    for lang in ('en','zh'):
        alias(lang)
        comparison(lang)
        certificate(lang)
