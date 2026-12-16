"""Figures for invert.py. Input CSVs need no recomputation."""
import csv
from invert import ROOT, plt, np, font_manager, P, g, SIG_F, SIG_J
def load(file):
    with (ROOT/(file+'.csv')).open(encoding='utf8') as fp: return list(csv.DictReader(fp))
def series(rows,key):
    return np.array([float(r[key]) for r in rows])
cn=next((x for x in ('Microsoft YaHei','Noto Sans CJK SC','SimHei','SimSun') if x in {f.name for f in font_manager.fontManager.ttflist}),None)
def tr(c,e): return c if cn else e
blue='#112f49';teal='#00766b';rust='#b94320';grey='#607384'
plt.rcParams.update({'font.family':[cn,'DejaVu Sans'] if cn else ['DejaVu Sans'],
                     'font.size':10.5,'svg.hashsalt':'ID2026','axes.unicode_minus':False,
                     'axes.labelcolor':blue,'text.color':blue,'axes.titlecolor':blue,
                     'xtick.color':grey,'ytick.color':grey})
def new(title):
    fig,ax=plt.subplots(1,len(title),figsize=(12.6,3.98),layout='constrained')
    for a,t in zip(ax,title):
        a.set_title(t,loc='left',pad=13,fontweight='bold',fontsize=12.5)
        a.spines[['top','right','left']].set_visible(False)
        a.spines['bottom'].set_color('#c1d2dc')
        a.grid(axis='y',color='#d6e1e7',lw=.8)
        a.set_axisbelow(True)
    return fig,ax
def save(fig,stem):
    fig.savefig(ROOT/(stem+'.svg'),metadata={'Date':None})
    svg=ROOT/(stem+'.svg')
    svg.write_text('\n'.join(row.rstrip() for row in svg.read_text(encoding='utf-8').splitlines())+'\n',encoding='utf-8',newline='\n')
    fig.savefig(ROOT/(stem+'.png'),dpi=125)
    plt.close(fig)
def curves():
    fig,ax=new([tr('A   两阶平滑剖面','A   Two smooth modes'),
                tr('B   局部双峰剖面','B   Two narrow peaks'),
                tr('C   噪声与重建误差','C   Profile error and noise')])
    d=load('bands')
    t=load('summary')
    for i,(case,n,col) in enumerate([('wave','2',teal),('local','6',rust)]):
        a=ax[i]
        q=[row for row in d if row['case']==case and row['N']==n and row['method']=='joint']
        x=series(q,'s')
        a.fill_between(x,series(q,'q05'),series(q,'q95'),color=col,alpha=.17)
        a.plot(x,series(q,'truth'),color=blue,lw=2.0,label=tr('真值','Truth'))
        a.plot(x,series(q,'q50'),color=col,ls='--',lw=2.4,label=tr('联合反演中位数','Joint median'))
        a.set(xlim=(0,1),ylim=(.12,.565),xlabel=tr('累计阻力坐标  $s$','Resistance coordinate $s$'),ylabel='$g(s)$')
        a.legend(loc='upper center',frameon=False,ncol=2,fontsize=9)
        r=[row for row in t if row['case']==case and row['N']==n and row['method']=='joint']
        ax[2].plot(series(r,'noise')*100,series(r,'profile50')*100,color=col,marker='o',lw=2,
                   label=[tr('平滑 · 二阶','Smooth, N=2'),tr('双峰 · 六阶','Local, N=6')][i])
        ax[2].annotate(f"{float(r[1]['profile50'])*100:.1f}%",(.5,float(r[1]['profile50'])*100),
                       xytext=(9,-12 if i else 12),textcoords='offset points',color=col,fontsize=10)
    ax[2].set(xlabel=tr('噪声标准差 / 参考量程 (%)','Noise / reference scale (%)'),
              ylabel=tr('剖面相对误差中位数 (%)','Median profile error (%)'),
              xticks=[.1,.5,1.,1.5,2.],ylim=(0,106))
    ax[2].legend(loc='upper left',frameon=False,fontsize=9)
    save(fig,'reconstruction')

def pairs():
    fig,ax=new([tr('A   镜像剖面','A   Mirrored profiles'),
                tr('B   力速曲线完全重合','B   Identical force curves'),
                tr('C   通量区分方向','C   Flux retains direction')])
    s=np.linspace(0,1,501)
    p=np.linspace(-22,22,501)
    w=2*np.pi
    b1=1/(1+(p/w)**2);b2=1/(1+(p/(2*w))**2)
    for name,col,sty,lab,sg in [('wave',teal,'-','$g_+$',1),('mirror',rust,'--','$g_-$',-1)]:
        ax[0].plot(s,g(s,name),lw=2.5,ls=sty,color=col,label=lab)
        ax[1].plot(p,p*(.006+.0082*b1+.0008*b2),color=col,lw=(3.8 if sg==1 else 1.9),ls=sty)
        # Restoring the background material flux V g(0) for equal endpoints.
        y=.35-.1*(1-b1)+sg*(-.08*(p/w)*b1+.04*(p/(2*w))*b2)
        ax[2].plot(p,-p*(y-.25),color=col,lw=2.4,ls=sty)
    ax[0].set(xlabel=tr('累计阻力坐标  $s$','Resistance coordinate $s$'),ylabel='$g(s)$',xlim=(0,1))
    ax[0].legend(frameon=False,loc='lower center',ncol=2)
    ax[0].set_ylim(.18,.525)
    for a,y in zip(ax[1:],['$F$','$j_n=J+0.25V$']):
        a.set(xlabel=tr('速度  $V$','Speed $V$'),ylabel=y,xlim=(-22,22),xticks=[-20,-10,0,10,20])
    save(fig,'mirror')
def conditioning():
    fig,ax=new([tr('A   反演矩阵的条件数','A   Condition number'),
                tr('B   难以区分的两条剖面','B   Nearly invisible changes'),
                tr('C   噪声下的最小误判率','C   Optimal classification error')])
    r=[q for q in load('singular-values') if q['index']=='1']
    ax[0].semilogy(series(r,'N'),series(r,'condition'),color=blue,marker='o',lw=2.4)
    ax[0].set(xlabel=tr('最高谐波阶数  $N$','Harmonics $N$'),ylabel=tr('条件数','Condition number'),xticks=[1,2,3,4,5,6,7,8])
    a=load('hidden-pair')
    for k,col in [('g_plus',teal),('g_minus',rust)]: ax[1].plot(series(a,'s'),series(a,k),lw=2.2,color=col)
    ax[1].set(xlim=(0,1),xlabel=tr('累计阻力坐标  $s$','Resistance coordinate $s$'),ylabel='$g(s)$')
    h=load('hidden-test'); m=load('mirror-test')
    for d,k,col,lab in [(h,'min_equal_prior_error',rust,tr('难辨剖面','Hidden')),(m,'min_error_joint',teal,tr('镜像剖面','Mirrored'))]:
        ax[2].plot(series(d,'noise')*100,series(d,k)*100,color=col,marker='o',lw=2.4,label=lab)
    ax[2].set(xlabel=tr('噪声标准差 / 参考量程 (%)','Noise / reference scale (%)'),
              ylabel=tr('两种候选的误判率 (%)','Error probability (%)'),
              xticks=[.1,.5,1,1.5,2],ylim=(-3,54))
    ax[2].legend(frameon=False,loc='center')
    save(fig,'conditioning')
if __name__=='__main__':
    curves()
    pairs()
    conditioning()
