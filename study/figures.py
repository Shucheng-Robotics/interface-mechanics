"""Replot the two existing high-speed aliases and compare the two paired designs."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.ticker import FuncFormatter
root = Path(__file__).resolve().parent
available = {f.name for f in fontManager.ttflist}
font = next(x for x in ('Microsoft YaHei','Noto Sans CJK SC','PingFang SC','SimHei') if x in available)
ink,slate,teal,rust,blue,grid='#14364a','#4b6372','#007568','#b54924','#3b618f','#deeaec'
plt.rcParams.update({'font.family':font,'font.size':11,'axes.spines.top':False,
    'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':grid,
    'axes.labelcolor':slate,'axes.titlecolor':ink,'xtick.color':slate,'ytick.color':slate,
    'xtick.major.size':0,'ytick.major.size':0,'axes.titleweight':'bold','text.color':ink,
    'axes.unicode_minus':False,'svg.hashsalt':'interface-study-07'})
def read(name,scheme,kind=None):
    with (root.parent/'design'/(name+'.csv')).open(encoding='utf-8-sig') as f:
        return [r for r in csv.DictReader(f) if r['name']==scheme and float(r['sigma'])==.005
                and (kind is None or r['truth']==kind)]
def save(fig,name):
    fig.savefig(root/(name+'.svg'),metadata={'Date':None},bbox_inches='tight',pad_inches=.2)
    svg=root/(name+'.svg')
    svg.write_text('\n'.join(row.rstrip() for row in svg.read_text(encoding='utf-8').splitlines())+'\n',encoding='utf-8',newline='\n')
    fig.savefig(root/(name+'.png'),dpi=150,bbox_inches='tight',pad_inches=.2)
    plt.close(fig)
def axis(ax,title):
    ax.set_title(title,fontsize=13,pad=15,loc='left')
    ax.grid(axis='y',color=grid,linewidth=.8)
    ax.set_axisbelow(True)
w=2*np.pi
P=22.
pm=float(read('weights','joint18')[0]['p'])
q=(4*w*w+P*P)/(4*(w*w+P*P))
A=.05/(w*(1+4*q))
def gap(p):
    return 4*.1*A/w*(w*w/(w*w+p*p)-q*4*w*w/(4*w*w+p*p))
fig,(a,b)=plt.subplots(1,2,figsize=(11.25,3.4))
fig.subplots_adjust(wspace=.27)
s=np.linspace(0,1,1001)
for sign,name,c in [(1,'plus',teal),(-1,'minus',rust)]:
    values=.4+.1*s+sign*A*(np.sin(w*s)-2*q*np.sin(2*w*s))
    b0=float(read('by_profile','joint18','alias_'+name)[0]['b0'])
    expected=.1**2/12+.5*A*A*(1+4*q*q)-sign*gap(0)/2
    assert abs(expected-b0)<1.e-12
    a.plot(s,values,c=c,lw=2.5,label=('甲' if sign>0 else '乙')+'    $b_0$ = '+('%.6f'%b0))
a.legend(loc='upper left',fontsize=10,frameon=False)
axis(a,'端点浓度相同的两条平衡剖面')
a.set(xlabel='累积扩散阻力占比   $s$',xlim=[0,1],ylim=[.395,.506],yticks=[.40,.425,.45,.475,.50])
a.yaxis.set_major_formatter(FuncFormatter(lambda y,_:'%.3f'%y))
p=np.linspace(0,P,1001)
axis(b,'两个模型的读数差有多大？')
for vals,c,label in [(p*gap(p)/.0009,blue,'力差 / 力噪声标准差'),(p*p*gap(p)/.2/.04,teal,'通量差 / 通量噪声标准差')]:
    b.plot(p,vals,color=c,lw=2.5,label=label)
    b.scatter([pm],[np.interp(pm,p,vals)],color=c,s=36,zorder=3)
    assert abs(vals[-1])<1e-12
b.set(xlim=[0,22.7],ylim=[-.012,.54],xticks=[0,pm,10,15,22],xticklabels=['0','4.827','10','15','22'],xlabel='速度绝对值   $|p|$')
b.axvline(pm,ls=':',lw=1.3,c=slate)
b.scatter([P],[0],s=38,color=ink,zorder=4)
b.annotate('两项差值均为零',xy=(P,0),xytext=(15.5,.23),arrowprops=dict(arrowstyle='->',color=ink),fontsize=10)
b.legend(loc='upper right',fontsize=9.7,frameon=False)
save(fig,'counterexample')
fig,(a,b)=plt.subplots(1,2,figsize=(11.25,3.15),gridspec_kw={'width_ratios':[1,1.07]})
fig.subplots_adjust(wspace=.31)
axis(a,'两种方案各做 24 次实验')
for n,y,c in [('baseline',1,slate),('joint18',0,teal)]:
    rows=read('weights',n)
    vals=np.repeat([float(r['p']) for r in rows],[int(r['nF']) for r in rows])
    assert len(vals)==24 and all(r['nF']==r['nJ'] for r in rows)
    for v,k in zip(*np.unique(vals,return_counts=True)):
        height=y+np.arange(k//2)*.088
        a.scatter(np.full(k//2,v),height,s=48,color=c,edgecolor='white',lw=.6,zorder=4)
    a.hlines(y,0,22,color=grid,zorder=0)
a.set(xlim=(-.4,22.75),ylim=(-.12,1.23),xlabel='速度绝对值   $|p|$      每个点代表一对正反向实验',xticks=[0,pm,10,15,22],xticklabels=['0','4.827','10','15','22'],yticks=[0,1],yticklabels=['两档','原方案'])
a.text(6.1,.47,'正反各 9 次',fontsize=10,color=teal)
a.text(21.8,.30,'正反各 3 次',fontsize=10,color=teal,ha='right')
axis(b,'八种剖面的模拟均方根误差   '+r'$(10^{-5})$')
x=np.arange(3)
for n,c,off,label in [('baseline',slate,-.178,'原方案'),('joint18',teal,.178,'两档')]:
    row=read('simulation',n)[0]
    vals=[float(row[k])*1e5 for k in ('beta_mc','b0_mc','joint_mc')]
    assert abs(np.hypot(*vals[:2])-vals[2])<1e-8
    bars=b.bar(x+off,vals,width=.32,color=c,label=label)
    b.bar_label(bars,fmt='%.2f',padding=4,fontsize=10)
b.set(xticks=x,xticklabels=['结构阻力','扩散阻力','联合误差'],ylim=[0,11.3])
b.legend(loc='upper left',frameon=False,fontsize=10)
save(fig,'comparison')
