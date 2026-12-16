from validate import *
from estimate import estimate
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.lines import Line2D
available={f.name for f in fontManager.ttflist}
font=next(x for x in ['Microsoft YaHei','Noto Sans CJK SC','PingFang SC','SimHei'] if x in available)
teal,orange,navy,blue,slate='#007c73','#b95223','#16354e','#3764a4','#52697a'
plt.rcParams.update({'font.family':font,'font.size':11,'axes.spines.top':False,'axes.spines.right':False,
    'axes.spines.left':False,'axes.edgecolor':'#ccd7dd','axes.labelcolor':slate,'axes.titlecolor':navy,
    'xtick.color':slate,'ytick.color':slate,'xtick.major.size':0,'ytick.major.size':0,
    'axes.titleweight':'bold','text.color':navy,'axes.unicode_minus':False,'svg.hashsalt':'design'})
def save(f,name):
    f.savefig(base/(name+'.svg'),metadata={'Date':None},bbox_inches='tight',pad_inches=.16)
    f.savefig(base/(name+'.png'),dpi=138,bbox_inches='tight',pad_inches=.16)
    plt.close(f)
plans=list(schemes())
rgen=np.random.default_rng(20261217)
for mode in ['joint20','joint18','limited8']:
    name,p,n,nj,W,sig,off,bias,std=next(a for a in plans if a[0]==mode)
    rows=[]
    for i,(v,k,m) in enumerate(zip(p,n,nj)):
        for jj in range(k//2):
            for sign in [-1,1]:
                x=v*sign
                F,J=direct(x,'mixed')
                rows.append(dict(p=x,F=F+sig*sf*rgen.normal(),J=J+sig*sj*rgen.normal() if jj<m//2 else ''))
    rgen.shuffle(rows)
    put('example_'+mode,rows)
    print(mode,estimate(base/('example_'+mode+'.csv'),mode),target('mixed'))
names=['baseline','joint20','joint18','limited8']
labels=['原 24 点','联合优先','两项兼顾','仅 8 次通量']
colors=[slate,blue,teal,orange]
f0,(ax,bx)=plt.subplots(1,2,figsize=(11.7,3.75),gridspec_kw={'width_ratios':[1.05,1]})
f0.subplots_adjust(wspace=.31)
for row,(name,c) in enumerate(zip(names,colors)):
    _,p,n,nj,*_=next(a for a in plans if a[0]==name)
    y=3-row
    ax.hlines(y,0,22,color='#d5e1e6',zorder=-1)
    ax.scatter(p,[y]*len(n),s=n*36,facecolors='white',edgecolors=c,linewidths=1.5)
    ax.scatter(p,[y]*len(n),s=nj*36,color=c)
    if row:
        for x,k,m in zip(p,n,nj):
            if row<3:
                ax.annotate(str(k),(x,y),ha='center',va='center',color='white',size=9,weight='bold')
                if x<10:ax.text(x+1.55,y,'%.3f'%x,color=c,va='center')
            else:
                ax.annotate(str(k)+' / '+str(m),(x,y),xytext=((-16,19) if x==4.25 else ((24,-14) if x<10 else (0,14))),textcoords='offset points',ha='center',size=10,color=c)
ax.set(yticks=[3,2,1,0],yticklabels=labels,ylim=(-.52,3.54),xlim=(-.5,23.5),xticks=[0,5,10,15,20,22],xlabel='速度绝对值  |p|    ·    每档正反向各半')
ax.set_title('A   24 次实验如何分配',fontsize=13,loc='left',pad=13)
# accuracy bars
sims=read('simulation')
x=np.arange(4)
for i,(key,c,lab) in enumerate([('beta_mc',blue,'结构阻力'),('b0_mc',teal,'扩散阻力')]):
    vals=[float(next(s[key] for s in sims if s['name']==nm and float(s['sigma'])==S))*1e5 for nm in names]
    rects=bx.bar(x+(i-.5)*.35,vals,color=c,width=.32,label=lab)
    bx.bar_label(rects,fmt='%.2f',padding=3,fontsize=10)
bx.set(xticks=x,xticklabels=['原方案','联合优先','两项兼顾','8 次通量'],ylim=(0,11.6))
bx.set_title('B   带噪模拟的均方根误差  $\\times 10^{-5}$',fontsize=13,loc='left',pad=13)
bx.legend(frameon=False,ncol=2,fontsize=10,loc='upper center')
bx.grid(axis='y',color='#e4eced');bx.set_axisbelow(True)
save(f0,'allocation')
fig,(ax,bx)=plt.subplots(1,2,figsize=(11.5,3.65))
fig.subplots_adjust(wspace=.25)
q=np.linspace(0,22,601)
for name,c,lab in zip(['joint20','joint18'],[blue,teal],['20 + 4','18 + 6']):
    lines=[z for z in read('dual') if z['name']==name]
    Y=np.array([[float(z['y1']),float(z['y2'])] for z in lines]).T
    F,_=mats(q,(Y.shape[1]-1)//2)
    sens=norm((Y@F.T).reshape(2,2,-1),axis=(0,1))
    ax.plot(q,sens,lw=2,c=c,label=lab)
    for m in [np.argmax(sens[:300]),-1]:
        ax.plot(q[m],sens[m],'o',color=c,ms=6)
ax.axvline(12,ls='--',color=slate,lw=1)
ax.text(12.5,.03,'分区点',color=slate,size=10)
ax.set(xticks=[0,5,10,12,15,20,22],ylim=(0,.4),xlim=(-.3,22.4),xlabel='速度绝对值  |p|')
ax.legend(ncol=2,loc='upper left',fontsize=10,frameon=False)
ax.set_title('A   两组下界所用的灵敏度函数',loc='left',fontsize=13,pad=12)
info=read('designs')
for n,c,lab in [('baseline',slate,'原 24 点'),('tuned',teal,'调整布点')]:
    vals=[next(float(z['upper_joint'])*1e5 for z in info if z['name']==('joint20' if sig==S and n=='tuned' else n) and float(z['sigma'])==sig) for sig in [.001,S,.01,.02]]
    bx.plot(np.arange(4),vals,'o-',ms=6,lw=2,label=lab,color=c)
    for i,val in enumerate(vals):bx.annotate('%.2f'%val,(i,val),xytext=(0,8 if n=='baseline' else -16),textcoords='offset points',ha='center',size=10,color=c)
bx.set(xticks=np.arange(4),xticklabels=['0.1%','0.5%','1%','2%'],xlabel='标准差占量程的比例',ylim=(-.4,28),xlim=(-.16,3.2))
bx.legend(loc='upper left',frameon=False,fontsize=10)
bx.set_title('B   联合误差上界  $\\times 10^{-5}$',loc='left',fontsize=13,pad=12)
for ax0 in [ax,bx]:ax0.grid(axis='y',color='#e4eced');ax0.set_axisbelow(True)
save(fig,'bounds')
