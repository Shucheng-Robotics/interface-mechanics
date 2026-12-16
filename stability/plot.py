"""Use verified CSV files to draw the figures for the note."""
from pathlib import Path
import os
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.ticker import FuncFormatter
os.chdir(Path(__file__).resolve().parent)
available={f.name for f in fontManager.ttflist}
font=next(x for x in ['Microsoft YaHei','Noto Sans CJK SC','PingFang SC','SimHei'] if x in available)
ink,green,orange,blue,gray='#173449','#00796d','#b85127','#365ca0','#496074'
plt.rcParams.update({'font.family':font,'font.size':11,'axes.spines.top':False,'axes.spines.right':False,
    'axes.spines.left':False,'axes.edgecolor':'#ccd7dd','axes.labelcolor':gray,'axes.titlecolor':ink,
    'xtick.color':gray,'ytick.color':gray,'xtick.major.size':0,'ytick.major.size':0,
    'axes.titleweight':'bold','text.color':ink,'axes.unicode_minus':False,'svg.hashsalt':'stability'})
def col(file,key):
    with open(file+'.csv') as f:
        return np.array([float(r[key]) for r in csv.DictReader(f)])
def save(f,name):
    f.savefig(name+'.svg',metadata={'Date':None},bbox_inches='tight',pad_inches=.18)
    f.savefig(name+'.png',dpi=145,bbox_inches='tight',pad_inches=.18)
    plt.close(f)
f,(a,b)=plt.subplots(1,2,figsize=(11.1,3.55),gridspec_kw={'width_ratios':[1.12,1]})
f.subplots_adjust(wspace=.34)
a.set_title('A   0.5% 有界噪声下的最坏误差范围',loc='left',pad=14,fontsize=13)
a.set_xscale('log')
a.grid(axis='x',color='#e5edee')
a.set_axisbelow(True)
for i,(lo,hi,c) in enumerate(zip(col('brackets','lower'),col('brackets','upper'),[green,blue,blue,orange])):
    a.plot([lo,hi],[3-i,3-i],color=c,lw=4,marker='o',ms=6)
    a.annotate('%.2f 倍'%(hi/lo),(np.sqrt(hi*lo),3-i),xytext=(0,7),textcoords='offset points',ha='center',fontsize=10,color=c)
a.set(yticks=[0,1,2,3],yticklabels=['剖面 $g$','扩散 $b_0$','结构 $\\beta$','总量 $B_0$'],
      ylim=[-.5,3.7],xlim=[1e-5,1.4e-2],xlabel='各自的绝对误差  ·  对数刻度')
a.minorticks_off()
b.set_title('B   高斯噪声下的两模型误判率',loc='left',pad=14,fontsize=13)
s=np.arange(4)
b.bar(s,col('gaussian','oracle_error')*100,width=.55,color='#bcdfda',label='理论最优')
sim=col('gaussian','simulated')*100
b.plot(s,sim,'o',color=green,ms=6,label='每档 10 万次模拟')
for i,y in enumerate(sim):
    b.text(i,y+2.6,('%.2f%%'%y if y else '0 次'),ha='center',fontsize=10)
b.set(ylim=[-2,50],xticks=s,xticklabels=['0.1%','0.5%','1%','2%'],xlabel='标准差占参考量程的比例')
b.yaxis.set_major_formatter(FuncFormatter(lambda x,p:'%d%%'%x))
b.grid(axis='y',color='#e5edee')
b.set_axisbelow(True)
b.legend(frameon=False,fontsize=10,loc='upper left')
save(f,'finite')
f,aa=plt.subplots(1,3,figsize=(11.4,3.7))
f.subplots_adjust(wspace=.34,bottom=.23)
for ax,(key,mult,title,label,c) in zip(aa,[
    ('B0_ratio',1e3,'A   零速总阻力',r'$10^3\,|\Delta B_0|/(\epsilon K)$',green),
    ('split_ratio',1e8,'B   两类分项阻力',r'$10^8\,|\Delta\beta|\,K^4$  （扩散相同）',blue),
    ('g_ratio',1e3,'C   平衡剖面',r'$10^3\,\|\Delta g\|_2\, K$',orange)]):
    x=col('matched','exponent')
    y=col('matched',key)*mult
    ax.set_title(title,loc='left',pad=34,fontsize=13)
    ax.text(0,1.05,label,transform=ax.transAxes,fontsize=11,color=c)
    ax.plot(x,y,'o-',color=c,ms=5,lw=2)
    ax.set(ylim=[0,np.max(y)*1.18],xticks=[40,100,200,300,400],xlabel=r'$-\log_{10}\epsilon$')
    ax.grid(axis='y',color='#e5edee')
    ax.set_axisbelow(True)
save(f,'scales')
