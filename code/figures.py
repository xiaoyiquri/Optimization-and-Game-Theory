import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
from summaries import read,np
plt.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,
                     'axes.titlelocation':'left','axes.titleweight':'bold','pdf.fonttype':42,
                     'axes.edgecolor':'#62707B','axes.labelcolor':'#1A3148','text.color':'#132E44'})
navy,teal,rust,purple='#194A79','#04847B','#BA4B22','#83598F'
colors=[purple,rust,navy,teal]
def pair(h=3.1):
    fig,axes=plt.subplots(1,2,figsize=(8.5,h),layout='constrained')
    for ax in axes:
        ax.grid(axis='y',alpha=.22)
        ax.set_axisbelow(True)
    return fig,axes
def save(fig,name):
    fig.savefig(name+'.pdf',bbox_inches='tight')
    plt.close(fig)
fig,(a,b)=pair(3.45)
r=np.linspace(-.17,1.83,480)
X,Y=np.meshgrid(r,r)
a.contour(X,Y,abs(X+Y)/38+abs(X-Y),levels=[.026,.052,.12,.25,.5,.8,1.1,1.4],colors='#c7d4df',linewidths=.7)
a.plot(r,2-r,'--',color=rust,lw=1)
a.text(-.10,1.63,'$x+y=2$',color=rust)
a.set(aspect='equal',xlim=(-.17,1.83),ylim=(-.17,1.83),xlabel='$x$',ylabel='$y$',title='(a)  Iteration paths')
for m,col in [('EF-Muon',teal),('Muon',navy)]:
    v=read(m+'.csv')
    a.plot(v['x'],v['y'],color=col,lw=1.2,alpha=.82)
    a.plot(v['x'][:80],v['y'][:80],'o',color=col,ms=2.7)
    b.loglog(v['t']+1,v['gap'],color=col,lw=.55 if m=='EF-Muon' else 1.9,label=m)
a.plot(0,0,'*',color=rust,ms=10)
a.plot(1,1,'o',mfc='white',mec=navy,mew=1.6)
a.plot(v['x'][0],v['y'][0],'o',mfc='white',mec='black',mew=1.4)
a.text(1.33,.105,'Start')
a.text(.13,1.02,'$(1,1)$',color=navy)
a.annotate('',xy=(.96,1),xytext=(.55,1.05),arrowprops=dict(arrowstyle='-',color=navy))
b.axhline(1/19,ls='--',color=rust,lw=1.25,label='$1/19$')
b.set(xlabel='$t+1$',ylabel='$f(W_t)-f^*$',title='(b)  Objective gap',xlim=(1,6200))
b.legend(loc='lower left',frameon=False)
save(fig,'paths')
s=read('stats.csv')
fig,(a,b)=pair(3)
for i,c in enumerate([.10,.20,.25,.30]):
    v=s[(s['seed']==2026)&(s['c']==c)&np.isclose(s['rho']*20,np.round(s['rho']*20))]
    a.plot(v['rho'],v['J'],marker=['s','^','o','d'][i],ms=3.5,color=colors[i],label=f'$c={c:.2f}$')
    a.fill_between(v['rho'],v['q25'],v['q75'],color=colors[i],alpha=.12)
a.set(title='(a)  Tail error',ylabel='Median $J$',xlabel=r'$\rho$',xlim=(0,1),ylim=(0,.67))
a.legend(fontsize=8,frameon=False,loc='upper right')
v=s[(s['seed']==2026)&(s['c']==.25)&np.isclose(s['rho']*20,np.round(s['rho']*20))]
for key,label,col,mark in [('left','Left initial line',navy,'o'),('low05','$J<0.05$',rust,'s')]:
    b.plot(v['rho'],100*v[key],marker=mark,color=col,label=label,ms=4)
b.set(xlim=(.39,.71),xlabel=r'$\rho$',ylabel='Share (%)',title='(b)  Two events at $c=0.25$')
b.legend(loc='center right',frameon=False,fontsize=8.5)
save(fig,'coarse')
fig,(a,b)=pair(3.05)
for seed,col in [(2026,navy),(2027,rust)]:
    v=s[(s['seed']==seed)&(s['c']==.25)&(s['rho']>=.55)&(s['rho']<=.60)]
    a.plot(v['rho'],v['low05']*100,ls='-' if seed==2026 else '--',marker='.',color=col,label=str(seed))
    b.plot(v['rho'],v['n_sum'],ls='-' if seed==2026 else '--',marker='.',color=col,label=str(seed))
a.set(title='(a)  Low-error runs',ylabel='Share with $J<0.05$ (%)')
b.set(title='(b)  Updates along the sum direction',ylabel='Median count / 500')
for ax in [a,b]:
    ax.axvline(7/12,color=teal,ls=':',lw=1.6)
    ax.set(xlim=(.55,.60),xlabel=r'$\rho$')
    ax.legend(loc='center left' if ax==b else 'lower right',frameon=False,fontsize=8.5)
save(fig,'fine')
