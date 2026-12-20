"""Muon 反例复现。默认按 arXiv:2605.08980v1 附录 E，--bridge 对接旧实验二。
python experiment1.py
python experiment1.py --bridge
计算只用 Python 标准库。作图需要 matplotlib 和 numpy。
"""
import argparse
import csv
from decimal import Decimal as D, localcontext
from pathlib import Path

def sign(x):
    return int(x>0)-int(x<0)

def parameters(bridge):
    if bridge:
        return D(1)/4, D(1)/4, D(2).sqrt()/4
    beta=D('0.9')
    return beta,(1-beta)/(2*(1+beta)),D(2).ln()

def run(method, bridge, steps):
    beta,c,h=parameters(bridge)
    x,y=1+h,1-h
    mx=my=ex=ey=sx=sy=D(0)
    rows=[]
    for t in range(steps+1):
        # 先记录当前迭代点。第 0 行为初值，最后一行没有后续更新。
        s,d=x+y,x-y
        sx+=x
        sy+=y
        f=c*abs(s)+abs(d)
        favg=(c*abs(sx+sy)+abs(sx-sy))/(t+1)
        row=[t,x,y,s,d,f,favg]
        rows.append(row)
        if t==steps:
            row.extend(['']*9)
            break
        # G_t 为目标函数对两个对角元的次梯度，绝对值在零处取 0。
        a,b=c*sign(s),sign(d)
        gx,gy=a+b,a-b
        mx=beta*mx+(1-beta)*gx
        my=beta*my+(1-beta)*gy
        eta=D(1)/D(t+1).sqrt()
        if method=='Muon':
            if not bridge:
                eta=D(1)/D(t+1)
            # 对角矩阵的极因子等于对各对角元取符号。
            dx,dy=eta*sign(mx),eta*sign(my)
        elif method=='Momentum':
            dx,dy=eta*mx,eta*my
        else:
            # Algorithm 1。C-only 关闭残差回传，压缩算子与 EF-Muon 相同。
            px,py=eta*mx+ex,eta*my+ey
            scale=(abs(px)+abs(py))/2
            dx,dy=scale*sign(px),scale*sign(py)
            if method=='EF-Muon':
                ex,ey=px-dx,py-dy
        row.extend([eta,gx,gy,mx,my,dx,dy,ex,ey])
        x-=dx
        y-=dy
    return rows

def verify(rows,bridge):
    _,c,h=parameters(bridge)
    tol=D('1e-60')
    drift=max(abs(r[3]-2) for r in rows)
    assert drift<tol and min(r[5] for r in rows)>=2*c-tol
    assert all(sign(r[10])*sign(r[11])==-1 for r in rows[:-1])
    if not bridge:
        # 独立检查 Muon 的解析轨迹。直接按交错调和级数计算，不调用更新函数。
        partial=D(0)
        for t,r in enumerate(rows):
            assert abs(r[4]-2*(h-partial))<tol
            assert sign(r[4])==(-1)**t
            partial+=D((-1)**t)/D(t+1)
    print("PASS | Muon max |x+y-2| =",drift," | lower bound =",float(2*c))

def plots(out,data,bridge):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.titleweight':'bold','axes.titlelocation':'left'})
    c=float(parameters(bridge)[1])
    fig,axes=plt.subplots(2,2,figsize=(10,7.6),layout='constrained',height_ratios=[1.35,1])
    blue,teal='#215990','#007b70'
    vals={m:np.array([r[:7] for r in rows],float) for m,rows in data.items()}
    lo,hi=(-.26,1.88) if not bridge else (-.36,1.88)
    grid=np.linspace(lo,hi,550)
    X,Y=np.meshgrid(grid,grid)
    for axis,m,color,letter in zip(axes[0],['Muon','EF-Muon'],[blue,teal],'AB'):
        v=vals[m]
        axis.contour(X,Y,c*abs(X+Y)+abs(X-Y),levels=[.025,.05,.1,.2,.35,.5,.7,.95,1.25,1.6,2],
                     colors='#c7d4de',linewidths=.7)
        axis.plot(grid,2-grid,ls='--',lw=1.1,c='#bc6724')
        axis.plot(grid,grid,ls=':',lw=1,c='#6f8094')
        axis.plot(v[:,1],v[:,2],lw=.7,alpha=.6,c=color)
        axis.scatter(v[:,1],v[:,2],s=5,c=color,alpha=.8)
        axis.scatter(*v[0,1:3],s=47,c='white',edgecolors=color,linewidths=1.6,zorder=6)
        axis.scatter(*v[-1,1:3],s=95,facecolors='none',edgecolors='#b53142',lw=1.5,zorder=7)
        axis.scatter(0,0,s=61,c='#182634',marker='*',zorder=8)
        axis.annotate('Start',v[0,1:3],xytext=(-18,-17),textcoords='offset points',color=color)
        axis.annotate('End',v[-1,1:3],xytext=(-50,2) if m=='Muon' else (19,-17),
                      textcoords='offset points',color='#a52b3a',arrowprops={'arrowstyle':'-','color':'#a52b3a'})
        axis.text(-.18,1.69,'x + y = 2',color='#a6571c',fontsize=9)
        axis.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='x',ylabel='y',title=letter+'   '+m+' trajectory',aspect='equal')
    left,right=axes[1]
    for m,col in [('Muon',blue),('EF-Muon',teal)]:
        v=vals[m]
        left.semilogy(v[:,0],v[:,5],color=col,alpha=.8 if m=='Muon' else .65,lw=1.65 if m=='Muon' else .55,label=m,zorder=5 if m=='Muon' else 2)
        right.plot(v[:,0],v[:,3],color=col,lw=1.3,label=m)
    left.axhline(2*c,color='#bc6724',ls='--',lw=1,label='Muon bound = %.5f'%(2*c),zorder=6)
    left.set(title='C   Objective at each iterate',ylabel='Objective gap',xlabel='Iteration')
    right.set(title='D   Coordinate sum',ylabel='x + y',xlabel='Iteration',ylim=(-.65,2.4))
    for ax in (left,right):
        ax.set_xscale('symlog',linthresh=1)
        ax.set_xlim(-.05,7000)
        ax.tick_params(axis='x',labelsize=8)
        ax.set_xticks([0,1,10,100,1000,5000],['0','1','10','100','1000','5000'])
        ax.grid(axis='y',alpha=.2)
        ax.legend(fontsize=8,frameon=True,loc='lower left' if ax==left else 'center left')
    for ext in ['png','pdf']:
        fig.savefig(out/('trajectories.'+ext),dpi=180,bbox_inches='tight')
    plt.close(fig)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--bridge',action='store_true',help='使用前一版对照参数，单独输出，不改实验二文件')
    args=parser.parse_args()
    bridge=args.bridge
    out=Path(__file__).resolve().parent/('exp1_bridge' if bridge else 'exp1_paper')
    out.mkdir(exist_ok=True)
    methods=['Muon','EF-Muon']+(['C-only','Momentum'] if bridge else [])
    with localcontext() as ctx:
        ctx.prec=80
        data={m:run(m,bridge,5000) for m in methods}
        verify(data['Muon'],bridge)
        with (out/'summary.csv').open('w',newline='',encoding='utf-8') as f:
            w=csv.writer(f)
            w.writerow(['method','t','x','y','sum_xy','gap','gap_at_average','tail_mean_500'])
            for m,rows in data.items():
                tail=sum(r[5] for r in rows[-500:])/500
                w.writerow([m,5000,*map(float,rows[-1][1:4]),float(rows[-1][5]),float(rows[-1][6]),float(tail)])
                print(m,'final gap =',float(rows[-1][5]),'tail mean =',float(tail))
                with (out/(m+'.csv')).open('w',newline='',encoding='utf-8') as trace:
                    wr=csv.writer(trace)
                    wr.writerow('t x y sum_xy diff_xy gap gap_at_average eta gx gy mx my dx dy ex_next ey_next'.split())
                    for row in rows:
                        wr.writerow([str(z) if isinstance(z,int) or z=='' else format(z,'.19g') for z in row])
        try:
            plots(out,data,bridge)
        except ImportError:
            print('Install matplotlib and numpy to generate plots. CSV data are ready.')
    print('Output:',out)
if __name__=='__main__':
    main()
