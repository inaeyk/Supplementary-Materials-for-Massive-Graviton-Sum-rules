"""Scalar mass bounds for one external graviton in AdS, Paper I.

Run python plot_unified_bounds.py with numpy, matplotlib and mpmath installed.
All outputs go next to this file. Only the three assumed sum rules enter.
In the data, s=m_* L, t=(d-2)/s^2, x=m_n^2/m_*^2, and m_*=m_1 for
the lightest external species. A zero lower x denotes massless gravity.
"""
from pathlib import Path
import csv
import sys
import mpmath as mp
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

OUT = Path(__file__).resolve().parent
mp.mp.dps = 48
M = mp.mpf
h = M(4)/3
tol = M('1e-28')
dims = [4,5,6]

def root(f, lo, hi):
    """Bisect an increasing sign change, not necessarily a monotone function."""
    lo, hi = M(lo), M(hi)
    assert f(lo) <= 0 and f(hi) >= 0
    for _ in range(134):
        m=(lo+hi)/2
        if f(m)<0:
            lo=m
        else:
            hi=m
    return (lo+hi)/2

def light(d,t):
    # For x=h+y, the curvature-subtracted ratio 2 lambda-Q/P is
    # h+y(C-My-Ay^2)/(W0+W1 y+W2 y^2). There is one stationary y>0
    # in d=5,6 and the endpoint y=0 is optimal in d=4.
    if d==4:
        return h,h
    D=d-2
    A=3*d-4
    W0=4*(3*(d-1)**2*t+16*D)/(9*D)
    W1=4*(3*(d-1)**2*t+3*d*d-4*d+5)/(3*D)
    W2=3*d-2
    m=4*h+2*(d-4)*(d-1)*t/D
    c=16*(3*(d-4)*(d-1)*t+3*d*d-14*d+7)/(9*D)
    def f(y):
        return (((A*W2*y+2*A*W1)*y+c*W2+m*W1+3*A*W0)*y+2*m*W0)*y-c*W0
    y=root(f,0,2)
    return h+y*(c-m*y-A*y*y)/(W0+W1*y+W2*y*y), h+y

def critical_z(d,t):
    return 4*(d-1)*(d-3)*t/((d-1)**2*t+4)

def crossing(d):
    # At equality beta=critical_z and the maximum has x>4/3.
    # Eliminating x gives these polynomials in y=s^2. Use only the
    # root that meets the physical domain and the original equality.
    if d==4:
        return None
    if d==5:
        poly=lambda y: 4*y**4+11*y**3-86*y*y-264*y+36
        y=root(poly,4,5)
    elif d==6:
        poly=lambda y: 4*y**4-10*y**3-529*y*y-2050*y+625
        y=root(poly,14,15)
    t=(d-2)/y
    z,v=light(d,t)
    assert v>h and abs(z-critical_z(d,t))<tol
    s=mp.sqrt(y)
    for a in (M('0.999999'), M('1.000001')):
        tt=(d-2)/(s*a)**2
        assert (a-1)*(light(d,tt)[0]-critical_z(d,tt))>0
    return s

def point(d,s):
    """Evaluate the two optima. Check the moments and the polynomial at each s."""
    s=M(s)
    t=(d-2)/s**2
    shift=2*(d-1)/s**2
    D=d-2
    A=3*d-4
    def P(x):
        return (4*(d-1)**2*(x-1)*(x+t)-(d*x-4)**2)/(64*(d-1)*D)
    def Q(x):
        return (-shift-x)*P(x)+(3*x-4)*(x+t)*(D*x-2*(d-3))/(32*D)
    beta,v0=light(d,t)
    assert abs(-Q(v0)/P(v0)-shift-beta)<tol
    def S(z):
        return (8*(2*d-3)-(3*d-2)*z-2*(d-1)*(d-4)*t/D)/(2*A)
    def J(z):
        return (d*t+4)*mp.sqrt(t*(t+z)/(D*A))-t*(t+S(z))
    def eq(z):
        return h*h-h*S(z)+J(z)+mp.sqrt((z-h)*h*64*(d-1)*P(h)/A)
    if beta <= critical_z(d,t)+M('1e-35'):
        z,u,v,k=beta,M(0),v0,M(0)
        w=2*(S(z)-v)
        assert w<=tol and d>4
        factored=lambda x: A*x*(x-w)*(x-v)**2
    else:
        z=root(eq,beta,3)
        v=(S(z)+mp.sqrt(S(z)**2-4*J(z)))/2
        u=J(z)/v
        k=A*J(z)**2/(4*t)
        assert 0<u<1<h<v and z>beta and k>0
        factored=lambda x: A*(x-u)**2*(x-v)**2
    # Normalize the upper weight to one. For u=0 the lower weight is
    # 4 b_1^2. For u>0 the limiting optimizer has b_1=0.
    rho=(v-h)/(h-u)
    def moment(func):
        return rho*u*func(u)/(u+t)+v*func(v)/(v+t)
    c0=moment(P)
    assert c0>0 and z+shift>0
    err=max(abs(rho*(1-3*u/4)+(1-3*v/4)),
            abs((z+shift)*c0+moment(Q)))
    for x in (M(0), M(1), h, M(2), M(5)):
        H=64*(d-1)*x*(Q(x)+(z+shift)*P(x))-k*(x+t)*(3*x-4)
        err=max(err,abs(H-factored(x)))
    assert err<tol, (d,s,err)
    return [s, beta, z, beta+shift, z+shift, z-beta, u, v, err]

def data():
    result={}
    logs=[]
    for d in dims:
        c=crossing(d)
        grid=set(map(lambda a:M(str(a)),np.geomspace(.5,200,301)))
        grid.update(M(i)/20 for i in range(10,141))
        grid.update(map(M,[8,10,20,50,100,200]))
        if c:
            grid.update([c,c-M('.001'),c+M('.001')])
        rows=[point(d,s) for s in sorted(grid)]
        flat=8*(3*d*d-3*d-2-2*mp.sqrt(d*(d-2)*(3*d-4)))/(3*d-2)**2
        endpoint=point(d,M('1e9'))
        assert abs(endpoint[2]-flat)<M('2e-9')
        assert abs(endpoint[1]-light(d,M(0))[0])<M('1e-14')
        assert all((p[5]==0)==(c is not None and p[0]<=c) for p in rows)
        saved={4:'1.34551646610601',5:'1.43361237311887',6:'1.53231775709058'}
        assert abs(point(d,3)[2]-M(saved[d]))<M('1e-13')
        logs.append(f'd={d} | transition = {mp.nstr(c,20) if c else "none at finite s"} | '
                    f'flat = {float(light(d,M(0))[0]):.10f}, {float(flat):.10f} | '
                    f'points = {len(rows)} | max moment and quartic residual = '
                    f'{mp.nstr(max(row[-1] for row in rows),4)}')
        result[d]=dict(crit=float(c) if c else None,rows=rows,flat=float(flat),
                       values=np.array([[float(v) for v in row] for row in rows]).T)
    with (OUT/'ads-bounds.csv').open('w',newline='',encoding='utf-8') as f:
        cw=csv.writer(f)
        cw.writerow(['d','m_star_L','beta_light','Z_heavy','light_sup_mu2_over_mstar2',
                     'heavy_sup_mu2_over_mstar2','gap','lower_x','upper_x','max_abs_residual'])
        for d in dims:
            for row in result[d]['rows']:
                cw.writerow([d]+[mp.nstr(v,18) for v in row])
    print('\n'.join(logs))
    (OUT/'checks.txt').write_text('\n'.join(logs)+'\n',encoding='utf8')
    return result

NAVY='#19324d'
BLUE='#0b618d'
RED='#bf481f'
GAP='#67518b'
EQUAL='#354153'
GRID='#d6dee3'
DIM='#475566'
SHADE='#eaf0f2'
mpl.rcParams.update({
    'font.family':'STIXGeneral','font.size':12, 'mathtext.fontset':'stix',
    'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'path',
    'text.color':NAVY,'axes.labelcolor':NAVY,'axes.edgecolor':'#75808c',
    'xtick.color':DIM,'ytick.color':DIM,'axes.linewidth':0.75,
    'axes.spines.top':False,'axes.spines.right':False,
    'xtick.labelsize':11, 'ytick.labelsize':11, 'axes.labelsize':14,
    'legend.fontsize':12.8,'axes.titlepad':10, 'axes.titlesize':16,
    'lines.solid_capstyle':'round','path.simplify':False,'figure.dpi':140,
})

def decoration(fig,full):
    handles=[Line2D([0],[0],lw=2.25,color=BLUE),
             Line2D([0],[0],lw=2.25,ls=(0,(4.0,2.1)),color=RED),
             (Patch(facecolor=SHADE),Line2D([0],[0],lw=2.2,color=EQUAL))]
    labels=([r'Lightest graviton, $B_d^{\,1}(m_*L)$',r'Heavier graviton, $B_d^{\,*}(m_*L)$'] if full else
            [r'Lightest external graviton, $\beta_d$',r'Heavier external graviton, $Z_d$'])
    fig.legend(handles,labels+['Coincident bounds'],
               loc='upper center',bbox_to_anchor=(.529,1.006),frameon=False,
               ncol=3,columnspacing=2.5,handlelength=2.45,handletextpad=.65)

def base(ax,logaxis=True):
    ax.tick_params(which='major',length=3.4,width=.65,pad=4)
    ax.tick_params(which='minor',length=1.75,width=.45)
    ax.grid(axis='y',color=GRID,linewidth=.57,zorder=0)
    ax.set_axisbelow(True)
    if logaxis:
        ax.set_xscale('log')
        ax.set_xlim(.5,200)
        ax.xaxis.set_major_locator(FixedLocator([.5,1,2,5,10,20,50,100,200]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_: '%g'%v))
    else:
        ax.set_xlim(.5,7)
        ax.set_xticks([1,2,3,4,5,6,7])
    ax.set_xlabel(r'$m_*L$',labelpad=3)

def transition(ax,c):
    if c is not None:
        ax.axvspan(.5,c,color=SHADE,lw=0,zorder=-3)
        ax.axvline(c,color='#6a7986',lw=.95,ls=(0,(2.2,2.2)),zorder=1)

def curves(ax,s,lo,hi,c):
    left=(s<=c) if c else np.zeros(len(s),dtype=bool)
    right=(s>=c) if c else ~left
    ax.plot(s[right],lo[right],color=BLUE,lw=2.1,zorder=3)
    ax.plot(s[right],hi[right],color=RED,lw=2.12,ls=(0,(4.1,2.0)),zorder=4)
    if c:
        ax.plot(s[left],lo[left],color=EQUAL,lw=2.2,zorder=5)
        ax.plot(c,lo[left][-1],'o',color=EQUAL,ms=5.5,mec='white',mew=.9,zorder=7)

def plot(series,mode):
    # Full means the bound on mu^2/m_*^2. Shifted subtracts 2(d-1)/(m_* L)^2.
    two=mode!='paper'
    full=mode=='full'
    fig=plt.figure(figsize=(11.55,6.45 if two else 3.98),facecolor='white')
    areas=fig.add_gridspec(2 if two else 1,3,left=.076,right=.982,
           bottom=.102 if two else .166,top=.832 if two else .744,
           wspace=.224,hspace=.53 if two else 0,
           height_ratios=[1.56,1] if two else [1])
    decoration(fig,full)
    for i,d in enumerate(dims):
        p=series[d]
        s,b,z,lo,hi,gap,u,v,err=p['values']
        c=p['crit']
        ax=fig.add_subplot(areas[0,i])
        base(ax)
        ax.set_title(r'$d = %d$'%d)
        transition(ax,c)
        if full:
            ax.set_yscale('log')
            ax.set_ylim(1.21,47)
            ax.yaxis.set_major_locator(FixedLocator([1.5,2,3,5,10,20,40]))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:'%g'%v))
            ax.yaxis.set_minor_locator(NullLocator())
            if not i: ax.set_ylabel(r'$B_d^{\,1},\ B_d^{\,*}$')
            curves(ax,s,lo,hi,c)
        else:
            bounds=[(1.32,1.455),(1.41,1.545),(1.51,1.645)][i]
            ax.set_ylim(*bounds)
            ticks=[[1.34,1.37,1.40,1.43],[1.43,1.46,1.49,1.52],
                   [1.53,1.56,1.59,1.62]][i]
            ax.set_yticks(ticks)
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:.2f}'))
            if not i: ax.set_ylabel(r'$\beta_d,\ Z_d$',labelpad=6)
            curves(ax,s,b,z,c)
        if c:
            ax.annotate(f'{c:.3f}',(c,.91 if full else .955),xycoords=('data','axes fraction'),
                    xytext=(5,0),textcoords='offset points',va='top',ha='left',
                    color=EQUAL,fontsize=11.5,bbox=dict(fc='white',ec='none',pad=0.5))
        if two:
            gx=fig.add_subplot(areas[1,i])
            base(gx,False)
            transition(gx,c)
            mask=s<=7
            xx=s[mask]
            yy=gap[mask]
            gx.set_ylim((-.0012,.046) if d==4 else (-.001,.0375) if d==5 else (-.00034,.013))
            gx.set_yticks(([0,.01,.02,.03,.04] if d==4 else
                           [0,.01,.02,.03] if d==5 else [0,.004,.008,.012]))
            gx.yaxis.set_major_formatter(FuncFormatter(lambda y,_,dim=d: '0' if y==0 else f'{y:.3f}' if dim==6 else f'{y:.2f}'))
            if not i: gx.set_ylabel(r'$B_d^{\,*}-B_d^{\,1}$',labelpad=6)
            gx.fill_between(xx,yy,0,facecolor=GAP,alpha=.095,linewidth=0)
            right=(xx>=c) if c else np.ones(len(xx),dtype=bool)
            gx.plot(xx[right],yy[right],lw=2.0,color=GAP,zorder=4)
            if c:
                gx.plot([.5,c],[0,0],color=EQUAL,lw=2.1,zorder=4)
                gx.plot(c,0,'o',mec='white',color=EQUAL,mew=.8,ms=5.5,zorder=7,clip_on=False)
                gx.annotate(f'{c:.3f}',(c,.925),xycoords=('data','axes fraction'),
                           xytext=(4,0),textcoords='offset points',va='top',ha='left',
                           fontsize=11.5,color=EQUAL)
    name={'shifted':'ads-transition','paper':'ads-coefficients','full':'ads-bounds-unified'}[mode]
    fig.savefig(OUT/(name+'.pdf'),metadata={'Title':'Scalar mass bounds in AdS for d = 4, 5, 6'})
    fig.savefig(OUT/(name+'.png'),dpi=210)
    fig.savefig(OUT/(name+'-preview.png'),dpi=112)
    plt.close(fig)

def cached():
    a=np.loadtxt(OUT/'ads-bounds.csv',delimiter=',',skiprows=1)
    return {d:dict(crit=None if d==4 else float(crossing(d)),
                   values=a[a[:,0]==d,1:].T) for d in dims}

if __name__=='__main__':
    plot(data(),'full')
