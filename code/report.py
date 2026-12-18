"""Build report.pdf with Python, NumPy and Matplotlib.
Run analyze.py and astigmatism.py first. This report describes the original 36-lens experiment.
"""
from pathlib import Path
import argparse
import csv
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib.figure import Figure
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Circle
from matplotlib.ticker import NullLocator
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextToPath

ROOT = Path(__file__).resolve().parent.parent
W, H = 612, 792
INK, TEAL, RUST, BLUE, PURPLE = '#142E44', '#00776E', '#B44E19', '#245C90', '#5D469B'
SLATE, GRID, PALE = '#435B70', '#CFDAE1', '#E3F3EF'
STYLE = {'font.family': 'DejaVu Sans', 'font.size': 8.5, 'figure.facecolor': 'white',
         'axes.spines.top': False, 'axes.spines.right': False, 'axes.spines.left': False,
         'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'text.color': INK,
         'xtick.color': SLATE, 'ytick.color': SLATE, 'axes.axisbelow': True,
         'xtick.major.size': 0, 'ytick.major.size': 0, 'xtick.major.pad': 5,
         'ytick.major.pad': 5, 'pdf.fonttype': 42, 'mathtext.fontset': 'dejavusans',
         'savefig.dpi': 240}
MEASURE = TextToPath()
def label(f,x,y,s,size=10,color=INK,bold=False,ha='left',serif=False,**kw):
    return f.text(x/W,1-y/H,s,ha=ha,va='center',fontsize=size,color=color,
                  fontfamily='DejaVu Serif' if serif else 'DejaVu Sans',
                  weight='bold' if bold else 'normal', **kw)

def para(f,x,y,width,s,size=10,color=INK,dy=14):
    prop = FontProperties(size=size, family='DejaVu Sans')
    line = ''
    for word in s.split():
        trial = (line + ' ' + word).strip()
        if MEASURE.get_text_width_height_descent(trial,prop,False)[0] > width:
            label(f,x,y,line,size,color)
            line=''
            y+=dy
        line=(line+' '+word).strip()
    label(f,x,y,line,size,color)
    return y

def rule(f,y,x0=42,x1=570,c=GRID,ls='-',lw=.75):
    f.add_artist(Line2D([x0/W,x1/W],[1-y/H]*2,lw=lw,ls=ls,color=c,transform=f.transFigure))

def bg(f,x,y,w,h,c):
    f.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,ec='none',fc=c,zorder=-1,transform=f.transFigure))

def page(n,section,title):
    f=Figure(figsize=(W/72,H/72))
    label(f,42,31,'MICROLENS ARRAY     /     SURFACE METROLOGY',8.1,TEAL,True)
    label(f,570,31,section.upper(),8.1,SLATE,True,'right')
    rule(f,45)
    label(f,41,76,title,20,INK,False,serif=True)
    rule(f,749)
    label(f,42,765,'780 nm     /     71 µm Gaussian radius     /     Single reflection',8.1,SLATE)
    label(f,570,765,f'{n:02d}   /   06',8.1,SLATE,True,'right')
    return f

def axes(f,x,y,w,h,grid=True):
    a=f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
    if grid: a.grid(axis='y',color=GRID,lw=.62)
    return a

def ticks(a,axis,vals,text=None):
    getattr(a,'set_'+axis+'ticks')(vals, text if text else [f'{v:g}' for v in vals])
    getattr(a,axis+'axis').set_minor_locator(NullLocator())

def stat(f,x,y,num,words):
    label(f,x,y,num,17.5,TEAL,True)
    label(f,x,y+21,words,8.5,SLATE)

def overview():
    f=page(1,'Results','Scattering from a microlens array at 780 nm')
    para(f,42,108,527,'Three of 36 lenses had estimated scatter below 100 parts per million (ppm) of reflected power. Lenses 008 and 010 combined the lowest estimates with radii of curvature close to the 40 mm target. Both merit repeat measurements.',10.5,INK,15)
    stat(f,42,174,f'{S.min():.3f} nm','Lowest band RMS height')
    stat(f,218,174,f'{L.min():.1f} ppm','Lowest scatter estimate')
    stat(f,400,174,f'{np.median(L):,.0f} ppm','Median scatter estimate')
    rule(f,214)
    label(f,42,234,'Estimated single-reflection scatter by lens index',11.8,INK,True)
    a=axes(f,105,257,461,150)
    a.set(xlim=(.4,36.6),yscale='log',ylim=(32,1.4e6),ylabel='Scatter (ppm)')
    ticks(a,'y',[100,1000,1e4,1e5,1e6],['100','1,000','10,000','100,000','1,000,000'])
    indexes=[1,3,6,8,10,12,15,18,21,24,27,30,33,36]
    ticks(a,'x',indexes,[f'{i:03d}' for i in indexes])
    a.axhspan(32,100,color=PALE)
    a.axhline(100,ls='--',color=TEAL,lw=.8)
    for i,l in zip(D['scan'],L):
        a.plot(i,l,marker='D' if l < 100 else 'o',color=TEAL if l<100 else BLUE,
               ms=5.5,mec='white',mew=.6)
    a.text(36,57,'Below 100 ppm',color=TEAL,ha='right',va='center',size=8.3)
    para(f,42,445,528,'Each point represents the central lens in a separate height map. The vertical axis is logarithmic. The model uses surface periods of 1.714 to 71 µm, after removal of tilt and best-fit curvature.',9,SLATE,12.6)
    rule(f,478)
    label(f,42,498,'Distribution across lenses',11.2,INK,True)
    label(f,335,498,'Lowest estimates',11.2,INK,True)
    a=axes(f,71,521,230,98)
    bins=np.logspace(1,6,6)
    counts,_=np.histogram(L,bins)
    a.set(xscale='log',xlim=(10,1e6),ylim=(0,12),ylabel='Lenses')
    ticks(a,'y',[0,5,10])
    ticks(a,'x',bins,['10','100','1k','10k','100k','1M'])
    a.bar(bins[:-1],counts,width=np.diff(bins),align='edge',color=[TEAL]+[BLUE]*4,edgecolor='white',lw=.9)
    for x,n in zip(np.sqrt(bins[1:]*bins[:-1]),counts):a.text(x,n+.32,str(n),ha='center',weight='bold',size=8.4)
    a.set_xlabel('Scatter (ppm, log scale)')
    cols=[335,439,505,567]
    for j,(x,text) in enumerate(zip(cols,['Lens','RMS (nm)','ppm','R (mm)'])):
        label(f,x,526,text,8.4,SLATE,True,'left' if j==0 else 'right')
    rule(f,538,335,570)
    for rank,k in enumerate(np.argsort(L)[:3]):
        for j,(x,text) in enumerate(zip(cols,[f'{k+1:03d}',f'{S[k]:.3f}',f'{L[k]:.1f}',f'{D["roc_165_mm"][k]:.2f}'])):
            label(f,x,552+20*rank,text,10,TEAL if j==0 else INK,j==0,'left' if j==0 else 'right')
    rule(f,605,335,570)
    para(f,335,621,236,'R is the fitted radius of curvature within 165 µm of the lens center.',8.8,SLATE,12)
    rule(f,667)
    label(f,42,686,'What the measurement can resolve',10.7,RUST,True)
    para(f,42,705,526,'Sampling excludes periods below 1.714 µm. The reported values estimate scatter within the measured band. Confirm the best candidates with finer surface scans and a direct optical scatter measurement before setting an absolute loss specification.',9.7,INK,13.5)
    return f

def profiles():
    f=page(2,'Surface comparison','A 20 µm ripple distinguishes lens 001')
    para(f,42,109,528,'The central region of lens 008 has a smooth, slowly varying residual. Lens 001 shows repeated horizontal ridges. Both maps use the same color scale and retain the full range of residual heights within the displayed area.',10.3,INK,14.5)
    res=D['residual_nm']
    dx=float(D['dx'])
    profiles=[]
    for col,(k,c) in enumerate([(7,TEAL),(0,RUST)]):
        px=63+264*col
        label(f,px,172,f'Lens {k+1:03d}',12,c,True)
        label(f,px+203,172,f'{S[k]:.3f} nm band RMS',8.6,SLATE,False,'right')
        a=axes(f,px,190,203,203,False)
        cx,cy=D['cx_px'][k],D['cy_px'][k]
        ext=(np.array([219.5,779.5,779.5,219.5])-[cx,cx,cy,cy])*dx
        x=(np.arange(220,780)-cx)*dx
        y=(np.arange(220,780)-cy)*dx
        z=res[k]
        assert np.max(abs(z[np.ix_(abs(y)<121,abs(x)<121)])) <= 100
        im=a.imshow(z,extent=ext,origin='upper',interpolation='nearest',cmap='RdBu_r',vmin=-100,vmax=100)
        a.add_patch(Circle((0,0),71,ec=INK,fc='none',lw=1,ls='--'))
        a.set(xlim=(-120,120),ylim=(120,-120))
        ticks(a,'x',[-100,-50,0,50,100])
        ticks(a,'y',[-100,-50,0,50,100])
        a.set_xlabel('x (µm)')
        if col==0:a.set_ylabel('y (µm)')
        profiles.append((y,z[:,np.argmin(abs(x))],c,k))
    cax=axes(f,547,190,7,203,False)
    cb=f.colorbar(im,cax=cax,ticks=[-100,-50,0,50,100])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7.3,pad=3)
    label(f,551,178,'nm',7.8,SLATE,False,'center')
    para(f,42,443,527,'Color shows height relative to the fitted paraboloid. The dashed circle marks the 71 µm beam radius. These maps include long-period figure error, so their full height range exceeds the band RMS.',9,SLATE,12.5)
    rule(f,475)
    label(f,42,495,'Vertical sections through the lens centers',11.5,INK,True)
    for x,c,tag in [(415,TEAL,'008'),(501,RUST,'001')]:
        rule(f,495,x,x+22,c,'-',1.8)
        label(f,x+28,495,tag,8.5,c,True)
    a=axes(f,93,517,470,110)
    for y,z,c,k in reversed(profiles):a.plot(y,z,lw=1.25,color=c)
    a.set(xlim=(-120,120),ylim=(-106,106),xlabel='y (µm)',ylabel='Residual height (nm)')
    ticks(a,'y',[-100,-50,0,50,100])
    ticks(a,'x',[-120,-80,-40,0,40,80,120])
    para(f,42,672,527,'Each line follows the sampled column nearest x = 0, without smoothing. Periods of 17 to 23 µm account for 83.7% of the band variance in 001, compared with 2.1% in 008. Lenses 002, 005 and 006 also concentrate over 85% of their band variance in this interval.',9.7,INK,13.6)
    para(f,42,723,528,'A periodic pattern can diffract light into discrete orders. Treat the high-loss estimates as approximate.',9.1,RUST)
    return f

def spectra():
    f=page(3,'Spatial spectrum','The cutoff changes the loss estimate')
    para(f,42,107,528,'The cumulative root-mean-square (RMS) height integrates variance from the shortest resolved period up to P. The main comparison ends at P = 71 µm. Extending the integral to 142 µm reveals longer-period structure under the same illumination.',10.2,INK,14.4)
    marks=[(1,RUST,'-'),(8,TEAL,'-'),(10,PURPLE,'--'),(22,BLUE,'-.')]
    for j,(n,c,ls) in enumerate(marks):
        x=45+j*89
        rule(f,166,x,x+30,c,ls,1.8)
        label(f,x+38,166,f'{n:03d}',8.8,c,True)
    rule(f,166,418,448,'#92A4B3')
    label(f,457,166,'Other 32 lenses',8.6,SLATE)
    X,Y=D['period_um'],D['rms_nm']
    a=axes(f,94,189,466,154)
    a.set_yscale('symlog',linthresh=.01,linscale=.55)
    a.set(xscale='log',xlim=(.39,148),ylim=(0,150),ylabel='Cumulative RMS (nm)',xlabel='Upper spatial period P (µm)')
    ticks(a,'y',[0,.01,.1,1,10,100])
    ticks(a,'x',[.39,.78,1.714,3,5,10,20,40,71,142])
    a.axvspan(.39,X[0],color='#EFF2F4')
    a.axvspan(71,148,color='#E9F2F7')
    a.axvline(71,lw=.9,ls='--',color=SLATE)
    a.text(.82,.6,'Unresolved',size=8.6,color=SLATE,ha='center')
    a.text(.82,.21,'0.39 to 1.714 µm',size=7.8,color=SLATE,ha='center')
    m=X<=71
    b=axes(f,94,427,466,108)
    b.set(xlim=(X[0],71),ylim=(-2,103),ylabel='Cumulative variance',xlabel='Upper spatial period P (µm)')
    ticks(b,'x',[1.714,10,20,30,40,50,60,71])
    ticks(b,'y',[0,25,50,75,100],[f'{k}%' for k in range(0,101,25)])
    for ax in (a,b):ax.axvspan(17,23,color='#F9E9DA')
    for n,c,ls in [(j,'#ADBDC9','-') for j in range(1,37) if j not in [r[0] for r in marks]]+marks:
        lw=.54 if c=='#ADBDC9' else 1.6
        a.plot(X,Y[n-1],color=c,ls=ls,lw=lw)
        b.plot(X[m],100*(Y[n-1,m]/S[n-1])**2,color=c,ls=ls,lw=lw)
    para(f,42,386,528,'The upper axes are logarithmic except below 0.01 nm, where RMS is linear. The lower plot shows the cumulative distribution function (CDF) of variance in the 1.714 to 71 µm band. Shading marks 17 to 23 µm.',8.95,SLATE,12.8)
    rule(f,579)
    label(f,42,599,'Sensitivity to the analysis band and beam position',11.7,INK,True)
    para(f,42,620,528,'Periods of 50 to 71 µm account for 72% of band variance in 008 and 81% in 010. Extending the cutoff to 142 µm raises RMS from 0.493 to 3.10 nm for 008 and from 0.502 to 6.06 nm for 010.',9.75,INK,13.4)
    para(f,42,662,528,'With the original 71 µm cutoff, moving the beam by 10 µm along either axis gives overlapping RMS ranges for these two lenses. The small difference between them does not establish a reproducible ranking. Repeat scans would test whether the difference persists.',9.75,INK,13.4)
    return f

def mode():
    f=page(4,'Surface figure and mode overlap','Why lens 022 gives the closest mode match')
    para(f,42,107,528,'Lenses 008 and 010 are smooth over short distances, but their curvature differs along perpendicular axes. That difference produces a saddle-shaped residual after fitting one radius. Lens 022 has less of this astigmatic shape.',10.1,INK,14.1)
    for col,k in enumerate([7,9,21]):
        dx=float(D['dx'])
        cx,cy=D['cx_px'][k],D['cy_px'][k]
        ext=(np.array([219.5,779.5,779.5,219.5])-[cx,cx,cy,cy])*dx
        x=(np.arange(220,780)[None,:]-cx)*dx
        y=(np.arange(220,780)[:,None]-cy)*dx
        q=AST[k]
        ast=float(q['coeff_x2_minus_y2_nm_per_um2'])*(x**2-y**2)+float(q['coeff_2xy_nm_per_um2'])*2*x*y
        xx=123+136*col
        label(f,xx+57,162,f'Lens {k+1:03d}',10.2,INK,True,'center')
        for row,Z in enumerate([D['residual_nm'][k],ast]):
            assert np.max(abs(Z[(abs(x)<=91)&(abs(y)<=91)]))<=30
            a=axes(f,xx,175+row*121,114,114,False)
            im=a.imshow(Z,extent=ext,cmap='RdBu_r',vmin=-30,vmax=30,origin='upper',interpolation='nearest')
            a.add_patch(Circle((0,0),71,fc='none',ec=INK,lw=.7,ls='--'))
            a.set(xlim=(-90,90),ylim=(90,-90))
            a.axis('off')
        label(f,xx+57,424,f'{float(q["fraction_of_variance"]):.1%} of variance',8.8,TEAL,True,'center')
    label(f,42,220,'Measured',8.9,INK,True)
    label(f,42,232,'residual',8.9,INK,True)
    label(f,42,350,'Astigmatic',8.9,INK,True)
    label(f,42,362,'component',8.9,INK,True)
    cax=axes(f,529,247,8,119,False)
    cb=f.colorbar(im,cax=cax,ticks=[-30,-15,0,15,30])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=8,pad=4)
    label(f,533,234,'nm',8.4,SLATE,False,'center')
    para(f,42,447,528,'Each field spans 180 × 180 µm. Dashed circles mark the 71 µm beam radius. A weighted fit of x² − y² and 2xy to the full residual gives the percentage of its variance explained by astigmatism. These terms remain in the reported scatter and mode estimates.',9.1,SLATE,12.6)
    rule(f,490)
    label(f,42,509,'Two criteria for selecting a lens',11.6,INK,True)
    a=axes(f,91,535,247,139)
    M=D['fixed40_mode_mismatch_ppm']/1e4
    a.set(xscale='log',yscale='log',xlim=(36,1.35e6),ylim=(.32,135),
          ylabel='Mode mismatch (%)',xlabel='Band-limited scatter (ppm)')
    ticks(a,'x',[100,1e3,1e4,1e5,1e6],['100','1k','10k','100k','1M'])
    ticks(a,'y',[.5,1,3,10,30,100])
    a.scatter(L,M,color='#8497A7',s=16,edgecolor='white',lw=.4)
    for i,xy,col in [(8,(6,3),TEAL),(10,(6,-5),PURPLE),(22,(6,0),BLUE),(24,(-23,-5),INK)]:
        a.plot(L[i-1],M[i-1],marker='D',ms=5.4,mec='white',mew=.5,color=col)
        a.annotate(f'{i:03d}',(L[i-1],M[i-1]),xytext=xy,textcoords='offset points',size=8,color=col,weight='bold')
    label(f,365,543,'Short-period scatter',9.8,TEAL,True)
    para(f,365,561,205,'Lenses 008 and 010 lead on scatter. The 71 µm cutoff excludes most of the broad saddle pattern visible above.',9.35,INK,12.4)
    label(f,365,627,'40 mm target radius',9.8,BLUE,True)
    para(f,365,645,205,'The full reflected field includes errors at longer periods. Lens 022 has the lowest predicted power outside the target mode, followed by 024.',9.35,INK,12.4)
    label(f,42,727,'Both axes use logarithmic scales. The lower left indicates low scatter and low mismatch.',8.7,SLATE)
    return f

def method():
    f=page(5,'Methods and limitations','From measured height to reflected power')
    def block(y,title,s):
        label(f,42,y,title,11.2,TEAL,True)
        return para(f,42,y+19,527,s,9.45,INK,12.7)
    block(111,'Surface geometry and illumination',
          'Each interferometric map contains 1,000 × 1,000 height samples at 0.85685 µm spacing. The array fundamental at a 420 µm pitch locates the central lens. Within the 420 µm aperture, the analysis removes piston, tilt and an isotropic quadratic term by weighted least squares. Astigmatism remains. The field u varies as exp(−r²/w²), with w = 71 µm (1/e² intensity radius), and tapers to zero over the outer 20 µm of the aperture. The normalized intensity weights are u², with Σu² = 1.')
    block(211,'Gaussian-weighted spatial spectrum',
          'For residual height h, the two-dimensional Fourier power of u h integrates to Σu²h². Integrating over an annulus gives the cumulative variance below, with frequency f in cycles/µm. The calculation uses a disk integral of the autocorrelation. A zero-padded 2,048 × 2,048 Fourier calculation with fractional edge cells agreed to within 0.62% in band RMS across the array.')
    label(f,306,300,r'$\sigma^2(P) = \int_{1/P \,\leq\, |\mathbf{f}| \,\leq\, 0.58353} |\mathcal{F}\{uh\}(\mathbf{f})|^2\,d^2\mathbf{f}, \qquad F(P) = \sigma^2(P)/\sigma^2(71\,\mathrm{\mu m})$',11.1,INK,False,'center')
    block(331,'Band-limited scatter and mode mismatch',
          'At near-normal incidence the rough-surface model [1] estimates L as a fraction of reflected power. It assumes Gaussian height statistics and is less reliable for strong periodic relief. The second expression, M, gives the scalar power outside a reference Gaussian using all sampled scales. Both use λ = 780 nm. Their frequency content overlaps, so adding L to M would count some errors twice.')
    label(f,306,417,r'$L=1-\exp\!\left[-(4\pi \sigma(71\,\mathrm{\mu m})/\lambda)^2\right],\qquad M=1-\left|\sum_j u_j^2\,\exp(i\,4\pi h_j/\lambda)\right|^2$',11.1,INK,False,'center')
    para(f,42,447,528,'For a fixed 40 mm target, only piston and tilt are refitted. Lens 022 gives the lowest mismatch (0.617%), followed by 024 (0.646%) and 008 (0.886%). Allowing the local quadratic term to vary reduces the mismatch of 022 to 0.423%. Neither calculation includes absorption, coating losses or cavity propagation.',9.45,INK,12.7)
    block(512,'Measurement limits and next tests',
          'The requested λ/2 cutoff is 0.390 µm. The sampling limit is 1.714 µm. At normal incidence in air, first-order propagating scatter extends to a frequency of 1/λ [2], leaving periods from 0.780 to 1.714 µm unmeasured. The analysis does not extrapolate into this gap or correct for instrument transfer and noise. Repeat higher-resolution scans of 008, 010 and 022 and verify scatter at 780 nm before inferring a process improvement.')
    rule(f,615)
    label(f,42,633,'References and software',10.2,INK,True)
    refs=[('1','J. E. Harvey & N. Choi (2012). Domain of validity of the equation for total integrated scatter (TIS).','Proc. SPIE 8495, 849502.','10.1117/12.930566'),
          ('2','M. G. Dittman (2006). K-correlation power spectral density & surface scatter model.','Proc. SPIE 6291, 62910R, eqs. 8 and 9.','10.1117/12.678320'),
          ('3','T. Kassis, V. Agarwal, Y. He, D. Patel & A. M. Brueckner (2026). Scientific Agent Skills.','Figure preparation guidance.','10.48550/arXiv.2609.00065')]
    for j,(ref,t,p,doi) in enumerate(refs):
        label(f,42,653+32*j,'['+ref+']',8.1,TEAL,True)
        label(f,61,653+32*j,t,8.25,SLATE)
        label(f,61,665+32*j,p+'    doi.org/'+doi,8.25,BLUE,url='https://doi.org/'+doi)
    return f

def measurements():
    f=page(6,'Per-lens data','Measurements and estimates by lens')
    para(f,42,106,528,'The 71 µm band ends at the beam radius. The offset range covers five beam positions, including the center and ±10 µm along each axis. These ranges measure sensitivity to alignment. Repeatability remains unknown.',9.5,INK,13.3)
    cols=[46,147,226,317,391,466,566]
    names=['Lens','Band RMS','Scatter','Offset RMS','R, 165 µm','Local R','Mismatch']
    units=['index','nm','ppm','nm','mm','mm','40 mm target']
    for j,x in enumerate(cols):
        ha='right' if j else 'left'
        label(f,x,153,names[j],8.65,INK,True,ha)
        label(f,x,166,units[j],8.05,SLATE,False,ha)
    rule(f,176)
    for k in range(36):
        y=186+13.39*k
        if k%2==0 or L[k]<100: bg(f,42,y-6.7,528,13.39,PALE if L[k]<100 else '#F0F5F7')
        cells=[f'{k+1:03d}',f'{S[k]:.3f}',f'{L[k]:,.1f}',f'{D["shift_min_nm"][k]:.3f} - {D["shift_max_nm"][k]:.3f}',
               f'{D["roc_165_mm"][k]:.2f}',f'{D["roc_gaussian_mm"][k]:.2f}',f'{D["fixed40_mode_mismatch_ppm"][k]/10000:.3f}%']
        for j,(x,s) in enumerate(zip(cols,cells)):
            hi=L[k]<100 and j<=2
            label(f,x,y,s,8.45,TEAL if hi else INK,hi or j==0,'right' if j else 'left')
    rule(f,665)
    para(f,42,682,528,'R is the radius of curvature from an equal-weight fit out to 165 µm. The local fit uses Gaussian intensity weights. Across all 36 lenses, median radii were 39.44, 41.29 and 42.50 mm for equal-weight fits out to 100, 165 and 210 µm, respectively.',9.25,SLATE,12.5)
    label(f,42,726,'Highlighted rows have estimates below 100 ppm. Displayed precision does not imply measurement accuracy.',8.45,TEAL)
    return f

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--input',type=Path,default=ROOT/'data'/'spectra.npz')
    cli.add_argument('--output',type=Path,default=ROOT/'report.pdf')
    args=cli.parse_args()
    with np.load(args.input) as src:
        D={k:src[k] for k in src.files}
    with args.input.with_name('astigmatism.csv').open(encoding='utf-8-sig') as stream:
        AST=list(csv.DictReader(stream))
    assert [int(a['scan']) for a in AST]==list(range(1,37))
    S,L=D['rms_71_nm'],D['loss_71_ppm']
    assert np.array_equal(np.arange(1,37),D['scan'])
    assert np.allclose(-np.expm1(-(4*np.pi*S/780)**2)*1e6,L)
    assert np.allclose([S[7],S[9],S[21],S[0],np.median(L)],[.492584,.502087,2.5342,34.2123,3382.188],atol=.0001), 'Review narrative for changed inputs'
    assert np.array_equal(np.histogram(L,np.logspace(1,6,6))[0],[3,10,9,10,4])
    docinfo={'Title':'Scattering from a microlens array at 780 nm',
             'Subject':'Gaussian-weighted topography, single-reflection scatter and mode overlap',
             'Author':'Surface metrology analysis','CreationDate':None,'ModDate':None}
    with mpl.rc_context(STYLE),PdfPages(args.output,metadata=docinfo) as pdf:
        for make in (overview,profiles,spectra,mode,method,measurements):
            fig=make()
            pdf.savefig(fig,dpi=240)
            fig.clear()

