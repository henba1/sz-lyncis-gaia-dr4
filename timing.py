"""SZ Lyn: orbit size from the pulsation as a clock, with Gaia G photometry and TESS.
(1) TESS alone: the pulsation frequency measured inside each sector is Doppler shifted, which gives K1 directly.
(2) Gaia G transits plus TESS phases: light-travel-time orbit, a1 sin i."""
import csv,glob,numpy as np
from scipy.optimize import least_squares
from astropy.io import fits
D='data/'; C=299792.458; AU=149597870.7; F0=8.296324; T0=2458600.; rng=np.random.default_rng(1)
SH=dict(P=1176.344,e=.20717,w=93.473,T=2457936.875-345.779)
def nu(t,P,e,w,T):
    M=2*np.pi*(t-T)/P; E=M+e*np.sin(M)
    for _ in range(30): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
def z(t,P,e,w,T): n=nu(t,P,e,w,T); return (1-e*e)/(1+e*np.cos(n))*np.sin(n+np.radians(w))*AU/C/86400      # light time (d) per au of a1 sin i
def vr(t,P,e,w,T): n=nu(t,P,e,w,T); return np.cos(n+np.radians(w))+e*np.cos(np.radians(w))                 # velocity / K1
def har(p,n): return np.stack([g(2*np.pi*k*p) for k in range(1,n+1) for g in(np.cos,np.sin)],1)
S=[]
for f in sorted(glob.glob(D+'tess/*.fits')):
    d=fits.open(f)[1].data; k=(d['QUALITY']==0)&np.isfinite(d['SAP_FLUX'])&np.isfinite(d['TIME'])&(d['SAP_FLUX']>0); t=d['TIME'][k].astype(float)+2457000; y=d['SAP_FLUX'][k].astype(float); y/=np.median(y)
    tm=(t.min()+t.max())/2; half=t>tm; nb=16 if len(t)>5000 else 8
    def fr(t,y):
        tr=np.stack([((t-tm)/13)**j*(1 if s is None else (t<tm)==s) for s in(True,False) for j in range(4)],1)
        def r(x,full=False):
            A=np.c_[har(x[0]*1e-3*(t-tm)+F0*(t-tm),10),tr]; q,*_=np.linalg.lstsq(A,y,rcond=None); return (y-A@q,q) if full else y-A@q
        s=least_squares(r,[0.],x_scale=.01); return F0+s.x[0]*1e-3,r(s.x,True)
    ff,(r,q)=fr(t,y); ok=abs(r)<5*r.std(); ff,(r,q)=fr(t[ok],y[ok]); t,y=t[ok],y[ok]
    day=np.floor(t/1.); ud=np.unique(day); jk=[fr(t[~np.isin(day,g)],y[~np.isin(day,g)])[0] for g in np.array_split(ud,6)]; se=np.sqrt(5/6*((np.array(jk)-np.mean(jk))**2).sum())
    S.append((t.mean(),ff,se,np.arctan2(q[1],q[0])/2/np.pi,tm)); print(f.split('/')[-1][:45],'mid %.2f f %.6f +- %.6f'%(tm,ff,se),'rms %.2e n %d'%(r.std(),len(t)))
S=np.array(S)
def kt(o,s=S[:,1]):   # f_obs=f0(1-K v/c)
    W=1/S[:,2]; A=np.c_[np.ones(3),-F0*np.array([vr(np.linspace(m-12,m+12,49),**o).mean() for m in S[:,4]])/C]; q,*_=np.linalg.lstsq(A*W[:,None],s*W,rcond=None); r=(s-A@q)*W; return q[0],q[1],(r**2).sum()
f0,K,c=kt(SH); mc=[kt(dict(P=rng.normal(1176.34,2.83),e=rng.normal(.2072,.0131),w=93.47,T=SH['T']+rng.normal(0,6)),rng.normal(S[:,1],S[:,2]))[1] for _ in range(300)]
asi=lambda K:K*1176.344*86400*np.sqrt(1-.20717**2)/2/np.pi/AU
print('(1) TESS frequencies only: K1 %.2f +- %.2f km/s, chi2 %.2f for 1 dof -> a1 sin i %.3f au'%(K,np.std(mc),c,asi(K)))
R=[r for r in csv.DictReader(open(D+'gaia_epoch_photometry.csv')) if r['g_mag'] not in('','NaN')]
tg=np.array([float(r['g_obs_time']) for r in R])+2455197.5; tg=tg-1.550519768e-8*(tg-2443144.5003725)-6.55e-5/86400; mg=np.array([float(r['g_mag']) for r in R]); fl=10**(-.4*(mg-np.median(mg)))
def joint(free,nh,idx=None,fix=None,tess=True,quad=False,st=1e-4):
    idx=np.arange(len(tg)) if idx is None else idx; names=list(free)
    def r(x,raw=False):
        a=x[1] if fix is None else fix; o=dict(SH); o.update({n:SH[n]+x[4+i]*{'P':10,'e':.05,'w':10,'T':20}[n] for i,n in enumerate(names)}); f=F0+x[0]*1e-5; Q=x[3]*1e-9*quad
        ph=lambda t:f*(t-a*z(t,**o)-T0)+Q*(t-T0)**2
        A=np.c_[np.ones(len(idx)),har(ph(tg[idx]),nh)]; q,*_=np.linalg.lstsq(A,fl[idx],rcond=None); g=(fl[idx]-A@q)/.0035
        if not tess: return np.r_[g,0*x]
        pg=np.arctan2(q[2],q[1])/2/np.pi; d=S[:,3]-(pg+x[2]*.01-ph(S[:,4])); d=(d+.5)%1-.5      # flux max phase: cos(2pi(f(t-tm)-phi))
        return np.r_[g,d/st,(0 if quad else x[3]),(0 if fix is None else x[1]-1)]
    b=min((least_squares(r,[d,1.,0,0]+[0.]*len(names),max_nfev=200) for d in(-2,-1,0,1,2)),key=lambda s:s.cost); return b
for lab,kw in(('Gaia only, DR4 shape',dict(free='',tess=False)),('Gaia+TESS, DR4 shape',dict(free='')),('Gaia+TESS, P T free',dict(free='PT')),('Gaia+TESS, P e w T free',dict(free='PewT'))):
    for nh in(7,9):
        b=joint(nh=nh,**kw); h=joint(nh=nh,fix=1.127,**kw); n=len(tg)-2*nh-1-1-len(kw['free']); s2=max(2*b.cost/n,1)
        bs=[joint(nh=nh,idx=rng.integers(0,len(tg),len(tg)),**kw).x[1] for _ in range(12)] if nh==7 else [np.nan]
        print('(2) %-24s nh %d: a1 sin i %.4f au, resampling +- %.4f, chi2 %.1f (about %d dof); with 1.127 au chi2 rises by %.1f'%(lab,nh,b.x[1],np.std(bs),2*b.cost,n,2*(h.cost-b.cost)/s2),'P %.1f'%(1176.344+10*b.x[4]) if 'P' in kw['free'] else '',flush=True)
