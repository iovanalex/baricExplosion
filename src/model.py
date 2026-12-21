"""
Model v2 – pufuri gaussiene Lagrangiene cu:
  * vânt variabil în spațiu și timp: grilă Open-Meteo 0.5° (43–46N, 19–23.5E, la 3 h) la 10 m / 925 / 850 hPa,
    cu corecție orară lângă sursă din seria locală (10/80/925/850 m), care scade exponențial cu distanța (40 km)
  * strat limită și ploaie locale (grilă), corectate lângă sursă
  * ridicarea panașului din flotabilitate (Briggs), cu stabilitatea din T2 și T925 măsurate la sursă
  * putere termică a incendiului Q(t)=Q0·exp(-t/τ); emisia de poluant ∝ Q(t); total normalizat la 1 tonă
  * norul exploziei: tulpină 100–600 m (25%) + calotă 700–1400 m (75%), după analogia Beirut (LLNL: ~1.6 km)
Variabile de mediu: Q0 (MW, implicit 200), TAU (h, 30), HRS (96), TAG, SNAP=1
"""
import numpy as np, os, json, csv, pickle
from met import *
T925=[-0.9,-0.7,-0.4,-0.2,-0.1,-0.1,-0.1,-0.2,-0.4,-0.5,-0.5,-0.5,-0.5,-0.4,-0.2,-0.1,-0.2,-0.3,-0.5,-0.8,-0.9,-1.0,-1.0,-1.0,-0.9,-0.7,-0.2,0.1,0.5,1.0,1.3,1.5,1.6,1.8,1.9,2.0,2.3,2.8,3.5,4.2,4.7,5.3,5.7,5.9,6.1,6.1,6.1,6.1,5.8,4.8,3.5,2.6,2.4,2.5,2.8,3.4,3.9,4.4,4.4,4.0,3.7,3.3,2.8,2.4,2.2,2.1,1.8,0.9,-0.1,-1.0,-1.4,-1.6,-1.8,-1.8,-1.8,-2.0,-2.5,-3.3,-3.8,-3.8,-3.6,-3.4,-3.2,-3.0,-2.6,-2.2,-1.6,-1.2,-1.0,-0.9,-0.7,-0.3,0.1,0.3,0.2,0.0,0.0,0.3,0.9,1.3,1.4,1.5,1.5,1.6,1.6,1.9,2.3,2.7,3.3,3.7,4.3,4.9,5.8,6.8,7.7,8.4,9.2,9.7,10.2,10.5]

Q0=float(os.environ.get('Q0',200)); FLOW=float(os.environ.get('FLOW',0.0)); SIGTH=float(os.environ.get('SIGTH',0.0)); TAU=float(os.environ.get('TAU',30)); HRS=float(os.environ.get('HRS',96))
TAG=os.environ.get('TAG','central'); SNAP=os.environ.get('SNAP')=='1'

LAT0,LON0=44.650,20.250; KX=111.32*np.cos(np.radians(LAT0))*1000; KY=111.0*1000
G=np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','grid_met.npz')); GUV=G['uv']; GBLH=G['blh']; GPR=G['pr']/3.0   # mm/h
# grila: 7 lat x 10 lon
GLAT=43+0.5*np.arange(7); GLON=19+0.5*np.arange(10)
def gridval(arr, x, y, th):
    """arr: (70,35,...) ; x,y [m] vectorizat ; th ore de la 12.12 00 UTC"""
    lat=LAT0+y/KY; lon=LON0+x/KX
    fi=np.clip((lat-43)/0.5,0,5.999); fj=np.clip((lon-19)/0.5,0,8.999)
    i=fi.astype(int); j=fj.astype(int); a=fi-i; b=fj-j
    ft=np.clip(th/3.0,0,33.999); k=int(ft); c=ft-k
    def at(ii,jj): return arr[ii*10+jj,k]*(1-c)+arr[ii*10+jj,k+1]*c
    w=lambda q: q if arr.ndim==2 else q[:,None]
    return (at(i,j)*w((1-a)*(1-b))+at(i+1,j)*w(a*(1-b))+at(i,j+1)*w((1-a)*b)+at(i+1,j+1)*w(a*b))
def src(series, th):
    i=int(np.clip(np.floor(th),0,118)); f=th-i; return series[i]*(1-f)+series[i+1]*f
def uvd(ws,wd): return -ws*np.sin(np.radians(wd)), -ws*np.cos(np.radians(wd))
# serii orare la sursă (u,v) pe niveluri 10, 80, 610, 1350
SRC_UV=[uvd(np.array(a,float),np.array(b,float)) for a,b in ((WS10,WD10),(WS80,WD80),(WS925,WD925),(WS850,WD850))]
ZL=np.array([10.,80.,610.,1350.])

def wind_at(x,y,z,th):
    g=gridval(GUV,x,y,th)                     # (n,6): u10 v10 u925 v925 u850 v850
    gsrc=gridval(GUV,np.zeros(1),np.zeros(1),th)[0]
    r=np.hypot(x,y); wt=np.exp(-r/40e3)
    # profil pe grilă: 10, 610, 1350 ; 80 m prin interpolare log 10–610
    lv=[]
    for L,(su,sv) in enumerate(SRC_UV):
        sU=src(su,th); sV=src(sv,th)
        if L==0: gu,gv,gsu,gsv=g[:,0],g[:,1],gsrc[0],gsrc[1]
        elif L==1:
            f=np.log(80/10)/np.log(610/10)
            gu=g[:,0]+(g[:,2]-g[:,0])*f; gv=g[:,1]+(g[:,3]-g[:,1])*f
            gsu=gsrc[0]+(gsrc[2]-gsrc[0])*f; gsv=gsrc[1]+(gsrc[3]-gsrc[1])*f
        elif L==2: gu,gv,gsu,gsv=g[:,2],g[:,3],gsrc[2],gsrc[3]
        else: gu,gv,gsu,gsv=g[:,4],g[:,5],gsrc[4],gsrc[5]
        lv.append((gu+(sU-gsu)*wt, gv+(sV-gsv)*wt))
    zc=np.clip(z,10,1350)
    U=np.zeros_like(x); V=np.zeros_like(x)
    for k in range(3):
        m=(zc>=ZL[k])&(zc<=ZL[k+1]); f=(zc[m]-ZL[k])/(ZL[k+1]-ZL[k])
        U[m]=lv[k][0][m]*(1-f)+lv[k+1][0][m]*f; V[m]=lv[k][1][m]*(1-f)+lv[k+1][1][m]*f
    return U,V
def blh_at(x,y,th):
    g=gridval(GBLH,x,y,th); gs=gridval(GBLH,np.zeros(1),np.zeros(1),th)[0]
    wt=np.exp(-np.hypot(x,y)/40e3)
    return np.maximum(g+(src(BLH,th)-gs)*wt,30)
def pr_at(x,y,th):
    g=gridval(GPR,x,y,th); gs=gridval(GPR,np.zeros(1),np.zeros(1),th)[0]
    wt=np.exp(-np.hypot(x,y)/40e3)
    return np.maximum(g+(src(PR,th)-gs)*wt,0)

# ---------- ridicarea panașului (Briggs) ----------
def plume_rise(QMW, th):
    Tk=src(T2,th)+273.15; u=src(WS80,th); h=src(BLH,th)
    F=9.81*0.7*QMW*1e6/(np.pi*1005*1.2*Tk)      # 70% căldură convectivă
    dthdz=(src(T925,th)-src(T2,th))/613+0.0098
    # inversiune de suprafață subțire (BLH<150 m) nu se vede în T2–T925: minim 0.008 K/m
    stable = dthdz>0.005 or h<150
    if stable:
        s=9.81/Tk*max(dthdz,0.008)
        if u<1.5:                               # calm: Briggs, panaș vertical în strat stabil
            dh=5.0*F**0.25*s**-0.375; regime='calm-stabil'
        else:
            dh=min(2.6*(F/(u*s))**(1/3), 5.0*F**0.25*s**-0.375); regime='stabil'
    else:
        ue=max(u,1.5)
        xf=119*F**0.4 if F>=55 else 49*F**0.625
        dh=1.6*F**(1/3)*xf**(2/3)/ue; regime='neutru'
        dh=min(dh, max(h,100)*1.0+ (dh-max(h,100))*0.3 if dh>h else dh)   # penetrare parțială a plafonului
    return dh, F, dthdz, regime

# ---------- dispersie ----------
XG=np.logspace(0,6.3,700)
def _sig(c,x):
    a={'C':(0.11,0.08,0.0002,-0.5),'D':(0.08,0.06,0.0015,-0.5),'E':(0.06,0.03,0.0003,-1),'F':(0.04,0.016,0.0003,-1)}[c]
    return a[0]*x*(1+0.0001*x)**-0.5, a[1]*x*(1+a[2]*x)**a[3]
TAB={c:np.array(_sig(c,XG)).T for c in 'CDEF'}
def grow(s,cls,dx,k):
    out=s.copy()
    for c in 'CDEF':
        m=cls==c
        if not m.any(): continue
        tab=TAB[c][:,k]; xv=np.interp(s[m],tab,XG); out[m]=np.interp(xv+dx[m],XG,tab)
    return out

# ---------- surse ----------
T0=2+40/60; DT=60.; N=0
cap=400000
X=np.zeros(cap);Y=np.zeros(cap);Z=np.zeros(cap);SY=np.zeros(cap);SZ=np.zeros(cap);M=np.zeros(cap)
MIX=np.zeros(cap,bool);RES=np.zeros(cap,bool);TRAV=np.zeros(cap);HM=np.zeros(cap);AGE=np.zeros(cap);KIND=np.zeros(cap,int)  # 0 nor, 1 foc
def add(z,sy,sz,m,kind):
    global N
    RES[N]=False; TRAV[N]=0
    X[N]=0;Y[N]=0;Z[N]=z;SY[N]=sy;SZ[N]=sz;M[N]=m;KIND[N]=kind;N+=1
# norul exploziei: 1 t = 1e12 µg
for z in np.linspace(100,600,6): add(z,150,80,0.25e12/6,0)
for z in np.linspace(700,1400,15): add(z,300,120,0.75e12/15,0)
# incendiu: puf la 10 min, 3 sub-pufuri; masa ∝ Q(t); total = 1 t
FDT=600.; times=np.arange(T0,T0+HRS,FDT/3600)
Qt=Q0*np.exp(-(times-T0)/TAU); mass=Qt/Qt.sum()*1e12
RISE=[]
for t_,q_,m_ in zip(times,Qt,mass): RISE.append((t_,q_,m_)+plume_rise(q_,t_))
fire_i=0

# ---------- grile / ieșiri ----------
REC={  # SEPA air-quality stations (exact coordinates) + reference points
 "Surcin":(44.7924,20.272734),"Barajevo":(44.58871,20.429121),"Obrenovac Centar":(44.659478,20.204496),
 "Beograd Obrenovac":(44.6699996,20.1973316),"Obrenovac Usce":(44.629741,20.011135),"Lazarevac":(44.384113,20.265436),
 "Novi Beograd":(44.803179,20.400152),"Stari grad":(44.82112,20.459113),"Zemun Ugrinovacka":(44.849212,20.377266),
 "Pancevo":(44.870226,20.648069),"Smederevo":(44.664084,20.926729),
 "Umka":(44.678,20.310),"Mladenovac":(44.444047,20.696033),"Timisoara":(45.757,21.229),
 "Sopot":(44.519807,20.578488),"Veliki Crljeni":(44.475808,20.308914),"Kostolac":(44.71749,21.173399),
 "Vrsac":(45.114459,21.295725),"Kikinda":(45.821483,20.454008),"Indjija":(45.050172,20.081083)}
RXY={k:((v[1]-LON0)*KX,(v[0]-LAT0)*KY) for k,v in REC.items()}
SG=1000.; SX0,SX1,SY0,SY1=-80e3,160e3,-140e3,100e3
sgx=np.arange(SX0,SX1,SG)+SG/2; sgy=np.arange(SY0,SY1,SG)+SG/2
DEPS=np.zeros((len(sgy),len(sgx)),np.float64); DEPACC=[]; NP=[]
from scipy.ndimage import gaussian_filter
SBINS=np.r_[0,np.logspace(np.log10(600),np.log10(60000),14),1e9]
ex_=np.r_[sgx-SG/2,sgx[-1]+SG/2]; ey_=np.r_[sgy-SG/2,sgy[-1]+SG/2]
def binned(x,y,sy,w):
    out=np.zeros((len(sgy),len(sgx)))
    if len(x)==0: return out
    b=np.digitize(sy,SBINS)
    for k in np.unique(b):
        m=b==k
        H,_,_=np.histogram2d(y[m],x[m],bins=[ey_,ex_],weights=w[m])
        if not H.any(): continue
        sg=np.sqrt(np.mean(sy[m]**2))/SG
        out+=gaussian_filter(H,max(sg,0.6),mode='constant',truncate=3.5)/(SG*SG)
    return out
OLD=[];SF=[];SB=[];SD=[];ST=[];SBL=[];TS=[];TRAJ=[]
def ssplat(grid,x,y,sy,w):
    s=max(sy,0.6*SG); r=4*s
    i0=max(int((x-r-SX0)/SG),0); i1=min(int((x+r-SX0)/SG)+1,len(sgx))
    j0=max(int((y-r-SY0)/SG),0); j1=min(int((y+r-SY0)/SG)+1,len(sgy))
    if i0>=i1 or j0>=j1: return
    e=np.exp(-0.5*((sgy[j0:j1,None]-y)**2+(sgx[None,i0:i1]-x)**2)/s**2)/(2*np.pi*s*s)
    grid[j0:j1,i0:i1]+=w*e

def ground_factor(idx,h):
    """vectorizat: factor vertical la sol [1/m]"""
    gf=np.zeros(len(idx))
    mx=MIX[idx]; gf[mx]=1/np.maximum(HM[idx][mx],h[mx])
    nm=~mx
    z=Z[idx][nm]; sz=SZ[idx][nm]; hh=h[nm]
    ok=z<=hh
    s=np.zeros(nm.sum())
    for n in range(-2,3):
        for zz in (z+2*n*hh, -z+2*n*hh): s+=np.exp(-0.5*(zz/sz)**2)
    val=s/(np.sqrt(2*np.pi)*sz); val[~ok]=0
    gf[nm]=val
    return gf

VD=0.002
t=T0; step=0; WETD=[0,0]; DRYD=[0,0]
while t<T0+HRS-1e-9:
    while fire_i<len(times) and times[fire_i]<=t+1e-9:
        tt,q,m,dh,F,dth,reg=RISE[fire_i]
        for fz,fm in ((0.6,0.3),(1.0,0.4),(1.3,0.3)):
            add(10+dh*fz, max(dh/2,20), max(dh/4,10), m*fm*(1-FLOW), 1)
        if FLOW>0:   # 'cold' smouldering fraction: released low, no buoyant rise
            add(15., 30., 10., m*FLOW, 1)
        fire_i+=1
    idx=np.arange(N); n=N
    h=blh_at(X[:n],Y[:n],t); pr=pr_at(X[:n],Y[:n],t)
    # fumigare: stratul de amestec crește peste puf
    newmix=(~MIX[:n])&(h>=Z[:n]); MIX[:n][newmix]=True
    MIX[:n]|=newmix; HM[:n]=np.where(newmix,h,HM[:n]); HM[:n]=np.where(MIX[:n],np.maximum(HM[:n],h),HM[:n])
    # sigma_z mare în strat → amestecat
    tomix=(~MIX[:n])&(Z[:n]<=h)&(SZ[:n]>0.8*h); MIX[:n]|=tomix; HM[:n]=np.where(tomix,h,HM[:n])
    # strat rezidual: la prăbușirea stratului de amestec, partea de deasupra devine nor independent (decuplat)
    sp=np.nonzero(MIX[:n]&(h<0.5*HM[:n])&(HM[:n]>150)&(M[:n]>1e3))[0]
    if len(sp):
        k=len(sp); a_,b_=N,N+k
        if b_>len(X): raise SystemExit('capacitate depășită')
        frac=h[sp]/HM[sp]
        X[a_:b_]=X[sp];Y[a_:b_]=Y[sp];TRAV[a_:b_]=TRAV[sp];SY[a_:b_]=SY[sp];AGE[a_:b_]=AGE[sp];KIND[a_:b_]=KIND[sp]
        M[a_:b_]=M[sp]*(1-frac); Z[a_:b_]=0.5*(h[sp]+HM[sp]); SZ[a_:b_]=(HM[sp]-h[sp])/np.sqrt(12)
        MIX[a_:b_]=False; HM[a_:b_]=0; RES[a_:b_]=True
        M[sp]*=frac; HM[sp]=h[sp]
        N=b_; n=N; idx=np.arange(n)
        h=blh_at(X[:n],Y[:n],t); pr=pr_at(X[:n],Y[:n],t)
    # nor rezidual coborât de fumigație: nu mai e rezidual
    RES[:n]&=~MIX[:n]
    zw=np.where(MIX[:n],0.5*HM[:n],Z[:n])
    U,V=wind_at(X[:n],Y[:n],zw,t)
    dx=np.hypot(U,V)*DT
    X[:n]+=U*DT; Y[:n]+=V*DT; AGE[:n]+=DT
    hr=t%24; day=6.2<=hr<=15.0
    ws10=np.hypot(*wind_at(X[:n],Y[:n],np.full(n,10.),t))
    cls=np.where(day,np.where(h>800,'C','D'),np.where(h<150,np.where(ws10<2.5,'F','E'),'D'))
    coupled=MIX[:n]|(Z[:n]<=h)
    cls=np.where(coupled,cls,'E')
    TRAV[:n]+=dx
    # wind-direction uncertainty / meander: sigma_y >= SIGTH * distance travelled
    SY[:n]=np.maximum(np.maximum(grow(SY[:n],cls,dx,0),0.5*AGE[:n]),SIGTH*TRAV[:n])
    nm=~MIX[:n]; SZ[:n]=np.where(nm,grow(SZ[:n],cls,dx,1),SZ[:n])
    gf=ground_factor(idx,h)
    dd=M[:n]*(1-np.exp(-VD*gf*DT))
    lam=np.where(pr>0,8.4e-5*pr**0.79,0)
    wd=(M[:n]-dd)*(1-np.exp(-lam*DT))
    M[:n]-=dd+wd
    for k in (0,1):
        mk=KIND[:n]==k; DRYD[k]+=dd[mk].sum(); WETD[k]+=wd[mk].sum()
    if SNAP:
        dep=dd+wd; mk=(KIND[:n]==1)&(dep>0)
        DEPACC.append((X[:n][mk].copy(),Y[:n][mk].copy(),SY[:n][mk].copy(),dep[mk].copy()))
        if step%10==0:
            fld=binned(*map(np.concatenate,zip(*DEPACC))) if DEPACC else 0; DEPACC.clear()
            DEPS+=fld
    if step%10==0:
        row={'t_h':round(t-T0,3)}
        for k,(rx,ry) in RXY.items():
            d2=(rx-X[:n])**2+(ry-Y[:n])**2
            c=M[:n]*gf*np.exp(-0.5*d2/SY[:n]**2)/(2*np.pi*SY[:n]**2)
            row[f'{k}|foc']=c[KIND[:n]==1].sum(); row[f'{k}|nor']=c[KIND[:n]==0].sum()
        TS.append(row)
        if SNAP:
            g=gf>0; f1=g&(KIND[:n]==1); f0=g&(KIND[:n]==0)
            gf_=binned(X[:n][f1],Y[:n][f1],SY[:n][f1],(M[:n]*gf)[f1]); gb_=binned(X[:n][f0],Y[:n][f0],SY[:n][f0],(M[:n]*gf)[f0])
            al=~g
            SF.append(gf_.astype(np.float32));SB.append(gb_.astype(np.float32));SD.append(DEPS.copy());ST.append(t-T0)
            SBL.append(np.c_[X[:n][al],Y[:n][al],SY[:n][al],M[:n][al],Z[:n][al],KIND[:n][al],AGE[:n][al]/3600,RES[:n][al]].astype(np.float32))
            old=np.nonzero(g&(KIND[:n]==1)&(AGE[:n]>12*3600))[0]
            OLD.append(((X[old]*M[old]*gf[old]).sum()/max((M[old]*gf[old]).sum(),1e-30),(Y[old]*M[old]*gf[old]).sum()/max((M[old]*gf[old]).sum(),1e-30),(M[old]*gf[old]).sum()) if len(old) else None)
            NP.append((t-T0,n,int(RES[:n].sum())))
    if step%60==0:
        b=KIND[:n]==0; mb=M[:n][b]
        TRAJ.append((round(t-T0,2),round((X[:n][b]*mb).sum()/mb.sum()/1e3,1),round((Y[:n][b]*mb).sum()/mb.sum()/1e3,1),
                     round(MIX[:n][b].mean(),2),round(float(h[0]) if n else 0),round(mb.sum()/1e12,3)))
    t+=DT/3600; step+=1

with open(f'serii_{TAG}.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(TS[0].keys())); w.writeheader(); w.writerows(TS)
with open(f'traiectorie_{TAG}.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['t_h','x_km','y_km','fractie_coborata','BLH_sursa','masa_t']); w.writerows(TRAJ)
with open(f'ridicare_{TAG}.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['t_h_dupa_explozie','Q_MW','masa_ug','dh_m','F_m4s3','dtheta_dz_Kpm','regim','BLH_sursa_m'])
    for r in RISE: w.writerow([round(r[0]-T0,2),round(r[1],1),f'{r[2]:.3g}',round(r[3]),round(r[4]),round(r[5],4),r[6],round(src(BLH,r[0]))])
json.dump({'Q0':Q0,'TAU':TAU,'nor_dep_uscat':DRYD[0]/1e12,'nor_dep_umed':WETD[0]/1e12,
           'foc_dep_uscat':DRYD[1]/1e12,'foc_dep_umed':WETD[1]/1e12,'foc_emis_t':float(mass[:fire_i].sum()/1e12)},open(f'bilant_{TAG}.json','w'),indent=1)
if SNAP:
    np.savez_compressed(f'snap_{TAG}.npz',fire=np.array(SF),blast=np.array(SB),dep=np.array(SD),t=np.array(ST),sgx=sgx,sgy=sgy)
    pickle.dump(SBL,open(f'snapal_{TAG}.pkl','wb')); pickle.dump(OLD,open(f'snapold_{TAG}.pkl','wb')); json.dump(NP,open(f'npuf_{TAG}.json','w'))
print('gata',TAG,N)
