"""
Transport pe râu, numeric (advecție–dispersie 1D, volume finite), sincronizat cu harta.
Sursa A: scurgere directă de la fabrică (apa de stingere / spălare), 1 tonă în total,
          eliberată proporțional cu intensitatea focului Q(t) (aceeași formă ca la aer).
Sursa B: depunere atmosferică pe luciul apei (din modelul de aer, per 1 t emisă în aer).
Hidraulică scenariu central: Sava Q=1080 m³/s, W=300 m, h=6 m; Dunăre Q=2700 m³/s, W=750 m, h=10 m (GloFAS + estimări).
"""
import numpy as np, pandas as pd
LAT0,LON0=44.650,20.250; KX=111.32*np.cos(np.radians(LAT0)); KY=111.0
xy=lambda la,lo:((lo-LON0)*KX,(la-LAT0)*KY)
SAVA=[(44.66,20.26),(44.69,20.31),(44.74,20.36),(44.79,20.41),(44.825,20.447)]
DUN=[(44.825,20.447),(44.84,20.55),(44.86,20.64),(44.80,20.75),(44.70,20.88),(44.665,20.93),(44.72,21.05),(44.78,21.20),
     (44.82,21.33),(44.81,21.40),(44.72,21.55),(44.66,21.68),(44.62,21.90),(44.55,22.10)]
def resample(line, real_len_km, real_len_part=None):
    p=np.array([xy(*q) for q in line]); seg=np.hypot(*np.diff(p,axis=0).T); cum=np.r_[0,np.cumsum(seg)]
    return p,cum
ps,cs=resample(SAVA,32); pd_,cd=resample(DUN,0)
# scalare la km reali: Sava Barič→confluență 32 km; Dunăre confluență→Baziaș 95 km (Baziaș = punctul 9)
fs=32/cs[-1]; fd=95/cd[9]
DX=500.
Ls=32e3; Ld=cd[-1]*fd*1e3
ns=int(Ls/DX); nd=int(Ld/DX)
Qs,Ws,hs=1080,300,6; Qd,Wd,hd=2700,750,10
As,Ad=Ws*hs,Wd*hd; Us,Ud=Qs/As,Qd/Ad
def DL(U,W,h): us=0.07*U; return 0.011*U**2*W**2/(h*us)
Ds,Dd=DL(Us,Ws,hs),DL(Ud,Wd,hd)
# poziții pe hartă ale celulelor
def cellxy(p,cum,f,n):
    s=(np.arange(n)+0.5)*DX/1e3/f
    return np.interp(s,cum,p[:,0]),np.interp(s,cum,p[:,1])
SX,SY=cellxy(ps,cs,fs,ns); DXc,DYc=cellxy(pd_,cd,fd,nd)

r=pd.read_csv('ridicare_central.csv'); src_t=r.t_h_dupa_explozie.values; src_m=r.masa_ug.values/r.masa_ug.sum()*1e12  # µg, 1 t total
z=np.load('snap_central.npz'); T=z['t']; DEP=z['dep']; sgx=z['sgx']/1e3; sgy=z['sgy']/1e3
def depval(field,x,y):
    i=np.clip(((x-sgx[0])/1.0).astype(int),0,len(sgx)-1); j=np.clip(((y-sgy[0])/1.0).astype(int),0,len(sgy)-1)
    return field[j,i]
dt=30.; cS=np.zeros(ns); cD=np.zeros(nd); cSb=np.zeros(ns); cDb=np.zeros(nd)
out=[];outb=[]; k=0; t=0.; dep_prev_s=np.zeros(ns); dep_prev_d=np.zeros(nd)
def step(c,U,D,inflow_c):
    # upwind + difuzie, condiție la limita amonte inflow_c
    ca=np.r_[inflow_c,c]; adv=-U*(ca[1:]-ca[:-1])/DX
    cp=np.r_[c[0] if inflow_c==0 else inflow_c,c,c[-1]]
    dif=D*(cp[2:]-2*cp[1:-1]+cp[:-2])/DX**2
    return c+dt*(adv+dif)
tot_dep_river=0.
while t<=T[-1]*3600+1:
    th=t/3600
    # sursa A: în prima celulă a Savei
    m=np.interp(th,src_t,src_m)/600*dt          # µg în dt (src_m e la 10 min)
    cS[0]+=m/(As*DX)/1000                       # µg/L
    cS=step(cS,Us,Ds,0.);
    cin=cS[-1]*Qs/Qd                            # amestec la confluență (medie pe secțiune)
    cD=step(cD,Ud,Dd,cin)
    # sursa B: depunere pe luciul apei (diferența de depunere cumulată între instantanee)
    if k<len(T) and th>=T[k]:
        ds=depval(DEP[k],SX,SY); dd=depval(DEP[k],DXc,DYc)   # µg/m² per t emisă în aer
        cSb+=(ds-dep_prev_s)*Ws*DX/(As*DX)/1000; cDb+=(dd-dep_prev_d)*Wd*DX/(Ad*DX)/1000
        tot_dep_river+=((ds-dep_prev_s)*Ws*DX).sum()+((dd-dep_prev_d)*Wd*DX).sum()
        dep_prev_s,dep_prev_d=ds,dd
        out.append(np.r_[cS,cD].copy()); outb.append(np.r_[cSb,cDb].copy()); k+=1
    cSb=step(cSb,Us,Ds,0.); cDb=step(cDb,Ud,Dd,cSb[-1]*Qs/Qd)
    t+=dt
out=np.array(out); outb=np.array(outb)
pos=np.r_[np.arange(ns)*DX, Ls+np.arange(nd)*DX]/1e3
np.savez('river_central.npz',C=out,Cb=outb,x=np.r_[SX,DXc],y=np.r_[SY,DYc],km=pos,T=T[:len(out)])
print('celule',ns,nd,'U',round(Us,2),round(Ud,2),'D',round(Ds),round(Dd))
print('max C scurgere (µg/L per t):',out.max(),' max C din depunere (µg/L per t aer):',outb.max())
mass=lambda c,A: (c*A*DX*1000).sum()
print('fracție din emisia în aer depusă pe râuri:',tot_dep_river/1e12)
for name,km in [('Makiš',12),('confluență',32),('Pančevo',48),('Smederevo',86),('Baziaș',127)]:
    i=np.argmin(abs(pos-km)); c=out[:,i]; j=c.argmax()
    print(f'{name:11s} km {km:3d}: vârf {c.max():.4f} µg/L per t la +{T[j]:.1f} h ; depunere: {outb[:,i].max():.2e}')
