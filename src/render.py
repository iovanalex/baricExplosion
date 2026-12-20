import numpy as np, pickle, sys, subprocess, datetime as dt
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Circle, FancyArrow
from met import WS80, WD80, BLH, PR

S=np.load('snap_central.npz'); F=S['fire'].astype(np.float32); B=S['blast']; D=S['dep']; T=S['t']; sgx=S['sgx']/1e3; sgy=S['sgy']/1e3
AL=pickle.load(open('snapal_central.pkl','rb'))
import pandas as pd
from scipy.ndimage import gaussian_filter
RISE=pd.read_csv('ridicare_central.csv')
OLD=pickle.load(open('snapold_central.pkl','rb'))
RV=np.load('river_central.npz'); RC=RV['C']; RX=RV['x']; RY=RV['y']; RKM=RV['km']
ex=np.arange(-80,161,2.0); ey=np.arange(-140,101,2.0)
def aloft(k,kind,res=None):
    a=AL[k]; a=a[a[:,5]==kind]
    if res is not None: a=a[a[:,7]==res]
    if not len(a): return np.zeros((len(ey)-1,len(ex)-1))
    Hh,_,_=np.histogram2d(a[:,1]/1e3,a[:,0]/1e3,bins=[ey,ex],weights=a[:,3])
    return gaussian_filter(Hh,3)/4e6
LAT0,LON0=44.650,20.250; KX=111.32*np.cos(np.radians(LAT0)); KY=111.0
xy=lambda la,lo:((lo-LON0)*KX,(la-LAT0)*KY)
TOWNS={'Barič (source)':(44.650,20.250),'Obrenovac':(44.655,20.200),'Umka':(44.678,20.310),'Surčin':(44.793,20.280),
 'Novi Beograd':(44.805,20.405),'Belgrade':(44.817,20.457),'Barajevo':(44.578,20.416),'Lazarevac':(44.380,20.256),
 'Ub':(44.456,20.074),'Šabac':(44.756,19.697),'Pančevo':(44.871,20.640),'Smederevo':(44.665,20.928),
 'Mladenovac':(44.437,20.695),'Vršac':(45.117,21.303),'Baziaș (RO)':(44.81,21.39),'Požarevac':(44.62,21.19)}
SAVA=[(44.756,19.697),(44.70,19.95),(44.66,20.10),(44.665,20.20),(44.66,20.26),(44.69,20.31),(44.74,20.36),(44.79,20.41),(44.825,20.447)]
DUN=[(45.40,19.95),(45.25,19.86),(45.15,20.20),(45.10,20.30),(44.95,20.38),(44.85,20.41),(44.825,20.447),(44.84,20.55),(44.86,20.64),
     (44.80,20.75),(44.70,20.88),(44.665,20.93),(44.72,21.05),(44.78,21.20),(44.82,21.33),(44.81,21.40),(44.72,21.55),(44.66,21.68),(44.62,21.90),(44.55,22.10)]
T0=dt.datetime(2026,12,12,3,40)  # ora locală Serbia (UTC+1)

W,H=1280,720; DPI=100
fig=plt.figure(figsize=(W/DPI,H/DPI),dpi=DPI,facecolor='#0f1115')
ax=fig.add_axes([0.015,0.04,0.53,0.94]); ax.set_facecolor('#1a1d24')
ext=[sgx[0]-.5,sgx[-1]+.5,sgy[0]-.5,sgy[-1]+.5]
norm=LogNorm(1e-3,3)
from matplotlib.colors import ListedColormap
_c=plt.get_cmap('inferno')(np.linspace(0,1,256)); _c[:,3]=np.clip(np.linspace(0,1,256)/0.3,0,1)*0.92+0.0
_c[:,3]=np.where(np.linspace(0,1,256)<0.3,np.linspace(0,1,256)/0.3*0.92,0.92)
cmap=ListedColormap(_c); cmap.set_bad((0,0,0,0)); cmap.set_under((0,0,0,0))
im=ax.imshow(np.full_like(F[0],np.nan),extent=ext,origin='lower',cmap=cmap,norm=norm,interpolation='bilinear',zorder=2)
from matplotlib.colors import ListedColormap as LC
_g=np.zeros((256,4)); _g[:,:3]=[0.75,0.85,1.0]; _g[:,3]=np.linspace(0,0.35,256)
imA=ax.imshow(np.zeros((len(ey)-1,len(ex)-1)),extent=[ex[0],ex[-1],ey[0],ey[-1]],origin='lower',cmap=LC(_g),norm=LogNorm(5,5e3),interpolation='bilinear',zorder=1.5)
_b=plt.get_cmap('Greens_r')(np.linspace(0.05,0.6,256)); _b[:,:3]=np.array([0.25,0.95,0.45])*np.linspace(0.6,1,256)[:,None]; _b[:,3]=np.clip(np.linspace(0,1,256)*1.6,0,0.85)
imB=ax.imshow(np.full_like(F[0],np.nan),extent=ext,origin='lower',cmap=LC(_b),norm=LogNorm(1e-2,30),interpolation='bilinear',zorder=2.5)
_q=np.zeros((256,4)); _q[:,:3]=[1.0,0.78,0.6]; _q[:,3]=np.linspace(0,0.33,256)
imR=ax.imshow(np.zeros((len(ey)-1,len(ex)-1)),extent=[ex[0],ex[-1],ey[0],ey[-1]],origin='lower',cmap=LC(_q),norm=LogNorm(5,5e3),interpolation='bilinear',zorder=1.55)
_v=np.zeros((256,4)); _v[:,:3]=[0.75,0.55,1.0]; _v[:,3]=np.linspace(0,0.5,256)
imV=ax.imshow(np.zeros((len(ey)-1,len(ex)-1)),extent=[ex[0],ex[-1],ey[0],ey[-1]],origin='lower',cmap=LC(_v),norm=LogNorm(50,5e4),interpolation='bilinear',zorder=1.6)
for line,lw in ((SAVA,2.2),(DUN,3.0)):
    px,py=zip(*[xy(*p) for p in line]); ax.plot(px,py,color='#4f9be0',lw=lw,zorder=5,alpha=.85,solid_capstyle='round')
for n,(la,lo) in TOWNS.items():
    x,y=xy(la,lo)
    if n.startswith('Barič'): ax.plot(x,y,marker='*',ms=14,color='#5ee6c8',mec='k',zorder=6)
    else: ax.plot(x,y,'o',ms=4,color='#e8e8e8',mec='k',mew=.5,zorder=6)
    dx,dy,ha={'Obrenovac':(-2,2,'right'),'Novi Beograd':(-2,4,'right'),'Barič (source)':(-2,-7,'right'),'Surčin':(-2,-6,'right'),'Belgrade':(2,-5,'left')}.get(n,(2,2,'left'))
    ax.text(x+dx,y+dy,n,ha=ha,color='#e8e8e8',fontsize=8,zorder=7,
            bbox=dict(boxstyle='round,pad=0.15',fc='#0f1115',ec='none',alpha=.55))
ax.text(150,95,'Timișoara (RO) ↑ ~125 km',color='#bbb',fontsize=8,ha='right',va='top',zorder=7)
ax.text(-55,-60,'Sava',color='#6aa6dc',fontsize=8,style='italic'); ax.text(88,10,'Danube',color='#6aa6dc',fontsize=8,style='italic')
for r in (10,25,50):
    ax.add_patch(Circle((0,0),r,fill=False,ec='#5ee6c8',lw=.6,ls=':',alpha=.6,zorder=3))
    ax.text(r*0.71,-r*0.71,f'{r} km',color='#5ee6c8',fontsize=7,alpha=.8)
ax.set_xlim(ext[0],ext[1]); ax.set_ylim(ext[2],ext[3]); ax.set_xticks([]); ax.set_yticks([])
from matplotlib.collections import LineCollection
_r=np.array([[0.31,0.61,0.88,1],[0.2,0.95,1,1],[1,1,1,1],[1,0.95,0.3,1]])
from matplotlib.colors import LinearSegmentedColormap
rcm=LinearSegmentedColormap.from_list('r',_r); rnorm=LogNorm(0.02,10)
segs=np.stack([np.c_[RX[:-1],RY[:-1]],np.c_[RX[1:],RY[1:]]],axis=1)
ok=np.hypot(RX[1:]-RX[:-1],RY[1:]-RY[:-1])<3
lc=LineCollection(segs[ok],cmap=rcm,norm=rnorm,linewidths=4.5,zorder=5.6,capstyle='round'); ax.add_collection(lc)
cax=ax.inset_axes([0.62,0.035,0.33,0.022]); rcb=fig.colorbar(plt.cm.ScalarMappable(norm=rnorm,cmap=rcm),cax=cax,orientation='horizontal')
rcb.ax.tick_params(colors='#bbb',labelsize=6.5); rcb.set_label('river: µg/L per 1 t discharged (cross-section mean)',color='#bbb',fontsize=6.8)
t_riv=ax.text(158,-110,'',color='#9fe8ff',fontsize=7.5,ha='right',zorder=9,bbox=dict(fc='#0f1115',ec='none',alpha=.7))
for s in ax.spines.values(): s.set_color('#444')
ax.text(-78,-138,'Rivers drawn schematically. 1 km grid. North = up.',color='#888',fontsize=7,zorder=7)
from matplotlib.patches import Rectangle
ax.add_patch(Rectangle((-79,61),66,38,fc='#0f1115',ec='#444',alpha=.8,zorder=8))
for q,(col,lab) in enumerate([('#f8a33c','fire smoke at ground level (right scale)'),('#45f070','explosion cloud, down at ground level'),
                              ('#c0d8ff','fresh smoke above the inversion'),('#ffc89a','residual layer (older smoke, decoupled)'),('#c08cff','explosion cloud aloft')]):
    ax.add_patch(Rectangle((-76,92.5-q*7),3,3,fc=col,ec='none',zorder=9)); ax.text(-71,94-q*7,lab,color='#ddd',fontsize=7.2,va='center',zorder=9)
blast_art=[]
blast_lbl=ax.text(0,0,'',color='#c9a7ff',fontsize=8,zorder=8)
old_lbl=ax.text(0,0,'',color='#ffb08a',fontsize=7.5,zorder=8,ha='center',bbox=dict(fc='#0f1115',ec='none',alpha=.6))

# panou dreapta
fig.text(0.565,0.94,'Barič – pollutant dispersion (simulation)',color='w',fontsize=15,weight='bold')
fig.text(0.565,0.905,'Gridded 3D winds, heat-driven plume rise, independent residual layer',color='#bbb',fontsize=9.5)
t_date=fig.text(0.565,0.83,'',color='w',fontsize=20,weight='bold',family='DejaVu Sans Mono')
t_since=fig.text(0.565,0.79,'',color='#5ee6c8',fontsize=12)
axw=fig.add_axes([0.565,0.56,0.13,0.2]); axw.set_xlim(-1,1); axw.set_ylim(-1,1); axw.axis('off')
axw.add_patch(Circle((0,0),0.95,fill=False,ec='#555'))
for a,l in ((90,'N'),(0,'E'),(270,'S'),(180,'W')):
    axw.text(1.08*np.cos(np.radians(a)),1.08*np.sin(np.radians(a)),l,color='#888',ha='center',va='center',fontsize=8)
warr=[None]
t_wind=fig.text(0.705,0.70,'',color='w',fontsize=10.5,va='top',linespacing=1.6)
fig.text(0.705,0.745,'Wind at 80 m (blowing towards)',color='#888',fontsize=8)
# deposition inset
axd=fig.add_axes([0.565,0.20,0.2,0.33]); axd.set_facecolor('#1a1d24'); axd.set_xticks([]); axd.set_yticks([])
for s in axd.spines.values(): s.set_color('#444')
crop=(slice(80,200),slice(40,160))   # y -60..60, x -40..80 km
dext=[sgx[40]-.5,sgx[159]+.5,sgy[80]-.5,sgy[199]+.5]
dnorm=LogNorm(1,3e2)   # µg/m² per (g/s)
cm2=plt.get_cmap('YlGnBu_r').copy(); cm2.set_under((0,0,0,0)); cm2.set_bad((0,0,0,0))
imd=axd.imshow(np.full((120,120),np.nan),extent=dext,origin='lower',cmap=cm2,norm=dnorm,interpolation='bilinear')
px,py=zip(*[xy(*p) for p in SAVA]); axd.plot(px,py,color='#3b82c4',lw=1.2)
px,py=zip(*[xy(*p) for p in DUN]); axd.plot(px,py,color='#3b82c4',lw=1.5)
axd.plot(0,0,'*',color='#5ee6c8',ms=9,mec='k')
for n in ('Belgrade','Obrenovac','Barajevo','Surčin'):
    x,y=xy(*TOWNS[n]); axd.plot(x,y,'o',ms=2.5,color='w'); axd.text(x+1.5,y+1.5,n,color='#ddd',fontsize=6.5)
axd.set_xlim(dext[0],dext[1]); axd.set_ylim(dext[2],dext[3])
fig.text(0.565,0.535,'Cumulative ground deposition (120 km zoom)',color='#bbb',fontsize=9)
cbd=fig.colorbar(imd,cax=fig.add_axes([0.775,0.20,0.01,0.33])); cbd.ax.tick_params(colors='#bbb',labelsize=7)
cbd.set_label('µg/m² per 1 t emitted',color='#bbb',fontsize=7.5)
cb=fig.colorbar(im,cax=fig.add_axes([0.85,0.20,0.012,0.6])); cb.ax.tick_params(colors='#bbb',labelsize=8); cb.ax.set_facecolor('#1a1d24')
cb.set_label('µg/m³ at ground level, per 1 tonne emitted by the fire',color='#bbb',fontsize=8.5)
t_blh=fig.text(0.565,0.135,'',color='w',fontsize=9.5)
t_rise=fig.text(0.565,0.165,'',color='w',fontsize=9.5)
t_rain=fig.text(0.565,0.10,'',color='w',fontsize=10)
fig.text(0.565,0.035,'Relative values (per tonne): actual amounts unknown. Central case: 200 MW fire, τ=30 h; river flow GloFAS.\n'
         'Weather: Open-Meteo, 0.5° grid every 3 h + hourly series at Barič. MODEL, NOT MEASUREMENTS.',color='#999',fontsize=7.5,linespacing=1.4)

def frame(k):
    i=int(np.floor(k)); f=k-i; j=min(i+1,len(T)-1)
    a=np.log(np.maximum(F[i],1e-6))*(1-f)+np.log(np.maximum(F[j],1e-6))*f
    c=np.exp(a); c[c<1e-3]=np.nan; im.set_data(c)
    d=(D[i]*(1-f)+D[j]*f)[crop]; d=np.where(d<1,np.nan,d); imd.set_data(d)
    th=T[i]*(1-f)+T[j]*f
    now=T0+dt.timedelta(hours=float(th))
    t_date.set_text(now.strftime('%b %d  %H:%M'))
    t_since.set_text(f'+{th:5.1f} h after the explosion (Serbian time)')
    hu=th+2+40/60; hi=int(hu); hf=hu-hi
    ws=WS80[hi]*(1-hf)+WS80[hi+1]*hf
    u=-np.array([WS80[hi],WS80[hi+1]])*np.sin(np.radians([WD80[hi],WD80[hi+1]])); v=-np.array([WS80[hi],WS80[hi+1]])*np.cos(np.radians([WD80[hi],WD80[hi+1]]))
    uu=u[0]*(1-hf)+u[1]*hf; vv=v[0]*(1-hf)+v[1]*hf; sp=max(np.hypot(uu,vv),1e-3)
    if warr[0]: warr[0].remove()
    L=0.25+0.6*min(sp/10,1)
    warr[0]=axw.add_patch(FancyArrow(-uu/sp*L/2,-vv/sp*L/2,uu/sp*L,vv/sp*L,width=.07,head_width=.25,head_length=.2,color='#5ee6c8',length_includes_head=True))
    to=(np.degrees(np.arctan2(uu,vv)))%360
    dirs=['N','NE','E','SE','S','SW','W','NW']
    t_wind.set_text(f'{ws:4.1f} m/s\ntowards {dirs[int((to+22.5)//45)%8]}')
    blh=BLH[hi]*(1-hf)+BLH[hi+1]*hf; pr=PR[hi]
    rr=RISE.iloc[min(int(th*6),len(RISE)-1)]
    t_rise.set_text(f'Fire: {rr.Q_MW:4.0f} MW → smoke rises to ~{rr.dh_m:4.0f} m')
    t_blh.set_text(f'Mixing layer: {blh:5.0f} m' + ('  → smoke passes ABOVE the inversion' if rr.dh_m>blh else '  → smoke is brought down to the ground'))
    t_rain.set_text(f'Rain: {pr:.1f} mm/h' + ('   (washout → deposited on the ground)' if pr>0 else ''))
    kk=min(int(round(k)),len(AL)-1)
    fa=aloft(kk,1,0); imA.set_data(np.where(fa>5,fa,np.nan)); fr=aloft(kk,1,1); imR.set_data(np.where(fr>5,fr,np.nan)); va=aloft(kk,0); imV.set_data(np.where(va>50,va,np.nan))
    bb=B[i]*(1-f)+B[j]*f; imB.set_data(np.where(bb>1e-2,bb,np.nan))
    rc=(RC[i]*(1-f)+RC[j]*f); lc.set_array(np.clip(rc[:-1][ok],1e-4,None))
    rd=rc.copy(); rd[64:]*=1.0
    front=RKM[rc>0.1].max() if (rc>0.1).any() else 0
    pk=RKM[64+np.argmax(rc[64:])] if th>20 else RKM[np.argmax(rc)]
    t_riv.set_text(f'River: front (0.1 µg/L) at km {front:.0f}\nDanube peak at km {pk:.0f}  (Baziaș = km 127)' if th>20 else f'River: front (0.1 µg/L) at km {front:.0f}\n(Danube confluence = km 32)')
    o=OLD[kk]; old_lbl.set_text('')
    if o and o[2]>1e7:
        ff=F[i]; GX,GY=np.meshgrid(sgx,sgy); msk=(np.hypot(GX,GY)>35)&(GX<105)&(GX>-60)&(GY>-85)&(GY<80)
        if msk.any() and ff[msk].max()>0.01:
            q=np.argmax(np.where(msk,ff,0)); ox,oy=GX.flat[q],GY.flat[q]
            near=ff[np.hypot(GX,GY)<10].max()
            if near<0.1*ff[msk].max():
                old_lbl.set_position((ox,oy+8)); old_lbl.set_text('older smoke (>12 h), mixed down\nduring the day, still at ground level')
    for a in blast_art: a.remove()
    blast_art.clear(); blast_lbl.set_text('')
    a=AL[kk]; a=a[(a[:,5]==0)&(a[:,0]/1e3>ext[0])&(a[:,0]/1e3<ext[1])&(a[:,1]/1e3>ext[2])&(a[:,1]/1e3<ext[3])]
    vis=len(a)>0
    if vis:
        mx=a[:,0].mean()/1e3; my=a[:,1].mean()/1e3
        blast_lbl.set_position((mx+12,my-4)); blast_lbl.set_text('explosion cloud\n(aloft, 0.7–1.4 km)')
    elif th<8:
        blast_lbl.set_position((40,-132)); blast_lbl.set_text('explosion cloud has left the map → S-SE')

if __name__=='__main__':
    if sys.argv[1]=='stills':
        for k in map(float,sys.argv[2:]):
            frame(k); fig.savefig(f'still_{k:.0f}.png',dpi=DPI,facecolor=fig.get_facecolor())
    else:
        out=sys.argv[2]; per=2
        p=subprocess.Popen(['ffmpeg','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgba','-s',f'{W}x{H}','-r','30','-i','-',
                            '-c:v','libx264','-preset','veryfast','-crf','20','-pix_fmt','yuv420p',out],stdin=subprocess.PIPE)
        n=(len(T)-1)*per
        for q in range(n+1):
            frame(q/per); fig.canvas.draw(); p.stdin.write(fig.canvas.buffer_rgba().tobytes())
        for _ in range(90): p.stdin.write(fig.canvas.buffer_rgba().tobytes())
        p.stdin.close(); sys.exit(p.wait())
