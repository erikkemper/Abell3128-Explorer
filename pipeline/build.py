import numpy as np, pandas as pd, json, sys, os
from PIL import Image; Image.MAX_IMAGE_PIXELS=None
from scipy.spatial import cKDTree
from astropy.cosmology import Planck18
exec(open('scripts/wcs.py').read())
S=float(sys.argv[1]); OUT=sys.argv[2]; os.makedirs(OUT,exist_ok=True)
orig=Image.open('dl/orig.jpg').convert('RGB'); W0,H0=orig.size
# ---------- objects
n=pd.read_csv('data/ned_in.csv'); n=n[n.prefphytype.isin(['G','QSO','G_Lens'])]
n=n[n.z>0.003]
g=pd.read_csv('data/gaia_in.csv').merge(pd.read_csv('data/bj.csv'),on='source_id',how='left')
g=g[(g.classprob_dsc_combmod_star>0.5)|(g.parallax/g.parallax_error>5)]
# drop gaia entries that coincide with NED galaxies
tn=cKDTree(np.c_[n.px,n.py]); d,_=tn.query(np.c_[g.px,g.py]); g=g[d>8]
objs=[]
for r in n.itertuples():
    spec=str(r.zflag).startswith('S')
    D=Planck18.comoving_distance(r.z).value  # Mpc
    objs.append(dict(k='qso' if r.prefphytype=='QSO' else 'gal',name=r.prefname,x=r.px,y=r.py,z=round(r.z,5),
        dpc=D*1e6,lt=round(float(Planck18.lookback_time(r.z).value),4),meas=bool(spec),note='spectroscopic redshift' if spec else 'photometric redshift (estimate)'))
for r in g.itertuples():
    snr=r.parallax/r.parallax_error if r.parallax_error>0 else 0
    if snr>5: dpc=1000/r.parallax; meas=True; note=f'Gaia parallax {r.parallax:.2f}±{r.parallax_error:.2f} mas'
    elif r.r_med_geo==r.r_med_geo: dpc=r.r_med_geo; meas=False; note='Gaia geometric distance estimate (Bailer-Jones 2021; parallax too uncertain to use directly)'
    else: dpc=2000; meas=False; note='no usable parallax; placed at an assumed 2 kpc'
    objs.append(dict(k='star',name=f'Gaia DR3 {r.source_id}',x=r.px,y=r.py,G=round(r.phot_g_mean_mag,2),dpc=float(dpc),meas=meas,note=note))
print(len(objs),'objects')
# ---------- sizes from radial profile on 1/2 res gray
gr=np.asarray(orig.convert('L').resize((W0//2,H0//2)),dtype=np.float32)
bg=np.median(gr[gr>3])
def radius(x,y,star):
    x,y=x/2,y/2; R=260 if star else 160
    x0,x1,y0,y1=int(max(0,x-R)),int(min(gr.shape[1],x+R)),int(max(0,y-R)),int(min(gr.shape[0],y+R))
    c=gr[y0:y1,x0:x1]; yy,xx=np.mgrid[y0:y1,x0:x1]; rr=np.hypot(xx-x,yy-y).astype(int)
    lb=np.percentile(c,30); pk=c[rr<=2].max() if (rr<=2).any() else lb
    thr=lb+max(4,0.04*(pk-lb))
    for rad in range(2,R):
        ring=c[rr==rad]
        if ring.size==0: break
        v=np.percentile(ring,90) if star else ring.mean()
        if v<thr: return rad*2
    return R*2
for o in objs:
    if o['k']=='star': o['r']=float(np.clip(20*10**(0.13*(19-o['G'])),12,520))
    else: o['r']=float(np.clip(radius(o['x'],o['y'],False)*1.4,10,420))
st=[o for o in objs if o['k']=='star']; bright=[o for o in st if o['G']<14]
keep=[]
for o in objs:
    bad=o['k']=='star' and any(b is not o and b['G']<o['G']-3 and np.hypot(b['x']-o['x'],b['y']-o['y'])<0.6*b['r'] for b in bright)
    if not bad: keep.append(o)
print('dropped near bright stars',len(objs)-len(keep)); objs=keep
# ---------- segmentation (fixed 0.25 scale) to decide which pixels belong to which object
from photutils.segmentation import detect_sources, deblend_sources
from scipy import ndimage
SS=0.25; g4=np.asarray(orig.convert('L').resize((int(W0*SS),int(H0*SS)),Image.LANCZOS),dtype=np.float32)
lb=ndimage.median_filter(g4,size=41)
res=g4-lb; sig=1.4826*np.median(np.abs(res[g4>3]-np.median(res[g4>3])))
seg=detect_sources(ndimage.gaussian_filter(res,1),3*sig,n_pixels=5)
seg=deblend_sources(ndimage.gaussian_filter(res,1),seg,n_pixels=5,nlevels=16,contrast=0.01,progress_bar=False)
lab=seg.data; print('segments',seg.nlabels)
own=np.full(lab.max()+1,-1,int); own[0]=-2   # -1 foreign, -2 sky
for i in np.argsort([-o['r'] for o in objs]):
    o=objs[i]; L=lab[min(int(o['y']*SS),lab.shape[0]-1),min(int(o['x']*SS),lab.shape[1]-1)]
    if L>0 and own[L]==-1: own[L]=i
cents=np.array(ndimage.center_of_mass(np.ones_like(lab),lab,np.arange(1,lab.max()+1)))  # (y,x)
areas=np.bincount(lab.ravel())[1:]
OX=np.array([o['x']*SS for o in objs]); OY=np.array([o['y']*SS for o in objs]); OR=np.array([o['r']*SS for o in objs])
F=np.array([0.8 if (o['k']=='star' and o['G']<14) else (0.45 if o['k']!='star' else 0.25) for o in objs])
tr=cKDTree(np.c_[OX,OY])
for L in np.where(own==-1)[0]:
    if L==0: continue
    cy,cx=cents[L-1]; cand=tr.query_ball_point([cx,cy],OR.max()*0.8)
    best=None;bv=1e9
    for j in cand:
        v=np.hypot(cx-OX[j],cy-OY[j])/(OR[j]+1e-6)
        if v<F[j] and v<bv: best,bv=j,v
    if best is not None: own[L]=best
OWN=own[lab]   # per pixel owner at 0.25 scale
print('foreign segs',(own==-1).sum(),'owned',(own>=0).sum())
rgb4=np.asarray(orig.resize((lab.shape[1],lab.shape[0]),Image.LANCZOS),dtype=np.float32)
idx=np.arange(1,lab.max()+1); w=np.clip(res,0,None)
flux=ndimage.sum(w,lab,idx)+1e-3
colv=np.log10((rgb4[...,0]+2)/(rgb4[...,2]+2))
col=ndimage.sum(colv*w,lab,idx)/flux
mag=-2.5*np.log10(flux)
# calibrate log z ~ mag, colour on measured galaxies via their centre segment
X=[];Y=[]
for i,o in enumerate(objs):
    if o['k']=='gal' and o['meas']:
        L=lab[min(int(o['y']*SS),lab.shape[0]-1),min(int(o['x']*SS),lab.shape[1]-1)]
        if L>0 and own[L]==i: X.append([1,mag[L-1],col[L-1]]); Y.append(np.log10(o['z']))
X=np.array(X);Y=np.array(Y)
cf=np.linalg.lstsq(X,Y,rcond=None)[0]; rs=Y-X@cf
for _ in range(3):
    k=np.abs(rs)<2.5*np.std(rs); cf=np.linalg.lstsq(X[k],Y[k],rcond=None)[0]; rs=Y-X@cf
print('calib n',len(Y),'coef',cf.round(3),'scatter dex',np.std(rs[np.abs(rs)<2.5*np.std(rs)]).round(3))
CALIB=dict(n=int(len(Y)),scatter=float(np.std(rs)))
nfo=0
for L in np.where(own==-1)[0]:
    if L==0: continue
    a=areas[L-1]
    if a<5: continue
    cy,cx=cents[L-1]
    z=float(np.clip(10**(cf[0]+cf[1]*mag[L-1]+cf[2]*col[L-1]),0.02,3.0))
    objs.append(dict(k='est',x=cx/SS,y=cy/SS,r=float(np.sqrt(a/np.pi)/SS*1.8+6),z=round(z,3),dpc=Planck18.comoving_distance(z).value*1e6,
        lt=round(float(Planck18.lookback_time(z).value),3),meas=False))
    own[L]=len(objs)-1; nfo+=1
print('estimated objects',nfo)
OWN=own[lab]
# ---------- masks & textures at scale S
W,H=int(W0*S),int(H0*S); img=np.asarray(orig.resize((W,H),Image.LANCZOS),dtype=np.float32)
Ssum=np.zeros((H,W),np.float32); masks=[]
for o in objs:
    cx,cy,r=o['x']*S,o['y']*S,max(o['r']*S,2.5)
    x0,x1,y0,y1=int(np.floor(cx-r)),int(np.ceil(cx+r))+1,int(np.floor(cy-r)),int(np.ceil(cy+r))+1
    x0c,y0c,x1c,y1c=max(0,x0),max(0,y0),min(W,x1),min(H,y1)
    yy,xx=np.mgrid[y0c:y1c,x0c:x1c]; d=np.hypot(xx+0.5-cx,yy+0.5-cy)/r
    m=np.clip((1-d)/0.35,0,1); m=m*m*(3-2*m)
    oy=np.clip((yy/S*SS).astype(int),0,OWN.shape[0]-1); ox=np.clip((xx/S*SS).astype(int),0,OWN.shape[1]-1)
    ow=OWN[oy,ox]; i=len(masks)
    m=m*((ow==i)|((ow==-2)&(d<0.999)))
    if (ow==i).any()==False: m=m*1.0
    Ssum[y0c:y1c,x0c:x1c]+=m; masks.append((x0c,y0c,x1c,y1c,m))
norm=np.maximum(1,Ssum)
base=img*(1-np.minimum(1,Ssum))[...,None]
# atlas shelf pack into pages
AW=AH=2048 if S<=0.3 else 4096; pad=1
sizes=[(m[4].shape[1],m[4].shape[0]) for m in masks]; order=np.argsort([-h for w,h in sizes])
pos=[None]*len(objs); pg=0; cx=cy=sh=0
for i in order:
    w,h=sizes[i]
    if cx+w+pad>AW: cx=0; cy+=sh+pad; sh=0
    if cy+h>AH: pg+=1; cx=cy=sh=0
    pos[i]=(pg,cx,cy); cx+=w+pad; sh=max(sh,h)
pages=[np.zeros((AH,AW,3),np.float32) for _ in range(pg+1)]
for i,(o,(x0,y0,x1,y1,m)) in enumerate(zip(objs,masks)):
    p_,ax,ay=pos[i]; w,h=x1-x0,y1-y0
    pages[p_][ay:ay+h,ax:ax+w]=img[y0:y1,x0:x1]*(m/norm[y0:y1,x0:x1])[...,None]
    o['rect']=[x0/S,y0/S,w/S,h/S]          # image px (orig scale)
    o['uv']=[p_,ax,ay,w,h]
    o['x'],o['y'],o['r'],o['dpc']=round(o['x'],1),round(o['y'],1),round(o['r'],1),float('%.4g'%o['dpc'])
    o['rect']=[round(v,1) for v in o['rect']]
print('atlas pages',len(pages),AW,'base',W,H)
import glob
for f in glob.glob(f'{OUT}/*.jpg'): os.remove(f)
TS=4096; tiles=[]
for ty in range(0,H,TS):
    for tx in range(0,W,TS):
        t=base[ty:ty+TS,tx:tx+TS]; fn=f'base_{ty//TS}_{tx//TS}.jpg'
        Image.fromarray(np.clip(t,0,255).astype(np.uint8)).save(f'{OUT}/{fn}',quality=88)
        tiles.append([fn,tx/S,ty/S,t.shape[1]/S,t.shape[0]/S])
for k,pgi in enumerate(pages): Image.fromarray(np.clip(pgi,0,255).astype(np.uint8)).save(f'{OUT}/atlas_{k}.jpg',quality=90)
for o in objs:
    if o['k']=='est':
        for key in ('meas',): o.pop(key,None)
        o['dpc']=float('%.4g'%o['dpc'])
json.dump(dict(W=W0,H=H0,page=AW,pages=len(pages),tiles=tiles,scale=S,calib=CALIB,objs=objs),open(f'{OUT}/objects.json','w'),separators=(',',':'))
