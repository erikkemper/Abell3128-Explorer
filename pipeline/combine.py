import numpy as np, pandas as pd, glob
from PIL import Image; Image.MAX_IMAGE_PIXELS=None
d=pd.concat([pd.read_csv(f) for f in glob.glob('data/ned/t_*.csv')]).drop_duplicates('prefname')
C=np.load('data/affine.npy'); M=C[:2].T; t=C[2]; Mi=np.linalg.inv(M)
ra0,de0=52.5,-52.596
def proj(ra,de):
    ra,de,r0,d0=map(np.radians,(ra,de,ra0,de0))
    c=np.sin(d0)*np.sin(de)+np.cos(d0)*np.cos(de)*np.cos(ra-r0)
    xi=np.cos(de)*np.sin(ra-r0)/c; eta=(np.cos(d0)*np.sin(de)-np.sin(d0)*np.cos(de)*np.cos(ra-r0))/c
    return np.c_[np.degrees(xi)*3600, np.degrees(eta)*3600]
def topix(ra,de): return (proj(ra,de)-t)@Mi.T
p=topix(d.ra.values,d.dec.values); d['px'],d['py']=p[:,0],p[:,1]
im=np.asarray(Image.open('dl/orig.jpg').convert('L').resize((775,525)))
ok=(d.px>0)&(d.px<7750)&(d.py>0)&(d.py<5250)
d=d[ok].copy(); d['inimg']=[im[int(y/10),int(x/10)]>8 for x,y in zip(d.px,d.py)]
d=d[d.inimg]; print(len(d)); print(d.prefphytype.value_counts().head(10)); print(d.zflag.value_counts().head(10))
print(np.histogram(d.z,bins=[-1,0.002,0.04,0.05,0.065,0.1,0.2,0.4,0.7,1,2,8]))
d.to_csv('data/ned_in.csv',index=False)
