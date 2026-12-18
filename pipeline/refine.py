import numpy as np, pandas as pd
from scipy.spatial import cKDTree
det=np.load('data/detO.npy'); p=det[:,:2]
g=pd.read_csv('data/gaia.csv'); g=g[g.phot_g_mean_mag<19.5]
ra0,de0=52.5,-52.596
def proj(ra,de):
    ra,de,r0,d0=map(np.radians,(ra,de,ra0,de0))
    c=np.sin(d0)*np.sin(de)+np.cos(d0)*np.cos(de)*np.cos(ra-r0)
    xi=np.cos(de)*np.sin(ra-r0)/c; eta=(np.cos(d0)*np.sin(de)-np.sin(d0)*np.cos(de)*np.cos(ra-r0))/c
    return np.c_[np.degrees(xi)*3600, np.degrees(eta)*3600]
X=proj(g.ra.values,g.dec.values)
a=np.radians(255); R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
W=(p/3.875*1.675)@R.T+np.array([-334,1922])
tol=12
for it in range(6):
    d,i=cKDTree(X).query(W); m=d<tol
    A=np.c_[p[m],np.ones(m.sum())]; C,res,_,_=np.linalg.lstsq(A,X[i[m]],rcond=None)
    W=np.c_[p,np.ones(len(p))]@C; r=np.sqrt(((W[m]-X[i[m]])**2).sum(1))
    print(it,m.sum(),np.median(r).round(2)); tol=max(1.5,tol*0.6)
np.save('data/affine.npy',C); print(C)
