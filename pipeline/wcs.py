C=np.load('data/affine.npy'); M=C[:2].T; t=C[2]; Mi=np.linalg.inv(M)
ra0,de0=52.5,-52.596
def proj(ra,de):
    ra,de,r0,d0=map(np.radians,(ra,de,ra0,de0))
    c=np.sin(d0)*np.sin(de)+np.cos(d0)*np.cos(de)*np.cos(ra-r0)
    xi=np.cos(de)*np.sin(ra-r0)/c; eta=(np.cos(d0)*np.sin(de)-np.sin(d0)*np.cos(de)*np.cos(ra-r0))/c
    return np.c_[np.degrees(xi)*3600, np.degrees(eta)*3600]
def topix(ra,de): return (proj(ra,de)-t)@Mi.T
