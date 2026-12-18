import numpy as np, sys
from PIL import Image; Image.MAX_IMAGE_PIXELS=None
from photutils.detection import DAOStarFinder
from astropy.stats import sigma_clipped_stats
im=np.asarray(Image.open(sys.argv[1]).convert('L'),dtype=float)
m,med,s=sigma_clipped_stats(im)
f=DAOStarFinder(fwhm=4,threshold=20*s+5,sharplo=0.3,roundhi=0.3,roundlo=-0.3)
t=f(im-med); t.sort('flux',reverse=True); print(len(t), im.shape)
np.save(sys.argv[2],np.c_[t['xcentroid'],t['ycentroid'],t['flux'],t['peak']][:3000])
