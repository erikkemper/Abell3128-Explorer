import numpy as np, pandas as pd
from PIL import Image; Image.MAX_IMAGE_PIXELS=None
exec(open('scripts/wcs.py').read())
g=pd.read_csv('data/gaia.csv')
p=topix(g.ra.values,g.dec.values); g['px'],g['py']=p[:,0],p[:,1]
im=np.asarray(Image.open('dl/orig.jpg').convert('L').resize((775,525)))
g=g[(g.px>0)&(g.px<7750)&(g.py>0)&(g.py<5250)]
g=g[[im[int(y/10),int(x/10)]>8 for x,y in zip(g.px,g.py)]]
print(len(g), (g.classprob_dsc_combmod_star>0.5).sum())
g.to_csv('data/gaia_in.csv',index=False)
open('data/ids.txt','w').write(','.join(map(str,g.source_id)))
