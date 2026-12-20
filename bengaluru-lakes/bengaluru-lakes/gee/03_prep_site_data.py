# Builds lakes.json for the website from the Earth Engine exports.
# Put BLR_lake_extent_by_period.tif and BLR_change_and_replacement.tif in data/, then run from the repo root:
#   python gee/03_prep_site_data.py
import rasterio, numpy as np, json, base64
from scipy.ndimage import distance_transform_edt
from rasterio.warp import transform
E=rasterio.open('data/BLR_lake_extent_by_period.tif')
e=E.read(); c=rasterio.open('data/BLR_change_and_replacement.tif').read()
H,W=e.shape[1:]
bits=np.zeros((H,W),np.uint8)
for k in range(5): bits|=(e[k]>0).astype(np.uint8)<<k
ch,rep=c[0].astype(np.uint8),c[1].astype(np.uint8)
ever=(bits>0)|(ch>0)
d=distance_transform_edt(ever); dry=np.clip(np.round(np.minimum(d,12)/12*31),0,31).astype(np.uint8)
ys,xs=np.nonzero(ever); idx=ys*W+xs
out=bytearray(); prev=-1
for i,y,x in zip(idx,ys,xs):
    dl=int(i-prev); prev=int(i)
    while dl>=128: out.append((dl&127)|128); dl>>=7
    out.append(dl)
    out.append(int(bits[y,x])|(int(ch[y,x])<<5))
    out.append(int(rep[y,x] if ch[y,x]==1 else 0)|(int(dry[y,x])<<3))
# buildings: 4x4 blocks of built-over pixels
B=4; bm=(ch==1)&(rep==1); blds=[]
for by in range(0,H,B):
    for bx in range(0,W,B):
        n=int(bm[by:by+B,bx:bx+B].sum())
        if n: blds.append([bx+B/2,by+B/2,n])
names={'Bellandur':(77.666,12.935),'Varthur':(77.738,12.948),'Hoskote':(77.766,13.09),'Madiwala':(77.617,12.907)}
labs=[]
for n,(lo,la) in names.items():
    X,Y=transform('EPSG:4326',E.crs,[lo],[la]); col,row=~E.transform*(X[0],Y[0]); labs.append([n,round(col),round(row)])
json.dump({'w':W,'h':H,'n':int(ever.sum()),'b64':base64.b64encode(bytes(out)).decode(),'buildings':blds,'labels':labs},open('lakes.json','w'),separators=(',',':'))
print(len(out), len(blds), labs)
