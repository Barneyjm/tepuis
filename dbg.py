import numpy as np, sys
from scipy import ndimage as ndi
import mosaic as m, detect as d
name,la,lo=sys.argv[1],float(sys.argv[2]),float(sys.argv[3])
z=d.down(np.load(m.D/'z90.npy').astype(np.float32)); lat,dx,dy=d.geo(z.shape)
z90=np.load(m.D/"z90.npy").astype(np.float32); _,a,b=d.geo(z90.shape,1); s=d.down(d.slope_deg(z90,a,b),how="max"); A=np.broadcast_to((dx*dy)[:,None],z.shape)
r,c=int((m.LAT_TOP-la)*m.N/d.F),int((lo-m.LON_LEFT)*m.N/d.F)
W=(slice(max(r-300,0),r+300),slice(max(c-300,0),c+300)); rr,cc=r-W[0].start,c-W[1].start
P=dict(d.P); P['rim']=0.0; P['drop']=-1e9
import io,contextlib
flat=(d.slope_deg(ndi.uniform_filter(z,2),dx,dy)<P['flat_deg']).astype(np.float32); P['flat']=0.0
with contextlib.redirect_stdout(io.StringIO()): cs=d.candidates(z[W],s[W],flat[W],A[W],P)
for x in cs:
    mk=x['mask']; R,C=rr-x['r0'],cc-x['c0']
    if 0<=R<mk.shape[0] and 0<=C<mk.shape[1] and mk[R-3:R+4,C-3:C+4].any():
        print(f"{x['level']}: chain {x['chain']:4d} area {x['area']:7.1f} rim {x['rim']:.2f} drop {x['zin']-x['zout']:5.0f} flat {x['flat']:.2f}")
