"""Recover label scale and separate clusters of coloured electron arrows."""
import numpy as np
from .glyphs import identify
from .ink import norm,perp,unit
from .schema import Vector

def cap_scale(parts,gray,fs,bond):
    """A dense table can dominate the font mode. Test recurring Me labels."""
    if len(parts)<38:return None
    peaks=[p for p in parts if .835*fs<p.ext[1]<1.25*fs and .87<p.ext[0]/p.ext[1]<1.16 and .47<p.density<.83]
    if not 6<=len(peaks)<240:return None
    supported=[]
    for p in peaks:
        scale=p.ext[1]/.755
        followers=[q for q in parts if .405*scale<q.ext[1]<.68*scale and
                  0.46*scale<q.mid[0]-p.mid[0]<.88*scale and abs(p.hi[1]-q.hi[1])<.12*scale]
        if len(followers)!=1:continue
        g=identify(p.mark(),gray,1,scale)
        h=identify(followers[0].mark(),gray,1,scale)
        if g and g.char=="M" and h and h.char=="e" and max(g.score,h.score)<.29:
            supported.append(scale)
    if len(supported)<6 or np.std(supported)>.095*fs:return None
    return float(np.median(supported))

def separating_arrows(rgb,gray,bond,factor):
    """A coloured ink mask can expose arrowheads fused to black bonds."""
    import cv2
    from .pixels import components
    from .rasterink import colour
    red,green,blue=cv2.split(rgb)
    select=cv2.subtract(red,np.maximum(green,blue))
    marks=components((select>38).astype(np.uint8)*255)
    candidates=[]
    for p in marks:
        if not (.5*bond<max(p.ext)<1.08*bond and min(p.ext)>.22*bond and
                .07*bond**2<p.area<.215*bond**2 and .10<p.density<.51):
            continue
        pts=p.coords()
        u=np.linalg.svd(pts-pts.mean(axis=0),full_matrices=False)[2][0]
        v=pts@u
        t=(v-v.min())/np.ptp(v)
        start,end=pts[t.argmin()],pts[t.argmax()]
        l,r=(t<.35).sum(),(t>.65).sum()
        if min(l,r)*1.22>max(l,r):continue
        if l>r:start,end=end,start
        if norm(start-end)<.54*bond:continue
        side=(pts-start)@perp(unit(end-start))
        sweep=np.degrees(4*np.arctan2(np.median(side)*2.55,norm(start-end)))
        if not 12<abs(sweep)<167:continue
        candidates.append((p,start,end,sweep))
    if not 3<=len(candidates)<=80:return gray,[]
    dims=np.array(gray.shape[::-1])
    extra=[]
    clean=gray.copy()
    for p,start,end,sweep in candidates:
        if sum(norm(q.mid-p.mid)<2.52*bond for q,*_ in candidates)<3:continue
        x,y=p.lo.astype(int);w,h=p.ext.astype(int)
        ink=rgb[y:y+h,x:x+w][p.mask]
        clean[y:y+h,x:x+w][p.mask]=0
        extra.append(Vector(kind="curved_arrow",start=(start/dims).tolist(),end=(end/dims).tolist(),
              color=colour(ink),sweep=round(float(-sweep),2),head_length=.30*bond/factor,
              head_halfwidth=.113*bond/factor,line_width=.074*bond/factor))
    return clean,extra
