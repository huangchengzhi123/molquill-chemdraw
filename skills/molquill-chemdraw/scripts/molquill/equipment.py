"""Recognise labelled flow hardware as illustration, never as an organic graph."""

import numpy as np
from .glyphs import words
from .schema import Vector


def _hue(p,rgb):
    x,y=p.lo.astype(int)
    w,h=p.ext.astype(int)
    return np.mean(np.ptp(rgb[y:y+h,x:x+w,:3][p.mask], axis=1)>24)

def _plumbing(rgb,dims,bond,factor,vectors):
    """Approximate long coloured tubes. The symbols carry no molecular identity."""
    import cv2
    pix=rgb[:,:,:3]
    saturated=(np.ptp(pix,2)>16)&(pix.min(2)<193)
    limit=len(vectors)+90
    def rule(a,b,width,tone,angle=None):
        if len(vectors)>=limit:return
        vectors.append(Vector(kind="arc" if angle else "rule",start=(np.asarray(a)/dims).round(6).tolist(),
            end=(np.asarray(b)/dims).round(6).tolist(),line_width=round(float(np.clip(width/factor,.07,6)),4),
            color="#"+"".join(f"{int(v):02X}"for v in tone),sweep=angle))
    for axis in (0,1):
        extent=round(1.06*bond)
        kernel=np.ones((1,extent) if axis==0 else (extent,1),np.uint8)
        opened=cv2.morphologyEx(saturated.astype(np.uint8),cv2.MORPH_OPEN,kernel)
        _,_,areas,_=cv2.connectedComponentsWithStats(opened)
        for x,y,w,h,_ in areas[1:]:
            if min(w,h)>.19*bond:continue
            tile=pix[y:y+h,x:x+w]
            tone=np.median(tile[opened[y:y+h,x:x+w]>0],axis=0)
            a=np.array([x,y],float)
            b=a+[w,h]
            a[1-axis]=b[1-axis]=(a[1-axis]+b[1-axis])*.5
            rule(a,b,min(w,h),tone)
    # Coils give several parallel lobes on both sides of a common axis.
    mask=cv2.morphologyEx(saturated.astype(np.uint8),cv2.MORPH_CLOSE,np.ones((3,3),np.uint8))
    _,_,areas,_=cv2.connectedComponentsWithStats(mask)
    for x,y,w,h,area in areas[1:]:
        if not 2*bond<w<4.3*bond or not 2*bond<h<5*bond or area<.10*w*h:continue
        tile=mask[y:y+h,x:x+w]
        if not .15<tile.mean()<.6:continue
        tone=np.median(pix[y:y+h,x:x+w][tile>0],axis=0)
        for t in np.linspace(y+.2*h,y+.8*h,5):
            for sign in (1,-1):
                rule([x,t],[x+w,t],.089*bond,tone,sign*87)
    return

def apparatus(parts,chars,rgb,bond,fs,factor,omit,vectors,trace):
    if len(chars)<24:return []
    rows=words(chars,fs,gap=.2)
    def name(row):
        return "".join(g.char for g in row).lower().replace("l","i")
    cues=[r for r in rows if name(r) in ("pump","reactors","mixer","tubing","reactor","injection")]
    if len(set(map(name,cues)))<3:return []
    dims=np.array(rgb.shape[1::-1])
    # Distinguish large pipes from a coloured ring system: a long narrow
    # stroke and at least two disconnected, strongly coloured assemblies.
    pipes=[p for p in parts if max(p.ext)>6*bond and min(p.ext)>2*bond and
        p.density<.175 and _hue(p,rgb)>.05]
    if len(pipes)<2:return []
    symbols=[p for p in parts if 2.35*bond<p.ext[0]<3.7*bond and
             1.31<p.ext[0]/p.ext[1]<1.67 and .043<p.density<.115]
    if len(symbols)<2:return []
    # Require duplicate injection symbols with the same dimensions.
    symbols=[p for p in symbols if any(p.idx!=q.idx and np.max(abs(p.ext-q.ext))<.15*bond for q in symbols)]
    if not symbols:return []
    excluded=set(p.idx for p in pipes+symbols)
    for p in parts:
        if any(np.all(p.lo>=s.lo) and np.all(p.hi<=s.hi) for s in symbols):
            excluded.add(p.idx)
            continue
        if any(abs(p.mid[0]-g[0].pos[0])<2.4*fs and .87*fs<g[0].pos[1]-p.mid[1]<5*fs and
               max(p.ext)>1.3*fs and p.density>.31 for g in cues):
            excluded.add(p.idx)
        if (min(p.ext)>1.71*bond and p.density>.22 and _hue(p,rgb)>.21):
            excluded.add(p.idx)
        if min(p.ext)>2.84*fs:continue
        if p.mid[1]<1.55*fs and p.ext[1]>.54*fs and _hue(p,rgb)>.7:
            excluded.add(p.idx)
    # Repeated colour-coded headings can include a low-saturation shade.
    tops=[p for p in parts if p.mid[1]<1.55*fs and p.ext[1]>.53*fs and p.ext[0]<1.35*fs]
    if sum(p.idx in excluded for p in tops)>=5:
        excluded.update(p.idx for p in tops)
    # Round pump ports inside a larger pipeline are disconnected ink.
    for p in parts:
        if not .21*bond<min(p.ext)<=max(p.ext)<.54*bond or abs(p.ext[0]-p.ext[1])>.04*bond:continue
        if any(np.all(s.lo<p.mid) and np.all(p.mid<s.hi) for s in pipes):
            x,y=(p.mid-np.array([.43,.43])*bond).round().astype(int)
            r=round(.86*bond)
            if min(x,y)<0:continue
            if any(s.mask[max(0,y-int(s.lo[1])):y+r-int(s.lo[1]),max(0,x-int(s.lo[0])):x+r-int(s.lo[0])].any()
                   for s in pipes if np.all(s.lo<p.mid) and np.all(p.mid<s.hi)):
                excluded.add(p.idx)
    omit.update(excluded)
    trace.setdefault("annotation_only",[]).append(dict(
        components=sorted(excluded),
        reason="Flow apparatus, including pump symbols. The molecular inventory excludes equipment. Tubing is approximate. See source for the process schematic."))
    trace.setdefault("warnings",[]).append("Partial flow diagram. Only the chemical graphs are targets. Verify all equipment, captions and units against the original. Do not use the transcription as a protocol.")
    _plumbing(rgb,dims,bond,factor,vectors)
    return []
