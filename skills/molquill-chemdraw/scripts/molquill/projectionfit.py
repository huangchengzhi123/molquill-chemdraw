"""Stereochemical hypotheses for compact cages with visible overpasses.

Only run after the stroke reader has recovered the missing portions of
two crossing bonds. A projection alone admits a mirror image. Require
consistent depth at every explicit overpass, repeated geometries, and
agreement with separately printed stereomarks. Never propagate a proposed
configuration to an acyclic centre or one with a wavy bond.
"""
from collections import defaultdict
import numpy as np
from rdkit import Chem,rdBase
from rdkit.Chem import rdDistGeom
from .parity import wedge_sign


def intersection(a,b,c,d):
    m=np.column_stack((b-a,c-d))
    if abs(np.linalg.det(m))<.055:return None
    t=np.linalg.solve(m,c-a)
    if t.min()<=.041 or t.max()>=.959:return None
    return t


def _fits(m,xy,cross,sites,*,trials=18):
    near={i for r in m.GetRingInfo().AtomRings() if set(r).intersection(sites) for i in r}
    anchor=near|{a.GetIdx() for i in near for a in m.GetAtomWithIdx(i).GetNeighbors() if a.GetAtomicNum()!=1}
    ix=sorted(anchor)
    if max(ix)>=len(xy) or len(ix)<7: return
    weights=np.array([1. if a in near else .56 for a in ix])
    target=xy[ix]*np.array([1.,-1.])
    target-=np.average(target,axis=0,weights=weights)
    fixed={a.GetIdx():int(a.GetChiralTag()) for a in m.GetAtoms() if a.GetIdx() in near and a.GetChiralTag()}
    t=Chem.Mol(m)
    t.RemoveAllConformers()
    for bond in t.GetBonds():bond.SetBondDir(Chem.BondDir.NONE)
    t=Chem.AddHs(t)
    p=rdDistGeom.ETKDGv3()
    p.randomSeed=68423
    p.maxIterations=40
    p.numThreads=1
    p.useSmallRingTorsions=True
    with rdBase.BlockLogs():
        seeds=list(rdDistGeom.EmbedMultipleConfs(t,trials,p))
    for seed in seeds:
        xyz=t.GetConformer(seed).GetPositions()
        xyz-=np.average(xyz[ix],axis=0,weights=weights)
        # Estimate two orthogonal camera axes by taking the polar factor
        # of the least-squares transform. Fit one common positive scale.
        x=xyz[ix]
        transform=np.linalg.lstsq(x*weights[:,None],target*weights[:,None],rcond=None)[0]
        u,s,v=np.linalg.svd(transform,full_matrices=False)
        if s[-1]<.12*s[0]:continue
        axes=u@v
        face=xyz@axes
        scale=((face[ix]*target).sum(1)@weights)/((face[ix]**2).sum(1)@weights)
        err=np.sqrt(np.average(((scale*face[ix]-target)**2).sum(1),weights=weights))
        if not 0<scale<1.86 or not err<.43:continue
        z=xyz@np.cross(*axes.T)*scale
        gaps=[]
        for i,j,l,h in cross:
            ts=intersection(xy[i],xy[j],xy[l],xy[h])
            if ts is None:break
            a,b=ts
            gaps.append(z[i]+a*(z[j]-z[i])-z[l]-b*(z[h]-z[l]))
        if len(gaps)!=len(cross) or min(gaps)<.24:continue
        Chem.AssignStereochemistryFrom3D(t,seed)
        if any(int(t.GetAtomWithIdx(i).GetChiralTag())!=tag for i,tag in fixed.items()):continue
        marks=tuple(int(t.GetAtomWithIdx(i).GetChiralTag()) for i in sites)
        if set(marks)<={1,2}:yield marks,float(err),list(map(float,gaps))

def _choose_bonds(mol,sketch,xy,sites):
    reserved={frozenset((i,j))for i,j,e in sketch.links if e.kind in ("hash","wedge")}
    options={}
    for i in sites:
        choices=[]
        for j,e in sketch.nodes[i].edges:
            if e.double or e.kind not in ("plain","bold") or frozenset((i,j)) in reserved:continue
            area=abs(wedge_sign(mol,xy,i,j,"wedge"))
            if area<.22:continue
            score=area+.5*(j not in sites)+.48*(e.kind!="bold")+.33*min(e.length,1)
            choices.append((score,j))
        options[i]=sorted(choices,reverse=True)
    selected={}
    def visit(order):
        if not order:return True
        i=order[0]
        for _,j in options[i]:
            if selected.get(j)==i:continue
            selected[i]=j
            if visit(order[1:]):return True
            del selected[i]
        return False
    if not visit(sorted(sites,key=lambda i:len(options[i]))):
        raise ValueError("Ambiguous wedge placement on projected cage.")
    return selected

def infer(mol,sketch):
    xy=np.array([n.xy for n in sketch.nodes])
    cross=[]
    for a,b,e in sketch.links:
        if not e.rear:continue
        under=[(i,j,a,b) for i,j,f in sketch.links if f.kind=="bold"
               and len({i,j,a,b})==4 and intersection(xy[i],xy[j],xy[a],xy[b]) is not None]
        if len(under)!=1:raise ValueError("Unresolved rear stroke at a projected crossing.")
        cross.extend(under)
    if len(cross)<2 or len({(i,j) for i,j,_,_ in cross})<2 or mol.GetNumAtoms()>48:
        raise ValueError("Insufficient depth constraints for an automatic cage assignment.")
    potential={int(s.centeredOn) for s in Chem.FindPotentialStereo(mol)
               if str(s.type)=="Atom_Tetrahedral" and str(s.specified)=="Unspecified"}
    sites=sorted(i for i in potential if i<len(xy) and mol.GetAtomWithIdx(i).GetAtomicNum()==6
                 and sum(b.IsInRing() for b in mol.GetAtomWithIdx(i).GetBonds())>=3
                 and not any(e.kind=="wavy" for j,e in sketch.nodes[i].edges))
    if not 2<=len(sites)<=7:raise ValueError("Inspect the unresolved junctions in this cage.")
    fits=defaultdict(list)
    for marks,err,gaps in _fits(mol,xy,cross,sites):
        fits[marks].append((err,gaps))
    winners=sorted((min(rows),marks) for marks,rows in fits.items())
    if not winners or len(fits[winners[0][1]])<3 or (len(winners)>1 and winners[1][0][0]-winners[0][0][0]<.13):
        raise ValueError("Crossing depths or stereomarks do not resolve one consistent cage.")
    (err,gaps),marks=winners[0]
    preferred=_choose_bonds(mol,sketch,xy,sites)
    for i,tag in zip(sites,marks,strict=True):
        mol.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.values[tag])
    Chem.AssignStereochemistry(mol,cleanIt=True,force=True)
    if any(not mol.GetAtomWithIdx(i).GetChiralTag() for i in sites):
        raise ValueError("Lost a provisional stereocentre on the cage.")
    return [dict(vertex=i,outside=preferred[i],position="Projected bridgehead, check crossing order",
                 overpasses=cross,depth_gaps=np.round(gaps,3).tolist(),fit_rms=round(err,4),
                 consistent_fits=len(fits[marks])) for i in sites]
