"""Offline anchor editor for independently identified structures. No recognition or writes from JS."""

import base64
import hashlib
import json

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from .chemistry import resolve


def atom_order(mol):
    """Bind coordinates to the supplied isomer and atom ordering."""
    indexed = Chem.Mol(mol)
    for atom in indexed.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    value = Chem.MolToSmiles(indexed, isomericSmiles=True, canonical=True)
    return hashlib.sha256(value.encode("ascii")).hexdigest()


def check_order(region, mol):
    if region.atom_order_sha256 and region.atom_order_sha256 != atom_order(mol):
        raise ValueError(
            "Atom order or identity changed. Reopen trace with a new verified reference."
        )
    if region.points and len(region.points) != mol.GetNumAtoms():
        raise ValueError("Coordinate count differs from the supplied graph")


def diagram(region, index):
    """Number the atoms in RDKit input order, independent of the source orientation."""
    identity = region.identity()
    if identity is None:
        return None
    entry = resolve(identity)
    mol = Chem.Mol(entry.mol)
    check_order(region, mol)
    order = atom_order(mol)
    n = mol.GetNumAtoms()
    if n > 240:
        raise ValueError("Trace supports up to 240 atoms per reference.")
    rdDepictor.Compute2DCoords(mol, canonOrient=True, forceRDKit=True)
    width, height = (1200, 840) if n < 40 else (1800, 1350)
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.padding = 0.095
    opts.addAtomIndices = True
    opts.includeMetadata = False
    opts.annotationFontScale = 0.7
    opts.maxFontSize = 64
    opts.bondLineWidth = 3.5
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    positions = [drawer.GetDrawCoords(i) for i in range(n)]
    stereo = dict(
        Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    )
    labels = []
    for a in mol.GetAtoms():
        i = a.GetIdx()
        isotope = str(a.GetIsotope()) if a.GetIsotope() else ""
        charge = f"{a.GetFormalCharge():+d}" if a.GetFormalCharge() else ""
        suffix = f" · {stereo[i]}" if i in stereo else ""
        labels.append(f"{i}  {isotope}{a.GetSymbol()}{charge}{suffix}")
    return {
        "index": index,
        "formula": entry.formula,
        "name": entry.expected,
        "labels": labels,
        "order": order,
        "dimensions": [width, height],
        "atoms": [[round(p.x, 4), round(p.y, 4)] for p in positions],
        "bonds": [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in mol.GetBonds()],
        "png": base64.b64encode(drawer.GetDrawingText()).decode("ascii"),
    }


def editor(capture_data, recipe):
    """Return one self-contained editor plus a relative link to the unmodified audit image."""
    models = [d for i, region in enumerate(recipe.molecules) if (d := diagram(region, i))]
    if not models:
        raise ValueError("Trace needs at least one independent name, InChI or isomeric SMILES")
    info = capture_data.info
    doc = recipe.model_dump(exclude_none=True, exclude_defaults=True)
    doc.update(source_sha256=info["sha256"], source_page=info["page"], source_box=info["box"])
    data = json.dumps(
        [doc, models, list(capture_data.image.size)],
        ensure_ascii=True,
        allow_nan=False,
        separators=(",", ":"),
    )
    # Untrusted captions must stay inert even inside an inline script.
    safe = data.replace("<", r"\u003c").replace(">", r"\u003e").replace("&", r"\u0026")
    return _TEMPLATE.replace("/*CONFIG*/null", safe).encode("utf-8")


_TEMPLATE = r"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src 'self' data: file:; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>MolQuill · 原子定位</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f7f7f2;color:#15313d;font:15px/1.62 system-ui,"Microsoft YaHei",sans-serif}
main{width:min(1460px,94%);margin:0 auto 56px}header,.bar,.actions{display:flex;align-items:center;gap:12px;flex-wrap:wrap;justify-content:space-between}
header{padding:19px 0;border-bottom:1px solid #c9dcd8}.mark{font:bold 27px Georgia;color:#0b4447}.k{font:700 12px/1.4 Consolas,monospace;letter-spacing:.11em;color:#00766a}
h1{font-size:clamp(26px,3vw,44px);margin:30px 0 6px;letter-spacing:-.032em;line-height:1.3}
p{margin:8px 0 18px}h2{font-size:17px;margin:0}button,select{font:inherit;border:1px solid #9cbcb7;border-radius:7px;background:#fff;color:#105554;padding:7px 12px;max-width:100%}
button{cursor:pointer;font-weight:600}button:focus-visible,select:focus-visible{outline:3px solid #ed983e}button:hover{background:#ebf5f2}button:disabled{opacity:.49;cursor:default}
button.main{background:#006e65;color:#fff;border-color:#006e65}button.main:hover{background:#00544c}
.grid{display:grid;grid-template-columns:minmax(300px,35fr) minmax(0,65fr);gap:16px;align-items:start}
.panel{border:1px solid #c7dcd7;background:white;border-radius:14px;padding:19px;min-width:0}
.card{overflow-wrap:anywhere;font:13px/1.5 Consolas,monospace;color:#486672;margin:8px 0 10px}
.rail{background:#eaf4f0;border:1px solid #cbdfdb;padding:15px;border-radius:12px;margin-top:16px}
.board{overflow:auto;background:#f3f7f6;border:1px solid #deebe8;border-radius:8px;max-height:65vh;margin:13px 0}
.art{position:relative;line-height:0;background:white;user-select:none;cursor:crosshair}
img{width:100%;height:auto;pointer-events:none}svg{position:absolute;inset:0;width:100%;height:100%;overflow:hidden}
.actions{gap:7px;justify-content:flex-start}small,.small{font-size:13px;color:#516972}
#source{min-width:100%}#status{font-weight:650;color:#00695f}#message{color:#a9234e;min-height:1.8em;margin:8px 0}
#done{accent-color:#006e65}code{color:#005b56;font-size:14px;overflow-wrap:anywhere}
#atom{width:111px}details{margin-top:18px}summary{cursor:pointer;color:#085e5b;font-weight:bold}
#zoom{width:95px;accent-color:#00766a}.badge{font:600 13px Consolas,monospace;color:#057166}
@media(max-width:850px){.grid{display:block}.panel{padding:13px;margin-bottom:12px}#guide{max-width:450px;margin:auto}.board{max-height:52vh}header{padding:14px 0}.mark{font-size:23px}}
</style></head><body><main>
<header><span class="mark">MolQuill</span><span class="k">TRACE　 /　 ATOM PLACEMENT</span><span id="page" class="badge"></span></header>
<h1>把已知结构对准原图。</h1>
<p>先选编号，再点原图中对应的原子。可逐个定位，或先选两处相距较远的位置，再试用整图拟合。参考图的位置和朝向由计算生成，化学结构以你提供的独立参照为准。</p>
<div class="grid">
<div class="panel">
<div class="bar"><h2>01　选择参照原子</h2><select id="molecule" aria-label="选择分子"></select></div>
<p class="card" id="identity"></p>
<div id="guide" class="art"><img id="moleculeImg" alt="带原子编号的参照结构"><svg id="cursor" aria-label="当前参照原子"></svg></div>
<div class="bar"><label>原子编号　<select id="atom"></select></label><span id="count" class="badge"></span></div>
<p class="small">也可直接点击参照图中的原子。编号从 0 开始。未给定的手性标为 ?。显示为缩写的基团也要在展开结构中保留。</p>
</div>
<div class="panel">
<div class="bar"><h2>02　定位到原图</h2><label>缩放　<input id="zoom" type="range" min="100" max="450" step="25" value="100"></label>
<label class="small"><input id="visible" type="checkbox" checked> 显示连线</label></div>
<div class="board"><div class="art" id="source"><img alt="用户提供的原图" src="reference.png"><svg id="marks" aria-label="定位标记"></svg></div></div>
<div class="actions">
<button id="fit" class="main">拟合剩余原子</button><button id="undo">撤销一步</button><button id="clear">重置本分子</button>
</div>
<div id="message" role="alert"></div>
<div id="status" role="status"></div>
<p class="small">实心青点表示手动位置，空心玫红点表示估计位置。选中编号后再点原图可以修正任意位置。连线仅辅助判断相对位置，不表示键级、楔线或手性。</p>
</div></div>
<div class="rail">
<div class="bar"><label><input id="done" type="checkbox"> 我已核对本次定位，包括每个估计位置。</label>
<button class="main" id="save" disabled>导出定位文件 ↓</button></div>
<div class="small" id="summary"></div></div>
<details open><summary>怎样在 ChemDraw 中继续编辑？</summary>
<p>将下载的 <code>traced.json</code> 交给 AI，说明使用相同原图和新的输出目录，或运行 <code>molquill replicate --input 原图文件 --map traced.json --out traced-drawing</code>。打开新文件夹的 <code>review.html</code>，核对楔线、双键方向、每个标签和电荷，再用 ChemDraw 编辑生成的 CDXML。</p>
<p>拟合只对参照作等比缩放、旋转和平移，不会翻转手性。参考姿势不同时请逐个定位。未修改的分子沿用原标注，其余区域仍可能需要光学识别。每份定位图稿都会保留待复核状态。</p>
</details>
</main><script>
"use strict";
const [blueprint,models,dimensions]=/*CONFIG*/null;
const $=id=>document.getElementById(id);
const [width,height]=dimensions;
const fixed=v=>Math.round(v*1e7)/1e7;
function project(model,points){
 const ids=points.map((p,i)=>p?i:-1).filter(i=>i>=0);
 if(ids.length<2)throw Error("请先定位至少两个不同的原子。");
 const mean=f=>ids.reduce((s,i)=>s+f(i),0)/ids.length;
 const x=mean(i=>model.atoms[i][0]),y=mean(i=>model.atoms[i][1]);
 const u=mean(i=>points[i][0]*width),v=mean(i=>points[i][1]*height);
 let d=0,a=0,b=0;
 for(const i of ids){
   const dx=model.atoms[i][0]-x,dy=model.atoms[i][1]-y;
   const du=points[i][0]*width-u,dv=points[i][1]*height-v;
   a+=dx*du+dy*dv;b+=dx*dv-dy*du;d+=dx*dx+dy*dy;
 }
 if(d<1e-8||Math.hypot(a,b)/d<1e-6)throw Error("两处位置过近，请换用相距较远的两个原子。");
 const out=model.atoms.map(([ax,ay],i)=>points[i]||[
   fixed((u+(a*(ax-x)-b*(ay-y))/d)/width),
   fixed((v+(b*(ax-x)+a*(ay-y))/d)/height)]);
 if(out.some(p=>p.some(z=>z<0||z>1)))throw Error("拟合超出图像边缘。请调整定位点或逐个定位。");
 return out;
}
function state(model){
 const row=blueprint.molecules[model.index],p=row.points;
 const pins=model.atoms.map((_,i)=>p&&(!row.anchor_atoms||row.anchor_atoms.includes(i))?p[i]:null);
 return {pins,placed:p||null,dirty:false,history:[]};
}
const states=models.map(state);
let which=0,selected=0;
const here=()=>states[which], model=()=>models[which];
function take(s){
 s.history.push([s.pins.slice(),s.placed,s.dirty]);
 if(s.history.length>250)s.history.shift();
 s.dirty=true;
}
function documentData(){
 const data=JSON.parse(JSON.stringify(blueprint));
 for(const [idx,s] of states.entries()){
   if(!s.dirty)continue;
   const m=models[idx],row=data.molecules[m.index];
   const coords=s.placed||s.pins;
   if(coords.some(p=>!p))throw Error("请先完成所有改动过的分子，或重置未完成的分子。");
   if(new Set(coords.map(p=>p.join(","))).size!==coords.length)throw Error("存在重叠的原子，需要重新定位。");
   const anchors=s.pins.map((p,i)=>p?i:-1).filter(i=>i>=0);
   row.points=coords;row.atom_order_sha256=m.order;
   delete row.anchor_atoms;delete row.transfer_skeleton;delete row.exclude;
   if(anchors.length<coords.length)row.anchor_atoms=anchors;
 }
 return data;
}
function add(layer,tag,attrs,text){
 const el=document.createElementNS("http://www.w3.org/2000/svg",tag);
 for(const [k,v] of Object.entries(attrs))el.setAttribute(k,v);
 if(text!==undefined)el.textContent=text;
 layer.appendChild(el);
}
function relative(e,el){
 const box=el.getBoundingClientRect();
 return [fixed(Math.max(0,Math.min(1,(e.clientX-box.left)/box.width))),fixed(Math.max(0,Math.min(1,(e.clientY-box.top)/box.height)))];
}
function choose(v){
 which=v;selected=Math.max(0,here().pins.findIndex(p=>!p));
 const m=model();
 $("identity").textContent=m.formula+"   /   "+m.name;
 $("moleculeImg").src="data:image/png;base64,"+m.png;
 $("atom").replaceChildren();
 m.labels.forEach((name,i)=>$("atom").appendChild(new Option(name,i)));
 $("message").textContent="";paint();
}
function paint(){
 const m=model(),s=here(),coords=s.placed||s.pins;
 const count=s.pins.filter(Boolean).length,filled=coords.filter(Boolean).length;
 $("atom").value=String(selected);
 $("count").textContent=count+" / "+m.atoms.length+" 处手动定位";
 const cursor=$("cursor"),marks=$("marks");
 cursor.replaceChildren();marks.replaceChildren();
 cursor.setAttribute("viewBox","0 0 "+m.dimensions.join(" "));
 const [gx,gy]=m.atoms[selected];
 add(cursor,"circle",{cx:gx,cy:gy,r:31,stroke:"#b32051","stroke-width":6,fill:"#fe376619"});
 const w=$("source").clientWidth||600,h=w*height/width;
 marks.setAttribute("viewBox","0 0 "+w+" "+h);
 const [l,t,r,b]=blueprint.molecules[m.index].box||[0,0,1,1];
 if(l>0||t>0||r<1||b<1)add(marks,"rect",{x:l*w,y:t*h,width:(r-l)*w,height:(b-t)*h,fill:"none",stroke:"#007167","stroke-width":1.4,"stroke-dasharray":"7 5"});
 if($("visible").checked){
   for(const [i,j] of m.bonds){
     const p=coords[i],q=coords[j];
     if(p&&q)add(marks,"line",{x1:p[0]*w,y1:p[1]*h,x2:q[0]*w,y2:q[1]*h,stroke:"#007d76","stroke-width":2.8,opacity:.7});
   }
   coords.forEach((p,i)=>{
     if(!p)return;
     const x=p[0]*w,y=p[1]*h,c=s.pins[i]?"#00746c":"#b32256";
     add(marks,"circle",{cx:x,cy:y,r:i===selected?9:6,stroke:c,"stroke-width":2,fill:s.pins[i]?c:"#ffffffc5"});
     add(marks,"text",{x:x+7,y:y-7,"font-weight":700,"font-size":12,stroke:"white","stroke-width":3,"paint-order":"stroke",fill:c},i);
   });
 }
 $("fit").disabled=count<2||count===coords.length;
 $("undo").disabled=!s.history.length;
 $("status").textContent=filled===coords.length?"本分子共 "+filled+" 个原子，含 "+(filled-count)+" 个估计位置。请逐个核对。":"请在原图中点选原子 "+m.labels[selected]+" 的位置。";
 const edited=states.filter(q=>q.dirty),ready=edited.every(q=>(q.placed||q.pins).every(Boolean));
 $("save").disabled=!$("done").checked||!edited.length||!ready;
 $("summary").textContent="已改动 "+edited.length+" 个分子。其余 "+(blueprint.molecules.length-edited.length)+" 个保留原标注。"+(!ready?" 还有未定位的原子。":"");
}
function change(fn){
 $("message").textContent="";
 try{fn();$("done").checked=false;}catch(err){$("message").textContent=err.message;}
 paint();
}
$("page").textContent="P."+blueprint.source_page+"   /   "+width+" × "+height;
models.forEach((m,i)=>$("molecule").appendChild(new Option("分子 "+(m.index+1)+" · "+m.formula,i)));
$("molecule").onchange=()=>choose(Number($("molecule").value));
$("atom").onchange=()=>{selected=Number($("atom").value);paint()};
$("guide").onclick=e=>{
 const [x,y]=relative(e,$("guide")),m=model(),[w,h]=m.dimensions;
 const dist=m.atoms.map(([u,v])=>Math.hypot(u-x*w,v-y*h));
 selected=dist.indexOf(Math.min(...dist));paint();
};
$("source").onclick=e=>change(()=>{
 const p=relative(e,$("source")),s=here();
 take(s);s.pins[selected]=p;
 if(s.placed){s.placed=s.placed.slice();s.placed[selected]=p;}
 const next=s.pins.findIndex(v=>!v);
 if(next>=0)selected=next;
});
$("fit").onclick=()=>change(()=>{const s=here(),placed=project(model(),s.pins);take(s);s.placed=placed;});
$("undo").onclick=()=>change(()=>{const s=here();if(s.history.length)[s.pins,s.placed,s.dirty]=s.history.pop()});
$("clear").onclick=()=>change(()=>{const s=here();take(s);Object.assign(s,state(model()),{history:s.history});selected=0;});
$("zoom").oninput=()=>{$("source").style.width=$("zoom").value+"%";paint()};
$("visible").onchange=paint;$("done").onchange=paint;
$("save").onclick=()=>{
 if($("save").disabled)return;
 try{
   const url=URL.createObjectURL(new Blob([JSON.stringify(documentData(),null,2)],{type:"application/json"}));
   const a=document.createElement("a");a.href=url;a.download="traced.json";a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
 }catch(err){$("message").textContent=err.message;}
};
window.addEventListener("resize",paint);
choose(0);
</script></body></html>"""
