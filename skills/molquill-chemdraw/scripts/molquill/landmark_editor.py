"""Local, script-contained editor for supplying visible atom and group anchors."""

import json


def editor(info):
    pin = {"source_sha256": info["sha256"], "source_page": info["page"], "source_box": info["box"]}
    return PAGE.replace(
        "/*PIN*/null", json.dumps(pin, allow_nan=False).replace("<", r"\u003c")
    ).encode()


PAGE = r"""<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src 'self' file:; base-uri 'none'; form-action 'none'">
<title>MolQuill · 原子标点 / Atom landmarks</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f2f5f1;color:#16343b;font:14px/1.65 system-ui,sans-serif}
header,footer,.bar,.group{display:flex;align-items:center;gap:10px;flex-wrap:wrap}
header,footer{padding:14px 22px;justify-content:space-between}header{border-bottom:1px solid #ccdcd5}
strong{font:700 24px Georgia,serif;margin-right:8px}button,select,input{border:1px solid #b8cbc5;border-radius:7px;padding:7px 10px;font:inherit;color:inherit;background:white}
button,select{cursor:pointer}button:hover{background:#e4ede9}button:focus-visible,select:focus-visible,input:focus-visible{outline:3px solid #5989ad}
button.active,#save{background:#006d60;color:#fff;border-color:#006d60}button:disabled{opacity:.52;cursor:auto}
main{padding:12px 22px}.bar{margin:0 0 10px}.group{gap:6px}#label{width:94px}#caption{width:200px}
#view{overflow:auto;height:clamp(310px,60vh,1120px);background:#dae4de;border:1px solid #bbcec8;border-radius:12px}
#board{width:100%;position:relative;margin:0 auto;background:white}img{display:block;width:100%;height:auto;user-select:none}
svg{position:absolute;inset:0;width:100%;height:100%;cursor:crosshair}svg text{paint-order:stroke;stroke-width:3.5px;stroke:#fff;font:700 12px monospace}
#msg{color:#006257;font-weight:600}small,details{color:#506970}details{max-width:910px}summary{cursor:pointer}code{font-family:monospace;overflow-wrap:anywhere}footer{padding-top:0}
@media(max-width:680px){header,main,footer{padding:10px}.bar{gap:5px}button,input,select{padding:5px}#view{height:53vh}}
</style>
<header><div><strong>MolQuill</strong>原子标点 <small> / Atom landmarks</small></div>
<div class="group"><button id="undo">撤销 Undo</button><button id="save">保存地图 Save JSON</button></div></header>
<main>
<div class="bar"><select aria-label="结构 Molecule" id="mol"></select><button id="next">＋ 下一个结构 Next</button>
<div class="group"><button class="active" id="atom">原子 Atom</button><input id="label" aria-label="Label" list="kinds" maxlength="24" value="C">
<datalist id="kinds"><option>C</option><option>O</option><option>OH</option><option>HO</option><option>N</option><option>NH</option><option>H</option><option>Br</option><option>Me</option><option>OMe</option><option>OTBS</option><option>OAc</option></datalist></div>
<button id="move">移点 Move</button><button id="del">删点 Delete</button>
<div class="group"><button id="fix">改键 Bond</button><select id="kind" aria-label="Bond type">
<option>single</option><option>double</option><option>double-left</option><option>double-right</option><option>triple</option><option>wedge</option><option>hash</option><option>bold</option><option>wavy</option><option>omit</option><option>auto</option>
</select></div></div>
<div class="bar"><button id="arrow">箭头 Arrow</button><button id="text">文字 Text</button><input id="caption" placeholder="条件或编号 / Caption" maxlength="200" aria-label="Caption">
<label>字号 pt <input id="fs" type="number" min="1" max="140" step=".1" value="9" style="width:68px"></label>
<label>缩放 Zoom <input type="range" min="100" max="800" value="100" step="25" id="zoom"></label><output id="pct">100%</output>
<button id="toggle">显隐标记 Overlay</button></div>
<div id="view"><div id="board"><img id="paper" draggable="false" src="reference.png" alt="Source crop"><svg id="layer" aria-label="Visual anchors"></svg></div></div>
<div class="bar"><span id="msg" role="status"></span><small id="summary"></small></div>
<details open><summary>标注方法 / Tips</summary>
点击每个可见原子、折点和末端。缩写只点接键的字母，按图输入 OH、HO、MeO 等。每种结构单独建组。键由像素估计，只有需要人工更正时才用“改键”。楔键、虚线键先点窄端。确认后下载 JSON，配合同一张源图运行。
<br>Mark each visible vertex once. Use the attachment letter for printed groups. Start a new group for each molecule. Only override bonds you have checked. Select the narrow end first for wedges. Click a point and then its destination to move it. Escape cancels the first click. Undo removes the latest edit.
<br><code>python scripts/draw.py replicate --input source.png --map landmarks.json --out checked</code>
</details></main>
<footer><small>本地使用 · No upload · Review every inferred bond and group</small><small id="pin"></small></footer>
<script>
"use strict";
const pin=/*PIN*/null,by=id=>document.getElementById(id),layer=by('layer'),chart=by('board');
const fresh=()=>({landmarks:[],reviewed_links:[]});
let data={...pin,method:'landmarks',molecules:[fresh()],captions:[],lines:[]},idx=0,mode='atom',pick=null,snapshots=[],visible=true;
const region=()=>data.molecules[idx],pts=()=>region().landmarks;
const notes={atom:"点击原子或骨架折点 · Mark a vertex",move:"先选点，再点新位置 · Pick a point then its new location",del:"点选本组的标记 · Pick a point to delete",fix:"依次点击两个原子 · Select a pair",arrow:"点击起点与终点 · Tail, then head",text:"点击文字基线左端 · Left baseline"};
const msg=s=>{by('msg').textContent=s};
const modes=Object.keys(notes);
function memory(){snapshots.push(JSON.stringify([data,idx]));if(snapshots.length>80)snapshots.shift()}
function tool(m){mode=m;pick=null;for(const a of modes)by(a).classList.toggle('active',a===mode);redraw()}
function draw(tag,attrs,body=''){
 const el=document.createElementNS('http://www.w3.org/2000/svg',tag);
 for(const [name,v]of Object.entries(attrs))el.setAttribute(name,v);
 el.textContent=body;layer.appendChild(el);
}
const percent=v=>100*v+'%';
function redraw(){
 const select=by('mol');select.replaceChildren();
 data.molecules.forEach((r,i)=>select.appendChild(new Option('#'+(i+1)+' · '+r.landmarks.length+' pts',i)));
 select.value=String(idx);layer.replaceChildren();by('undo').disabled=!snapshots.length;
 by('summary').textContent=data.molecules.length+' groups · '+data.molecules.reduce((n,r)=>n+r.landmarks.length,0)+' points · '+data.lines.length+' arrows · '+data.captions.length+' labels';
 msg(pick===null?notes[mode]:'已选起点 · Select destination / Esc');
 if(!visible)return;
 function line(a,b,col){draw('line',{x1:percent(a[0]),y1:percent(a[1]),x2:percent(b[0]),y2:percent(b[1]),stroke:col,'stroke-width':2.5})}
 data.lines.forEach(l=>{line(l.start,l.end,'#1665ae');draw('circle',{cx:percent(l.end[0]),cy:percent(l.end[1]),r:5,fill:'#1665ae'})});
 data.captions.forEach(t=>draw('text',{x:percent(t.at[0]),y:percent(t.at[1]),fill:'#af4b12'},t.text));
 data.molecules.forEach((r,j)=>{
  r.reviewed_links.forEach(l=>line(...l.atoms.map(i=>r.landmarks[i].at),l.kind==='omit'?'#c13428':'#d18a1c'));
  r.landmarks.forEach((p,i)=>{
   const fill=j!==idx?'#778c99':pick===i?'#e35a22':'#007a6c';
   draw('circle',{cx:percent(p.at[0]),cy:percent(p.at[1]),r:4.3,fill,stroke:'white','stroke-width':1.2});
   if(j===idx)draw('text',{x:percent(p.at[0]),y:percent(p.at[1]),dx:6,dy:-6,fill},i+' '+p.label);
  });
 });
 if(mode==='arrow'&&pick)draw('circle',{cx:percent(pick[0]),cy:percent(pick[1]),r:4,fill:'#d18a1c'});
}
function click(e){
 if(!visible)return msg("请先显示标记 · Show overlay first");
 const r=layer.getBoundingClientRect(),x=(e.clientX-r.left)/r.width,y=(e.clientY-r.top)/r.height;
 const at=[+x.toFixed(7),+y.toFixed(7)];if(Math.min(...at)<0||Math.max(...at)>1)return;
 const a=pts(),d=a.map(p=>Math.hypot((p.at[0]-x)*r.width,(p.at[1]-y)*r.height)),i=d.indexOf(Math.min(...d));
 if(mode==='atom'){
  const label=by('label').value.trim()||'C';
  if(a.length>=240||Math.min(...d)<3)return msg('标记太近或原子过多 · Zoom in or split the group');
  memory();a.push({at,label});by('label').value='C';
 }else if(mode==='arrow'){
  if(!pick){pick=at;return redraw()}
  if(JSON.stringify(pick)===JSON.stringify(at)||data.lines.length>=64)return msg('请检查箭头长度与数量 · Check length or count');
  memory();data.lines.push({start:pick,end:at});pick=null;
 }else if(mode==='text'){
  const text=by('caption').value.trim(),size=Number(by('fs').value);
  if(!text||size<1||size>140||data.captions.length>=160)return msg('请检查文字与字号 · Check text and size');
  memory();data.captions.push({at,text,size,left:true});by('caption').value='';
 }else if(mode==='move'&&pick!==null){
  memory();a[pick].at=at;pick=null;
 }else{
  if(i<0||d[i]>18)return msg('请点选当前组的标记 · Pick a point in this group');
  if(mode==='del'){
   memory();a.splice(i,1);
   region().reviewed_links=region().reviewed_links.filter(l=>!l.atoms.includes(i)).map(l=>({...l,atoms:l.atoms.map(k=>k>i?k-1:k)}));
  }else if(pick===null){pick=i;return redraw()}
  else if(mode==='fix'&&pick!==i){
   memory();const kind=by('kind').value;
   region().reviewed_links=region().reviewed_links.filter(l=>!(l.atoms.includes(i)&&l.atoms.includes(pick)));
   if(kind!=='auto')region().reviewed_links.push({atoms:[pick,i],kind});pick=null;
  }else return msg('选择另一个点 · Pick another point');
 }
 redraw();
}
for(const m of modes)by(m).onclick=()=>tool(m);
by('next').onclick=()=>{if(data.molecules.length>=32||pts().length<2)return msg('每组至少两个点，最多 32 组 · Check group sizes');memory();idx=data.molecules.push(fresh())-1;tool('atom')};
by('mol').onchange=e=>{idx=+e.target.value;pick=null;redraw()};
by('undo').onclick=()=>{if(snapshots.length){[data,idx]=JSON.parse(snapshots.pop());pick=null;redraw()}};
by('toggle').onclick=()=>{visible=!visible;redraw()};
by('zoom').oninput=e=>{chart.style.width=e.target.value+'%';by('pct').textContent=e.target.value+'%'};
by('save').onclick=()=>{
 const molecules=data.molecules.filter(r=>r.landmarks.length);
 if(!molecules.length||molecules.some(r=>r.landmarks.length<2))return msg('每组至少标两个点 · Two points required per group');
 const mapped=molecules.map(r=>{
  const xy=r.landmarks.map(p=>p.at),xs=xy.map(p=>p[0]),ys=xy.map(p=>p[1]);
  return {...r,box:[Math.max(0,Math.min(...xs)-.024),Math.max(0,Math.min(...ys)-.024),Math.min(1,Math.max(...xs)+.024),Math.min(1,Math.max(...ys)+.024)]};
 });
 const a=document.createElement('a');
 a.href=URL.createObjectURL(new Blob([JSON.stringify({...data,molecules:mapped},null,2)],{type:'application/json'}));
 a.download='landmarks.json';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000);
 msg('地图已生成，请核对识别出的键 · Map ready for local replication');
};
by('pin').textContent='Page '+pin.source_page+' · '+pin.source_sha256.slice(0,14);
document.addEventListener('keydown',e=>{if(e.key==='Escape'){pick=null;redraw()}});
layer.addEventListener('click',click);redraw();
</script></html>"""
