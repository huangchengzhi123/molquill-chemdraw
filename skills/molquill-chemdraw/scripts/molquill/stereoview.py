"""Build an offline, addressable site review for each automatic reconstruction."""

import json


def render(data):
    # Keep all data inert. The source may contain arbitrary text.
    body = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return _PAGE.replace("__DATA__", body.replace("<", r"\u003c")).encode("utf-8")


_PAGE = r"""<!doctype html>
<html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src 'self' file: data:; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>MolQuill · 逐中心核对</title>
<style>
:root{color-scheme:light;--ink:#122d36;--green:#00695f;--paper:#f6f7f3;--edge:#d6dfdc;--sub:#536871;--red:#a93048;--amber:#905002}
*{box-sizing:border-box}body{background:var(--paper);color:var(--ink);font:15px/1.6 system-ui,"Microsoft YaHei",sans-serif;margin:0}
main{margin:auto;max-width:1310px;padding:20px clamp(12px,3vw,44px) 32px}
a{color:var(--green);text-decoration-thickness:1px;text-underline-offset:4px}
.mast,.row,.count{display:flex;align-items:center;gap:10px;flex-wrap:wrap;justify-content:space-between}
.mast{border-bottom:1px solid #aabfba;padding:0 0 13px;font-size:13px}.logo{font:700 21px Georgia,serif;letter-spacing:.02em}
.over{font:600 11px/1.5 ui-monospace,monospace;color:var(--green);letter-spacing:.13em}
h1{font-size:clamp(24px,3.1vw,35px);margin:14px 0 0;letter-spacing:-.04em}h2{font-size:18px;margin:0}
p{margin:4px 0 10px}.sub,small{color:var(--sub);font-size:13px}.count{gap:18px;padding:8px 0}
.count b{display:block;font:600 24px/1.13 ui-monospace,monospace}.count small{font-size:12px}
.deck{display:grid;grid-template-columns:246px minmax(0,1fr);gap:16px;margin-top:16px}
article,aside{border:1px solid var(--edge);background:white;border-radius:14px;min-width:0}
aside{padding:12px;display:flex;flex-direction:column;max-height:740px}
button,select{font:inherit;font-size:14px;border:1px solid var(--edge);border-radius:8px;background:white;color:inherit;padding:6px 11px;cursor:pointer}
button:hover,select:hover{background:#eef7f4}button:disabled{opacity:.45;cursor:default}
button:focus-visible,select:focus-visible,input:focus-visible,a:focus-visible{outline:3px solid #49aea0;outline-offset:2px}
select{width:100%}#list{margin-top:10px;overflow:auto;flex:1;min-height:160px}#list button{display:grid;grid-template-columns:42px 1fr auto;gap:4px;align-items:center;width:100%;text-align:left;border-color:transparent;margin-bottom:3px;padding:8px}
#list button[aria-current=true]{background:#e1f2ec;border-color:#aed6cb;color:#005c51}
#list button b,.badge{font:600 18px ui-monospace,monospace}
.bad{color:var(--red)!important}.uncertain{color:var(--amber)!important}
article{padding:clamp(12px,2vw,24px);min-height:430px}
#title{display:flex;gap:10px;align-items:center;flex-wrap:wrap}#cip{font:700 21px ui-monospace,monospace;background:#f1f6f4;border-radius:8px;padding:5px 10px}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:11px;margin:14px 0}
.pane{position:relative;border-radius:8px;border:1px solid var(--edge);overflow:hidden}
.pane header{background:#f6f9f7;font-size:13px;display:flex;justify-content:space-between;align-items:center;padding:6px 12px;color:var(--sub)}
canvas{display:block;width:100%;aspect-ratio:1.2;background:white}.controls input{vertical-align:middle;accent-color:var(--green);max-width:112px}
#note{background:#f0f7f5;color:#113f3f;border-left:3px solid var(--green);padding:9px 12px;margin:13px 0;font-size:14px}
#bridge{padding:10px 12px;background:#f1ecfc;color:#4e3583;border-radius:7px;margin:10px 0;font-size:14px}
#counterparts{padding:9px 12px;background:#edf4ff;color:#244378;border-radius:7px;margin:10px 0;font-size:14px}
#counterparts button{background:white;color:#244378;border-color:#adc6e3;margin:6px 6px 0 0}
#counterparts button:hover{border-color:#244378}
#otherEnd{padding:5px 9px;background:#fff;color:#4e3583;border-color:#b6a4db;margin:4px}
#note.warn{background:#ffeff0;color:var(--red);border-color:var(--red)}
details{margin-top:10px}summary{cursor:pointer;color:var(--green)}code{display:block;overflow-wrap:anywhere;color:#203c48;padding:6px 0}
#alert{padding:8px 13px;margin-top:10px;background:#fff1dc;color:#6c400d;border-radius:7px}
#sample{width:auto;max-width:100%}footer{margin-top:18px}.empty{padding:24px;color:var(--sub)}
@media(max-width:820px){.deck{grid-template-columns:100%;gap:10px}aside{max-height:175px}#list{display:flex;gap:7px;min-height:63px;margin-top:6px}#list button{min-width:156px;grid-template-columns:29px auto auto;padding:6px}article{min-height:0}.count{gap:12px}.count b{font-size:19px}.grid{gap:6px}.pane header{padding:4px 6px}.pane header small{display:none}canvas{aspect-ratio:.95}#sample{font-size:12px}.controls{font-size:13px}.controls input{max-width:85px}}
</style>
<main>
<header class="mast"><div class="logo">MolQuill <span class="over"> / STEREO</span></div><a href="review.html">整图对照 ↗</a></header>
<div class="row"><div><h1>逐中心核对</h1><div class="sub" id="origin"></div></div><div class="count" id="counts"></div></div>
<div hidden id="alert"></div>
<div class="deck">
<aside><select id="filter" aria-label="筛选标记"><option value="all">全部立体位点</option><option value="linked">同连接关系的对应位点</option><option value="bridge">短桥两端</option><option value="generic">通式与截断片段</option><option value="conflict">印刷标注冲突</option><option value="split_outline">轮廓残缺的楔键</option><option value="inside_angle">小夹角内的楔键</option><option value="projection">透视推断</option><option value="racemate">消旋标注</option><option value="unknown">未指定构型</option><option value="tetrahedral">四面体中心</option><option value="double">双键</option></select>
<div id="list" aria-label="位点列表"></div></aside>
<article>
<div class="row"><div id="title"><span id="cip"></span><h2 id="focus"></h2></div><div><button id="prev" aria-label="上一个位点">←</button> <small id="pos"></small> <button id="next" aria-label="下一个位点">→</button></div></div>
<div id="note"></div>
<div id="counterparts" hidden></div>
<div id="bridge" hidden><span id="bridgeInfo"></span> <button id="otherEnd" type="button">查看另一桥头</button></div>
<div class="grid"><div class="pane"><header>文献原图 <small>REFERENCE</small></header><canvas id="ref" aria-label="原图局部"></canvas></div>
<div class="pane"><header><span id="engine"></span><small>DRAWING</small></header><canvas id="fig" aria-label="重绘局部"></canvas></div></div>
<div class="row controls"><label>放大 <input type="range" id="zoom" min="0" max="100" value="55"></label>
<label><input type="checkbox" id="mark" checked> 圈出位置</label>
<select id="sample" aria-label="按结构浏览"></select></div>
<details open><summary id="formula">候选分子</summary><code id="smiles"></code></details>
<details><summary>判断依据与限制</summary><p class="sub" id="explain"></p><p class="sub" id="extra"></p></details>
</article></div>
<footer class="sub">图中圆圈只标示位置。CIP 描述符由候选结构计算，须结合原文复核。顶点从 0 开始，按各自展开的草图编号，与论文编号分开。两张图只做全局缩放和平移，局部可能偏离。混合物、相对构型、轴手性及未指明的构型请查原文和补充材料。
<p><a href="stereo.json">导出位点数据</a>　<a href="recognition.json">笔画证据</a>　<a href="figure.cdxml">可编辑 CDXML</a></p></footer>
</main><script id="data" type="application/json">__DATA__</script><script>
"use strict";
const data=JSON.parse(document.getElementById("data").textContent), $=id=>document.getElementById(id);
const counts=data.counts, seq=[...data.structures], all=[], params=new URLSearchParams(location.search);
(data.generic_diagrams||[]).forEach((v,i)=>seq.push({...v,position:seq.length+1,generic:true,formula:v.open_ends?'截断片段':'含 R 基的通式',smiles:v.symbolic_smiles,notes:[]}));
const words={bond:"键级核对",generic:"图形楔键",split_outline:"残缺楔键",inside_angle:"小夹角楔键",wedge:"楔形键",interpreted:"粗线或线束",geometry:"双键几何",graph:"图示构型",projection:"透视推断",unknown:"未指定",wavy:"波浪键"};
const help={bond:"橙色标出对应键。下方编号为候选结构的规范 SMILES 原子序号，从 0 开始。请逐根核对键级和氢原子位置，注意互变异构和双键移位。",generic:"此处保留了原图的楔键方向。* 代表未确定的取代基或截断处。此处只保留可编辑图形。未计算绝对构型，也不计入分子清单。",split_outline:"与炔键相连的楔形轮廓不完整。此处构型仅为候选，请放大原图，优先查阅该化合物的补充材料。相邻步骤的相似构型只能作为线索。",inside_angle:"楔键落在两根普通键的小夹角内。此处显示的是软件按键方向解读的构型，可能与肉眼读法不同。请对照独立结构和补充材料，参见 IUPAC ST-1.2.3。",wedge:"核查实楔、虚楔和窄端所连原子。相同的轮廓可能对应不同的构型。",interpreted:"程序将粗键或平行短线解释为立体键。先核实它的用途、宽度变化和朝向。",geometry:"根据双键两端取代基的相对位置读取，按优先顺序给出描述符。请核实双键位置及取代基。",graph:"核对中心周围的原子和取代基。",projection:"由环的透视关系补入可编辑立体键。前后面选择属于假设，请用独立结构、晶体或合成关系核对。",unknown:"此处存在潜在立体异构。未擅自指定方向，请查清作者是否有意省略。",wavy:"保留未指定的立体化学。波浪键可能是原图标记，也可能用于防止读回时产生多余构型。"};
function set(id,txt){$(id).textContent=txt}
function make(tag,str,el){let x=document.createElement(tag);x.textContent=str;el.appendChild(x);return x}
const num=n=>String(n).padStart(2,'0'),conf=q=>q&&q.printed&&!q.printed.match;
seq.forEach(m=>{let f=make('option','#'+num(m.position)+' · '+(m.variant_name?m.variant_name+' · ':'')+m.formula+(m.racemate_hint?' · ± '+m.racemate_hint.compound:''),$('sample'));f.value=m.position;
 m.sites.forEach((q,i)=>all.push({m,q,i}));});
for(const [label,val] of [['分子清单',data.structures.length],['已标四面体',counts.tetrahedral_specified],['已标双键',counts.double_specified],['透视推断',counts.projection],['未指定',(counts.double_unknown||0)+(counts.tetrahedral_unknown||0)]]){
 const box=make('div','',$('counts'));make('b',String(val||0),box);make('small',label,box)}
set("origin",(data.page?'第 '+data.page+' 页　':'')+(data.scheme?'Scheme '+data.scheme+'　':'')+'可复核的候选构型');
set("engine",data.engine==="native"?"ChemDraw 回读":"CDXML 预览");
const alerts=[];
if(counts.generic_diagrams)alerts.push('另有 '+counts.generic_diagrams+' 个通式或截断片段，共 '+counts.generic_marked_sites+' 处立体标记。仅作图形保留，未计入上方分子统计。');
if(counts.printed_conflicts)alerts.push(counts.printed_conflicts+" 处印刷标注与图示构型冲突。");
if(counts.split_outline)alerts.push(counts.split_outline+" 处楔键轮廓残缺。");
if(counts.junction_changes)alerts.push("相似稠环的桥头出现 H 和甲基两种画法，涉及 "+counts.junction_changes+" 处。请核查原始研究与分子式。");
if(counts.racemate_structures)alerts.push(counts.racemate_structures+" 个结构附近有消旋标注，图中只画出一种构型。");
if(counts.bridge_alerts)alerts.push(counts.bridge_alerts+' 对短桥两端的局部路径次序需要核实。');
if(counts.inside_angle)alerts.push(counts.inside_angle+" 处楔键画在小夹角内。");
if(alerts.length){$('alert').hidden=false;set('alert',alerts.join(' ')+' 请优先核对原图和补充材料，暂勿用于绝对构型指认。')}
const risky=q=>q?.evidence==='inside_angle'||!!q?.split_paths||!!q?.junction_branch;
let sel, shown, refs=[new Image(),new Image()];
function bridgeAt(m,q){
 const idx=q?.bridge_pairs?.[0], pair=m.short_bridges?.[idx];
 if(!pair)return;
 const other=1-pair.ends.indexOf(q.atoms[0]);
 if(![0,1].includes(other))return;
 return {pair,point:pair.endpoints_px[other],vertex:pair.ends[other]};
}
function paint(){
 if(!sel)return;
 const {m,q}=sel, bb=m.box_bonds,b=data.reference_bond_px, xy=q?q.reference_px:[(bb[0]+bb[2])*.5*b,(bb[1]+bb[3])*.5*b],r=data.alignment;
 const mult=(q?6.9:Math.max(bb[2]-bb[0]+2.4,bb[3]-bb[1]+2.4))*Math.pow(2,(55-$("zoom").value)/37);
 ['ref','fig'].forEach((id,k)=>{
 let img=refs[k],c=$(id),rect=c.getBoundingClientRect();
 if(!img.naturalWidth||rect.width<1)return;
 c.width=Math.max(1,Math.round(rect.width*Math.min(3,devicePixelRatio||1)));c.height=Math.max(1,Math.round(c.width*rect.height/rect.width));
 let g=c.getContext('2d'),scale=Math.min(c.width,c.height)/(b*mult),rad=scale*b*.29;
 let x=c.width/2,y=c.height/2;
 g.fillStyle='#fff';g.fillRect(0,0,c.width,c.height);
 g.translate(x,y);g.scale(scale,scale);g.translate(-xy[0],-xy[1]);
 if(k){g.translate(...r.xy);g.scale(r.scale,r.scale)}
 g.imageSmoothingQuality="high";g.drawImage(img,0,0);g.setTransform(1,0,0,1,0,0);
 if(q?.points&&$("mark").checked){
  const pt=q.points.map(([a,b])=>[x+(a-xy[0])*scale,y+(b-xy[1])*scale]);
  g.beginPath();g.moveTo(...pt[0]);g.lineTo(...pt[1]);g.lineCap="round";
  g.lineWidth=c.width*.046;g.strokeStyle="rgba(225,128,0,.30)";g.stroke();
  for(const p of pt){g.beginPath();g.arc(...p,c.width*.019,0,Math.PI*2);g.lineWidth=c.width*.004;g.strokeStyle="#ac4d00";g.stroke()}
  return;
 }
 if(q&&$("mark").checked){g.beginPath();g.arc(x,y,Math.max(rad,c.width*.03),0,Math.PI*2);
 g.lineWidth=c.width*.011;g.strokeStyle="rgba(255,255,255,.72)";g.stroke();g.lineWidth=c.width*.005;g.strokeStyle=conf(q)?"#b11f47":"#009880";g.stroke();
 const other=bridgeAt(m,q);
 if(other){
  const dx=x+(other.point[0]-xy[0])*scale,dy=y+(other.point[1]-xy[1])*scale;
  g.beginPath();g.arc(dx,dy,Math.max(rad,c.width*.03),0,Math.PI*2);
  g.lineWidth=c.width*.011;g.strokeStyle="rgba(255,255,255,.8)";g.stroke();g.lineWidth=c.width*.005;g.strokeStyle="#7853bf";g.stroke();
 }
 }
 });
}
function showCounterparts(q){
 const box=$('counterparts');box.replaceChildren();box.hidden=!q?.counterparts?.length;
 if(box.hidden)return;
 const names={same:'局部构型一致',opposite:'局部构型相反',only_here:'仅此处已指定',only_there:'仅对方已指定',both_unspecified:'两处均未指定'};
 make('div','同一连接关系下的对应位点 · 可切换核对。图中可能有意并列不同异构体，不能据此补全构型。',box);
 for(const link of q.counterparts){
  const peer=all.find(t=>t.m.position===link.position&&t.i===link.site);
  if(!peer)continue;
  const label=peer.q.cip||(peer.q.specified?'已指定':'?');
  const b=make('button','#'+num(link.position)+' · '+label+' · '+names[link.relation],box);
  b.type='button';
  b.onclick=()=>{
   if(!shown.includes(peer)){$('filter').value='linked';list()}
   choose(peer);
  };
 }
}
function choose(it,scroll=true){
 if(!it)return;
 sel=it;const {m,q,i}=it,n=shown.indexOf(it), warn=conf(q)||risky(q);
 $("sample").value=m.position;
 for(let j=0;j<shown.length;j++)$("list").children[j].setAttribute("aria-current",j===n?"true":"false");
 if(scroll&&n>=0)$("list").children[n].scrollIntoView({block:"nearest",inline:"nearest"});
 set('cip',m.generic?(m.open_ends?'*':'R'):q?(q.cip||(q.specified?"•":"?")):'#'+num(m.position));
 set('focus',q?('#'+num(m.position)+' · '+(q.type=='bond'?'规范原子 ':q.type=="double"?'双键 ':'顶点 ')+q.atoms.join('–')):'整分子');
 set('note',q?((q.printed?('原图标注 '+q.printed.printed+'，计算为 '+q.printed.computed+'。 '):'')+words[q.evidence]+'　'+help[q.evidence]):m.generic?'该图含有未指定的连接位置，未作为具体化合物导出。':'查看整分子。未列出的特殊立体化学仍需人工检查。');
 $('note').className=warn?'warn':'';
 showCounterparts(q);
 const other=bridgeAt(m,q);
 $('bridge').hidden=!other;
 if(other){
  const label=({opposite:'两端路径次序相反',unassigned:'桥头构型未完全指定',review:'路径次序相同，需优先复核'})[other.pair.path_order];
  set('bridgeInfo','紫圈标出另一端 · 顶点 '+other.vertex+'。'+label+'。请沿三条路径核对前后关系，单凭此项无法确定绝对构型。');
  const match=all.find(z=>z.m===m&&z.q.type==='tetrahedral'&&z.q.atoms[0]===other.vertex);
  $('otherEnd').hidden=!match;
  $('otherEnd').onclick=()=>{if(match)choose(match)};
 }
 set('pos',n>=0?(n+1)+' / '+shown.length:'—');
 $('prev').disabled=n<=0;$('next').disabled=n<0||n>=shown.length-1;
 set('formula',m.generic?(m.open_ends?'截断片段　* 表示开放端点，仅作图形保留':'通式　* 为未指定基团，仅作图形保留'):(m.variant_name?'图例 '+m.variant_name+'　':'候选分子　')+m.formula);set('smiles',m.smiles);
 set('explain',q&&q.marks?.length?('草图标记　'+q.marks.map(a=>'→ 顶点 '+a.target+' · '+(a.source_mark||a.mark)).join('，')):'请对照原图确认取代基的连接方式。');
 const mixture=m.racemate_hint?'原图化合物 '+m.racemate_hint.compound+' 附近有消旋标注。请核对归属，单个对映体的图示不能说明对映体纯度。':'';
 const branch=q?.junction_branch?'桥头取代基读作 '+q.junction_branch.branch+'。相似骨架中该位置有不同画法，请逐一核实。':'';
 set('extra',[branch,mixture,m.assumption,...m.notes,...data.warnings].filter(Boolean).join(' '));
 paint();
}
function directedBond(m){
 const key=params.get('bond');
 if(!key||!/^\d{1,3}-\d{1,3}$/.test(key))return;
 const pair=m.visible_bonds?.[key];
 if(!pair)return;
 const b=data.reference_bond_px,points=pair.map(pt=>pt.map(v=>v*b));
 return {m,q:{type:'bond',evidence:'bond',atoms:key.split('-').map(Number),cip:'键级',points,
  reference_px:points[0].map((v,i)=>(v+points[1][i])/2)}};
}
function list(initial=false){
 const opt=$('filter').value;
 shown=all.filter(({m,q})=>opt==='all'||opt==='linked'&&q.counterparts?.length||opt==='bridge'&&q.bridge_pairs?.length||opt==='racemate'&&m.racemate_hint||opt===q.type||opt==="split_outline"&&q.split_paths||opt==="inside_angle"&&q.evidence==="inside_angle"||opt==='projection'&&q.evidence==='projection'||opt==='conflict'&&conf(q)||opt==='unknown'&&!m.generic&&!q.specified);
 $('list').replaceChildren();
 shown.forEach(it=>{
 const {m,q}=it,p=make('button','',$('list'));
 make('b',m.generic?(m.open_ends?'*':'R'):q.cip||(q.specified?'•':'?'),p);make('small',conf(q)?'标注冲突':words[q.evidence],p);make('small','#'+num(m.position)+(m.variant_name?' · '+m.variant.compound:''),p);
 if(conf(q)||risky(q))p.className='bad';else if(m.racemate_hint||!q.specified||q.evidence==='projection')p.className='uncertain';
 p.onclick=()=>choose(it,false);
 });
 if(!shown.length)make('small','该筛选下没有位点。可按结构浏览。',$('list'));
 const m=seq.find(z=>z.position===Number(params.get('mol'))), site=Number(params.get('site'));
 let first=initial&&m?(directedBond(m)||shown.find(v=>v.m===m&&v.i===site)||{m}):shown.find(v=>conf(v.q))||shown.find(v=>risky(v.q))||shown[0]||{m:seq[0]};
 choose(first,false);
 if(shown.includes(first)){$('list').scrollTop=Math.max(0,$('list').children[shown.indexOf(first)].offsetTop-$('list').firstChild.offsetTop-12);$('list').scrollLeft=shown.indexOf(first)*163}
}
$("filter").onchange=()=>list();$("sample").onchange=()=>choose({m:seq[Number($('sample').value)-1]});
$("prev").onclick=()=>choose(shown[shown.indexOf(sel)-1]);$("next").onclick=()=>choose(shown[shown.indexOf(sel)+1]);
document.addEventListener("keydown",e=>{if(["SELECT","INPUT"].includes(e.target.tagName))return;if(e.key==="ArrowRight")$("next").click();if(e.key==="ArrowLeft")$("prev").click()});
$("zoom").oninput=paint;$("mark").onchange=paint;
window.addEventListener('resize',paint);
refs.forEach((im,k)=>{im.onload=paint;im.onerror=()=>{set("alert","未找到原图或预览。请保留整个输出目录。");$('alert').hidden=false};im.src=k?'figure.png':'reference.png'});
list(true);
</script></html>"""
