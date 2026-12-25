"""An offline, non-destructive region editor for scan bundles."""

import json


def editor(info, seed=None):
    # Source text stays inert in escaped JSON. All UI insertion uses textContent or value.
    context = json.dumps(
        {"source_sha256": info["sha256"], "source_page": info["page"], "source_box": info["box"]},
        allow_nan=False,
    ).replace("<", "\\u003c")
    initial = (
        json.dumps(seed, allow_nan=False, ensure_ascii=True)
        .replace("<", r"\u003c")
        .replace(">", r"\u003e")
        .replace("&", r"\u0026")
    )
    return PAGE.replace("/*SOURCE*/null", context).replace("/*SEED*/null", initial).encode("utf-8")


PAGE = r"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src 'self' file:; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>MolQuill · 标注文献图</title>
<style>
*{box-sizing:border-box}body{background:#f7f9f6;color:#123344;margin:0 auto;max-width:1800px;padding:3vw;font:15px/1.7 "Segoe UI","Microsoft YaHei",sans-serif}
header{display:flex;justify-content:space-between;align-items:center;border-bottom:1px solid #c3d2cd;padding-bottom:12px;color:#006c65}header b{font:700 26px Georgia}h1{font-size:28px;margin:20px 0 0}p{margin:4px 0 15px;color:#435c66}
button,input,select,textarea{font:inherit;border:1px solid #bfd3cc;padding:6px 9px;border-radius:6px;max-width:100%;color:inherit;background:white}button,select{cursor:pointer}button:disabled{opacity:.55;cursor:default}button:focus-visible,select:focus-visible,input:focus-visible{outline:3px solid #d8943a}
.tools{display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin:14px 0}.primary{background:#006a60;color:white;border-color:#006a60}.tools strong{font-size:13px}
main{display:grid;grid-template-columns:minmax(0,1fr) 320px;gap:20px;align-items:start}article{min-width:0}
#view{overflow:auto;border:1px solid #becfc8;max-height:75vh;background:white}#board{position:relative;line-height:0}#source{width:100%;height:auto;user-select:none}svg{width:100%;height:100%;position:absolute;inset:0;touch-action:none;cursor:crosshair}
aside{padding:16px;background:#e8f2ef;border-radius:10px}h2{font-size:17px;margin:0}label{display:block;font-size:13px;font-weight:600;margin-top:10px}aside input,aside select{width:100%;font-weight:400;font-size:14px}small{display:block;line-height:1.6;font-size:13px;color:#476577;margin:6px 0}#counts{font-size:13px;font-weight:600}
#status{color:#8c2b24;min-height:1.75em;font-weight:600;font-size:14px}textarea{display:block;width:100%;font:13px/1.45 monospace;margin-top:8px}details{margin-top:12px}summary{cursor:pointer;color:#006a60}code{word-break:break-all}#remove{color:#952441}
[hidden]{display:none!important}@media(max-width:850px){main{display:block}aside{margin-top:18px}#view{max-height:60vh}h1{font-size:22px}}
</style></head>
<body>
<header><b>MolQuill</b><span id="page"></span></header>
<h1>把一张图拆成可编辑的对象</h1>
<p>选择工具，在图上拖出分子框、箭头或分隔线。文字请点击基线中点。一次只框一个完整分子，图号和条件放在框外。</p>
<div class="tools">
<select id="tool" aria-label="标注工具">
<option value="molecule">框选分子</option><option value="exclude">排除框内干扰</option><option value="caption">添加文字</option><option value="forward">单向箭头</option>
<option value="equilibrium">平衡箭头</option><option value="resonance">双头箭头</option><option value="rule">分隔线</option></select>
<button type="button" id="undo">撤销最后一项</button>
<button type="button" id="next" hidden>下一处待填文字</button>
<button type="button" id="hide" aria-pressed="false">只看原图</button>
<select id="zoom" aria-label="放大原图"><option value="100">适应宽度</option><option value="150">150%</option><option value="200">200%</option><option value="300">300%</option></select>
<span id="counts"></span><button id="save" type="button" class="primary">导出 recipe.json</button>
</div>
<main>
<article>
<div id="view"><div id="board"><img id="source" src="reference.png" draggable="false" alt="扫描的原图"><svg id="layer" xmlns="http://www.w3.org/2000/svg" aria-label="拖动标注原图"></svg></div></div>
<div id="status" role="status"></div>
<details><summary>查看标注数据与下一步</summary>
<p>导出后让 AI 用原文件和 recipe.json 重绘。图中区域使用相对坐标，已记录原文件指纹、页码与截取范围。保留此目录中的 reference.png，刷新页面将清空未导出的编辑。</p>
<code>molquill replicate --input source.pdf --map recipe.json --out replica</code>
<textarea rows="13" id="json" readonly aria-label="区域标注 JSON"></textarea></details>
</article>
<aside>
<h2>当前对象</h2><small id="instructions">先在左侧拖出矩形。触屏可使用边缘滚动条查看大图。</small>
<select id="objects" aria-label="编辑已有对象"></select>
<div id="mol" hidden>
<label>核对依据<select id="idType"><option value="smiles">异构 SMILES</option><option value="name">本地名录中的名称</option><option value="inchi">InChI</option></select></label>
<label>结构或名称，可留空<input id="identity" maxlength="4096" autocomplete="off" placeholder="留空仅生成候选图"></label>
<label>末端缩写<input id="abbr" maxlength="220" autocomplete="off" placeholder="自动，例如 COOH,OAc"></label>
<small>用英文逗号分隔。填入 - 表示展开全部基团。独立参照与识别不符时将暂停出图。</small>
<small>如有相邻结构或图号进入选框，保持选中此分子，切换“排除框内干扰”并拖出橙色区域。只在识别时忽略，原图保持完整。</small>
<button type="button" id="unmask">撤销最后一个排除框</button>
</div>
<div id="caption" hidden>
<label>单行文字<input id="words" maxlength="200" autocomplete="off"></label>
<label>字号，单位磅<input id="size" type="number" min="1" max="140" step="0.5" value="10"></label>
<label><input id="bold" style="width:auto" type="checkbox"> 粗体</label>
<label><input id="formula" style="width:auto" type="checkbox"> 按分子式排版上下标</label>
<label><input id="markup" style="width:auto" type="checkbox"> 手动排上下标，如 Ac_{2}O、k^{obs}</label>
</div>
<div id="line" hidden><p>箭头起点和终点按拖动方向记录。反应物和产物可在 JSON 中指定，序号从 0 开始。</p></div>
<button id="remove" style="margin-top:15px" type="button">移除选中项</button>
<hr style="border:0;border-top:1px solid #bfd3cc;margin:20px 0">
<h2>交付前核对</h2><small>标注是重绘依据。识别后打开 review.html，逐一检查每根双键、楔形键、缩写、电荷、箭头与图注。不要把光学相似度当成化学准确率。</small>
</aside></main>
<script>
"use strict";
const context=/*SOURCE*/null;
const initial=/*SEED*/null;
const $=s=>document.getElementById(s), layer=$("layer"), rows=[];
if(initial){
 const {molecules,lines,captions,...settings}=initial;
 Object.assign(context,settings);
 for(const data of molecules)rows.push({type:"molecule",data});
 for(const data of lines)rows.push({type:"line",data});
 for(const data of captions)rows.push({type:"caption",data});
 $("status").textContent="这些标注是建议。请逐项核对文字、数字、上下标、图注和箭头方向，移除误检。";
}
let hidden=false;
let index=-1, active=null, pointer=null, draft=null;
$("page").textContent="第 "+context.source_page+" 页 · 本地标注";
const point=e=>{
 const r=layer.getBoundingClientRect();
 return [(e.clientX-r.left)/r.width,(e.clientY-r.top)/r.height].map(n=>Math.min(1,Math.max(0,+n.toFixed(6))));
};
function record(){
 const doc={...context,molecules:[],lines:[],captions:[]};
 for(const r of rows){
  const a=r.data;
  if(r.type==="molecule")doc.molecules.push(a);
  else if(r.type==="caption")doc.captions.push(a);
  else doc.lines.push(a);
 }
 return doc;
}
function add(tag,attr,label){
 const el=document.createElementNS("http://www.w3.org/2000/svg",tag);
 for(const [name,value] of Object.entries(attr))el.setAttribute(name,value);
 if(label!==undefined)el.textContent=label;
 layer.appendChild(el);
}
function paint(){
 layer.replaceChildren();
 const w=layer.clientWidth,h=layer.clientHeight;
 [...rows,...(draft?[draft]:[])].forEach((r,i)=>{
  const a=r.data,c=i===index||r===draft?"#b62257":"#007466", style={stroke:c,"stroke-width":2,fill:"none"};
  let x,y;
  if(r.type==="molecule"||r.type==="exclude"){
   const [l,t,u,b]=a.box;x=l*w;y=t*h;
   add("rect",{...style,x,y,width:(u-l)*w,height:(b-t)*h,fill:c,"fill-opacity":.065,rx:4});
   for(const [left,top,right,bottom] of (a.exclude||[])){
     add("rect",{x:left*w,y:top*h,width:(right-left)*w,height:(bottom-top)*h,stroke:"#b35812","stroke-width":2,"stroke-dasharray":"5 3",fill:"#ffc68b","fill-opacity":.35});
   }
  }else if(r.type==="caption"){
   x=a.at[0]*w;y=a.at[1]*h;
   add("circle",{cx:x,cy:y,r:5,fill:c});
   if(i===index||!initial)add("text",{x,y:y-16,"text-anchor":"middle","font-size":14,fill:c,"font-weight":600},a.text);
   if(initial&&i!==index){if(a.text)return;y-=13;}
  }else{
   x=a.start[0]*w;y=a.start[1]*h;const u=a.end[0]*w,v=a.end[1]*h;
   add("line",{...style,x1:x,y1:y,x2:u,y2:v});
   if(a.kind!=="rule"){
    const head=(x0,y0,x1,y1)=>add("path",{...style,d:"M-11 -5 L0 0 -11 5",transform:"translate("+x1+" "+y1+") rotate("+(Math.atan2(y1-y0,x1-x0)*180/Math.PI)+")"});
    head(x,y,u,v);if(a.kind!=="forward")head(u,v,x,y);
   }
  }
  if(r!==draft){x=Math.min(w-13,Math.max(13,x));y=Math.min(h-12,Math.max(12,y));
   add("circle",{cx:x,cy:y,r:11,fill:c});
   add("text",{x,y:y+4,"text-anchor":"middle","font-size":11,fill:"white","font-weight":"bold"},String(i+1));
  }
 });
 const doc=record();
 $("next").hidden=!doc.captions.some(a=>!a.text.trim());
 $("json").value=JSON.stringify(doc,null,2);
 $("counts").textContent=doc.molecules.length+" 个分子 / "+doc.lines.length+" 条线 / "+doc.captions.length+" 处文字";
 $("save").disabled=doc.molecules.length<1||doc.captions.some(a=>!a.text.trim()||a.size<1||a.size>140);
 $("undo").disabled=rows.length===0;$("remove").disabled=index<0;
 $("unmask").disabled=!rows[index]?.data.exclude?.length;
}
function choose(i){
 index=i;
 const sel=$("objects");sel.replaceChildren();
 rows.forEach((r,j)=>sel.add(new Option((j+1)+" · "+({molecule:"分子",caption:"文字",line:"线条"})[r.type]+(r.type==="caption"?"　"+(r.data.text||"待填写").slice(0,16):""),j)));
 sel.selectedIndex=i;sel.hidden=i<0;
 const r=rows[i];$("instructions").hidden=!!r;$("mol").hidden=r?.type!=="molecule";$("caption").hidden=r?.type!=="caption";$("line").hidden=r?.type!=="line";
 if(r?.type==="molecule"){
  const d=r.data;const key=d.name?"name":d.inchi?"inchi":"smiles";
  $("idType").value=key;$("identity").value=d[key]||"";$("abbr").value=d.abbreviate?(d.abbreviate.join(",")||"-"):"";
 }
 if(r?.type==="caption"){
  const d=r.data;$("words").value=d.text;$("size").value=d.size;$("bold").checked=d.bold;$("formula").checked=d.formula;$("markup").checked=!!d.markup;
 }
 paint();
}
function edit(){
 const row=rows[index];if(!row)return;const a=row.data;
 if(row.type==="molecule"){
  delete a.smiles; delete a.name; delete a.inchi; delete a.abbreviate;
  const value=$("identity").value.trim(),s=$("abbr").value.trim();
  if(value)a[$("idType").value]=value;
  if(s)a.abbreviate=s==="-"?[]:s.split(/[,，]/).map(x=>x.trim()).filter(Boolean);
 }else if(row.type==="caption"){
  a.text=$("words").value;a.size=Number($("size").value);a.bold=$("bold").checked;a.formula=$("formula").checked;a.markup=$("markup").checked;
 }
 paint();
}
function make(end){
 const type=$("tool").value;
 if(type==="caption")return {type,data:{at:active,text:"",size:10,bold:false,formula:false}};
 if(type==="molecule"||type==="exclude"){
  const [x,y]=active,[u,v]=end;
  return {type,data:{box:[Math.min(x,u),Math.min(y,v),Math.max(x,u),Math.max(y,v)]}};
 }
 return {type:"line",data:{kind:type,start:active,end}};
}
layer.onpointerdown=e=>{
 if(hidden||active||e.button!==0||!$("source").naturalWidth)return;
 pointer=e.pointerId;active=point(e);layer.setPointerCapture(pointer);$("status").textContent="";
};
layer.onpointermove=e=>{if(active&&pointer===e.pointerId){draft=make(point(e));paint();}};
layer.onpointercancel=()=>{active=draft=pointer=null;paint();};
layer.onpointerup=e=>{
 if(!active||pointer!==e.pointerId)return;
 const end=point(e),r=make(end),dx=Math.abs(active[0]-end[0])*layer.clientWidth,dy=Math.abs(active[1]-end[1])*layer.clientHeight;
 active=draft=pointer=null;
 if(((r.type==="molecule"||r.type==="exclude")&&Math.min(dx,dy)<5)||(r.type==="line"&&Math.hypot(dx,dy)<5)){
  $("status").textContent="选区太小，请放大后重新拖动。";paint();return;
 }
 if(r.type==="exclude"){
  const row=rows[index];
  if(row?.type!=="molecule"){$("status").textContent="请先选中要排除干扰的分子。";paint();return;}
  const a=row.data.box,b=r.data.box;
  const clipped=[Math.max(a[0],b[0]),Math.max(a[1],b[1]),Math.min(a[2],b[2]),Math.min(a[3],b[3])];
  if((clipped[2]-clipped[0])*layer.clientWidth<5||(clipped[3]-clipped[1])*layer.clientHeight<5||
     (row.data.exclude||[]).length>=16||clipped.every((v,i)=>v===a[i])){
    $("status").textContent="请在分子框内选取局部干扰，每个分子最多 16 个排除框。";paint();return;
  }
  if(!row.data.exclude)row.data.exclude=[];row.data.exclude.push(clipped);paint();return;
 }
 if(rows.filter(x=>x.type===r.type).length>=({molecule:32,caption:160,line:64})[r.type]){
  $("status").textContent="对象数量达到上限，请拆分图稿。";paint();return;
 }
 rows.push(r);choose(rows.length-1);if(r.type==="caption")$("words").focus();
};
for(const name of ["idType","identity","abbr","words","size","bold","formula"])$(name).oninput=edit;
$("markup").oninput=()=>{if($("markup").checked)$("formula").checked=false;edit()};
$("formula").oninput=()=>{if($("formula").checked)$("markup").checked=false;edit()};
$("objects").onchange=()=>choose($("objects").selectedIndex);
function remove(i){
 if(i<0||i>=rows.length)return;
 if(rows[i].type==="molecule"){
   const part=rows.slice(0,i).filter(r=>r.type==="molecule").length;
   const assigned=rows.filter(r=>r.type==="line"&&r.data.reactants?.length);
   if(assigned.some(r=>r.data.reactants.includes(part)||r.data.products.includes(part))){
     $("status").textContent="这处结构已与反应箭头关联。请先移除对应箭头。";return;
   }
   for(const r of assigned)for(const key of ["reactants","products"])r.data[key]=r.data[key].map(v=>v>part?v-1:v);
 }
 rows.splice(i,1);choose(Math.min(rows.length-1,i));
}
$("undo").onclick=()=>remove(rows.length-1);
$("unmask").onclick=()=>{const a=rows[index]?.data;if(a?.exclude?.length){a.exclude.pop();if(!a.exclude.length)delete a.exclude;paint();}};
$("remove").onclick=()=>remove(index);
$("next").onclick=()=>{
 for(let n=1;n<=rows.length;n++){
  const i=(index+n)%rows.length;
  if(rows[i].type==="caption"&&!rows[i].data.text.trim()){choose(i);$("words").focus();return;}
 }
};
$("hide").onclick=()=>{
 hidden=!hidden;layer.style.visibility=hidden?"hidden":"visible";$("hide").setAttribute("aria-pressed",String(hidden));
 $("hide").textContent=hidden?"恢复标注":"只看原图";
};
$("words").onkeydown=e=>{if(e.key==="Enter"&&!e.isComposing){e.preventDefault();$("next").onclick();}};
$("zoom").onchange=()=>{$("board").style.width=$("zoom").value+"%";paint();};
$("save").onclick=()=>{
 const url=URL.createObjectURL(new Blob([$("json").value],{type:"application/json"}));
 const a=document.createElement("a");a.href=url;a.download="recipe.json";a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
};
$("source").onload=paint;
$("source").onerror=()=>{$("status").textContent="请将 map.html 和 reference.png 保留在同一目录。";};
window.addEventListener("resize",paint);choose(rows.length?Math.max(0,rows.findIndex(r=>r.type==="caption"&&!r.data.text)): -1);
</script></body></html>"""
