/* MolQuill 0.4.0. All artwork is local. No telemetry or document uploads. */
(() => {
'use strict';
const $=id=>document.getElementById(id), all=sel=>[...document.querySelectorAll(sel)];
const param=new URLSearchParams(location.search);
let english=param.get('lang')==='en';
const say=(zh,en)=>english?en:zh, tr=a=>a[english?1:0];
const pct=x=>(x*100).toFixed(1)+'%', pad=n=>String(n).padStart(2,'0');
const clamp=(x,lo,hi)=>Math.min(hi,Math.max(lo,x));
const motion=()=>matchMedia('(prefers-reduced-motion:reduce)').matches?'instant':'smooth';
const modes=['swipe','pair','overlay','diff'];
const fitHash=()=>location.hash==='#lab';
const byId = id=>DRAWINGS.find(r=>r.id===id);
const posInList=id=>DRAWINGS.findIndex(r=>r.id===String(id).padStart(2,'0'));
let ix=posInList(param.get('scheme')||66);
if(ix<0)ix=posInList(66);
let view=modes.includes(param.get('view'))?param.get('view'):'swipe';
let archive=+DRAWINGS[ix].id<=15 && (param.get('edition')==='review'||(DRAWINGS[ix].id==='13'&&param.get('notation')==='1'));
let alternate=!!DRAWINGS[ix].alt && param.get('variant')==='2';
let notation=archive&&DRAWINGS[ix].id==='13'&&param.get('notation')==='1';
let showPin=true,chosen=-1, siteNo=-1, filter='all',zoom=1,cx=.5,cy=.5,focal=false,wipe=50,sample=0,loadRevision=0,loaded=false;
const current=()=>archive?STUDIES[+DRAWINGS[ix].id-1]:DRAWINGS[ix];
const parts=()=>notation?current().short:alternate?current().alt:current();
const table=()=>archive?RECORDS[current().id]:current().records;
const caseTitle=r=>(r.sourceKind||'Scheme')+' '+r.scheme;
const destination=r=>r.base||'lab/'+r.id+'/';
const queryFor=(id,lang=english)=>'?'+(lang?'lang=en&':'')+'scheme='+id;
const flagged=r=>r.records?.some(a=>!a.checked||a.print);
const statusCount=r=>r.good+' / '+r.n;
const stage=$('stage'), a=$('paneA'), b=$('paneB');
const wide=$('zoomDialog'), popup=$('indexDialog');
const paper=$('paper'), remake=$('remake');
const add=(el,tag,value,cls)=>{
  const item=document.createElement(tag);
  if(value!==undefined)item.textContent=value;
  if(cls)item.className=cls;
  el.append(item);
  return item;
};
const text=(id,value)=>$(id).textContent=value;
const attr=(button,on)=>button.setAttribute('aria-pressed',String(on));
function title(el,label){el.title=label;el.setAttribute('aria-label',label)}
function updateStatic(){
  document.documentElement.lang=say('zh-CN','en');
  document.title=say('MolQuill · 从论文图式到可编辑的 ChemDraw 文件','MolQuill · From published schemes to editable ChemDraw files');
  for(const el of all('[data-en]')){
    if(el.dataset.zh==null)el.dataset.zh=el.textContent;
    el.textContent=say(el.dataset.zh,el.dataset.en);
  }
  for(const el of all('[data-label]')){
    if(el.dataset.cnlabel==null)el.dataset.cnlabel=el.getAttribute('aria-label');
    const label=say(el.dataset.cnlabel,el.dataset.label);
    el.setAttribute('aria-label',label);
    if(el.tagName==='BUTTON')el.title=label;
  }
  for(const el of all('[data-alt]')){
    if(el.dataset.cnalt==null)el.dataset.cnalt=el.alt;
    el.alt=say(el.dataset.cnalt,el.dataset.alt);
  }
  $('lang').lang=say('en','zh-CN');text('lang',say('EN','中文'));title($('lang'),say('Switch to English','切换至中文'));
  $('help').href='https://github.com/huangchengzhi123/molquill-chemdraw/blob/main/'+say('README.zh-CN.md','README.md');
  $('find').placeholder=say('按图号、作者、分子式或 DOI 搜索','Search by number, author, formula or DOI');
}
function shareUrl(hash,includeDetail=false){
  const u=new URL(location.href);
  u.search='';
  if(english)u.searchParams.set('lang','en');
  u.searchParams.set('scheme',current().id);
  if(view!=='swipe')u.searchParams.set('view',view);
  if(notation)u.searchParams.set('notation','1');
  if(archive)u.searchParams.set('edition','review');
  if(alternate)u.searchParams.set('variant','2');
  if(chosen>=0&&!focal){
    u.searchParams.set('mol',chosen+1);
    if(siteNo>=0)u.searchParams.set('site',siteNo+1);
  }
  if(includeDetail){
    if(chosen>=0&&!showPin)u.searchParams.set('marker','0');
    if(view==='swipe'&&wipe!==50)u.searchParams.set('wipe',wipe);
    if(focal)u.searchParams.set('focus','1');
    else if(zoom>1){
      u.searchParams.set('zoom',zoom.toFixed(3));
      u.searchParams.set('x',cx.toFixed(4));u.searchParams.set('y',cy.toFixed(4));
    }
  }
  u.hash=hash;
  return u;
}
function keepURL(hasCase=true){
  try {
    const u=shareUrl(hasCase?'#lab':location.hash,true);
    if(!hasCase&&!param.has('scheme')&&current().id==='66'&&view==='swipe')u.searchParams.delete('scheme');
    history.replaceState(null,'',u);
  }catch(_) { /* Some local-file viewers disallow URL updates. */ }
}
function feedback(s){
  const toast=$('toast');
  (document.querySelector('dialog[open]')||document.body).append(toast);
  toast.textContent=s;clearTimeout(feedback.timer);
  feedback.timer=setTimeout(()=>{toast.textContent=''},2700);
}
async function copy(s){
  try{await navigator.clipboard.writeText(s);feedback(say('已复制','Copied'))}
  catch(_){window.prompt(say('请手动复制','Copy this text'),s)}
}
function setIntro(val){
  const x=clamp(Math.round(val),0,100),range=$('frontRange');
  range.value=x;
  range.setAttribute('aria-valuetext',say('文献原图 ','Paper ')+x+'%');
  $('heroCanvas').style.setProperty('--split',x+'%');
}
function artwork(outer,r,layer,box){
  const svg=outer.querySelector('svg');
  const w=r.w, h=r.h;
  const ref=r.frames[layer];
  const ns='http://www.w3.org/2000/svg';
  if(svg)svg.remove();
  const art=document.createElementNS(ns,'svg');
  art.setAttribute('aria-hidden','true');
  art.setAttribute('viewBox',[box[0]*w,box[1]*h,box[2]*w,box[3]*h].join(' '));
  art.setAttribute('preserveAspectRatio','xMidYMid meet');
  const node=document.createElementNS(ns,'image');
  node.setAttribute('href',r.base+(layer?'cdx':'src')+'.webp');
  node.setAttribute('x',ref[0]*w);node.setAttribute('y',ref[1]*h);
  node.setAttribute('width',ref[2]*w);node.setAttribute('height',ref[3]*h);
  node.setAttribute('preserveAspectRatio','none');
  const crop=document.createElementNS(ns,'svg');
  for(const [key,val] of Object.entries({x:box[0]*w,y:box[1]*h,width:box[2]*w,height:box[3]*h,overflow:'hidden',viewBox:art.getAttribute('viewBox')}))crop.setAttribute(key,val);
  crop.append(node);art.append(crop);outer.append(art);
}
function highlights(){
  const cover=byId('66');
  for(const [i,el] of all('.inkplate').entries()){
    artwork(el,cover,i,[.001,.01,.604,.42]);
    el.classList.add('has-art');
  }
  $('openCover').href=queryFor('66')+'#lab';
  $('coverOverlay').href=queryFor('66')+'&view=overlay#lab';
  const titles=[
   ['三种二萜','Three diterpenoids','50'],
   ['发散合成','Divergent routes','17'],
   ['D 环收缩','Ring contraction','281'],
   ['两种亚氨基糖','Iminosugars','62a'],
   ['C9 差向异构','C9 epimers','68'],
   ['共轭二烯酸','Dienoic acid','34']
  ];
  $('plates').replaceChildren();
  titles.forEach(([zh,en,lab],i)=>{
    const r=byId(String(64+i)),link=add($('plates'),'a',undefined,'plate');
    link.href=queryFor(r.id)+'#lab';link.dataset.plate=r.id;
    title(link,r.id+' · '+tr(r.title)+' · '+r.author+' · '+r.year+' · '+r.lic);
    const top=add(link,'div',undefined,'figtop');
    add(top,'span',r.id);add(top,'i','↗');
    const lens=add(link,'div',undefined,'macro');
    // Rectangles in the uncropped source plate. Every detail retains the source aspect ratio.
    const crops=[[.716,.019,.207,.262],[.619,.362,.149,.116],[.053,.01,.227,.413],[.835,.021,.16,.28],[.712,.651,.203,.277],[.093,.498,.13,.335]];
    const [x,y,w,h]=crops[i],f=r.frames[0];
    artwork(lens,r,0,[f[0]+f[2]*x,f[1]+f[3]*y,f[2]*w,f[3]*h]);
    add(link,'strong',say(zh,en));
    add(link,'span',r.author.split(' & ')[0].replace(' et al.','')+' · '+r.year,'byline');
    link.onclick=e=>go(e,r.id,'swipe');
  });
  for(const btn of all('[data-proof]'))btn.onclick=e=>go(e,btn.dataset.proof,'pair',true);
  markPick();
}
function go(e,id,to='swipe',focus=false){
 if(e.ctrlKey||e.metaKey||e.shiftKey||e.altKey)return;
 e.preventDefault();view=to;select(posInList(id),false);
 if(focus)openFocus();else if(id==='66'&&to==='swipe')setWipe(+$('frontRange').value);
 try{history.pushState(null,'',shareUrl('#lab',true))}catch(_){}
 jump();
}
function markPick(){
 for(const a of all('[data-plate]'))a.setAttribute('aria-current',String(a.dataset.plate===current().id));
}
function setWipe(val){
  wipe=clamp(Math.round(val),0,100);$('wipeRange').value=wipe;
  $('wipeRange').setAttribute('aria-valuetext',say('文献原图 ','Paper ')+wipe+'%');
  stage.style.setProperty('--split',wipe+'%');
}
function pointerPercent(ev,node){const rect=node.getBoundingClientRect();return (ev.clientX-rect.left)*100/rect.width}
function divider(input,frame,fn){
  let moving=null;
  input.addEventListener('input',()=>fn(+input.value));
  input.addEventListener('pointerdown',e=>{
    if(e.button!==0||moving!==null)return;
    e.preventDefault();e.stopPropagation();
    input.focus({preventScroll:true});input.setPointerCapture(e.pointerId);
    moving=e.pointerId;fn(pointerPercent(e,frame));
  });
  input.addEventListener('pointermove',e=>{
    if(e.pointerId===moving){e.preventDefault();e.stopPropagation();fn(pointerPercent(e,frame))}
  });
  for(const trigger of ['lostpointercapture','pointercancel','pointerup']){
    input.addEventListener(trigger,e=>{if(e.pointerId===moving)moving=null});
  }
  input.addEventListener('dblclick',e=>e.stopPropagation());
}
divider($('frontRange'),$('heroCanvas'),setIntro);
divider($('wipeRange'),stage,setWipe);
for(const el of all('[data-intro]'))el.onclick=()=>setIntro(+el.dataset.intro);
$('heroCanvas').querySelector('img').addEventListener('load',()=>setIntro(+$('frontRange').value));
new ResizeObserver(()=>setIntro(+$('frontRange').value)).observe($('heroCanvas'));
function makeFilm(){
  $('film').replaceChildren();
  DRAWINGS.forEach((r,j)=>{
    const f=add($('film'),'button',undefined,'frame');
    title(f,r.id+' · '+tr(r.title)+(flagged(r)?say(' · 有需复核的位点',' · Flagged sites'):''));
    f.dataset.case=r.id;f.classList.toggle('flagged',!!flagged(r));
    const thumb=add(f,'img');thumb.alt='';thumb.loading='lazy';thumb.src=r.base+'thumb.png';thumb.decoding='async';
    add(f,'b',r.id);
    f.addEventListener('click',()=>select(j));
  });
}
function highlight(scroll=true){
  const frames=all('.frame'),f=frames[ix];
  frames.forEach((el,j)=>attr(el,j===ix));markPick();
  if(!scroll||!f)return;
  const film=$('film'),rect=f.getBoundingClientRect(),bounds=film.getBoundingClientRect();
  if(rect.left<bounds.left+3||rect.right>bounds.right-3){
    film.scrollTo({left:film.scrollLeft+rect.left-bounds.left+(rect.width-bounds.width)/2,behavior:loaded?motion():'instant'});
  }
}
const filters=[
 ['all','全部','All',()=>true],
 ['new','精选六篇','Featured',r=>+r.id>=64],
 ['flag','核对分歧','Flags',r=>flagged(r)],
 ['multi','多取代基','Variants',r=>!!r.alt],
 ['scan','位图','Raster',r=>r.kind==='scan'],
 ['old','早期复核稿','Reviewed',r=>+r.id<=15],
 ['reuse','非 NC 图式','CC BY',r=>!r.lic.includes('NC')]
];
function directory(){
  const normalize=s=>s.toLowerCase().trim().replace(/[₀-₉]/g,n=>n.charCodeAt(0)-0x2080).replace(/\s+/g,' ');
  const q=normalize($('find').value);
  const list=$('indexList'),predicate=filters.find(f=>f[0]===filter)[3];list.replaceChildren();
  for(const b of all('#filterBar button'))attr(b,b.dataset.filter===filter);
  DRAWINGS.forEach((r,j)=>{
    const row=filter==='old'?STUDIES[+r.id-1]:r;
    if(!predicate(r))return;
    if(q&&!normalize([r.id,r.author,r.authors,r.doi,r.bibtitle,r.title,r.year,r.tag,caseTitle(r),r.lic,r.records.map(m=>m.label+' '+m.formula+' '+m.ik),row.title,kind(r)].join(' ')).includes(q))return;
    const item=add(list,'button');attr(item,j===ix);item.dataset.index=r.id;
    add(item,'b',r.id);const im=add(item,'img');im.src=destination(row)+'thumb.png';im.alt='';im.loading='lazy';
    const body=add(item,'span',tr(row.title));add(body,'small',r.author+' · '+r.year+' · '+tr(row.tag));
    if(flagged(r))add(body,'em',r.good<r.n?say((r.n-r.good)+' 处构型分歧',(r.n-r.good)+' stereo discrepancies'):say('1 处 R/S 印刷冲突','1 printed R/S conflict'));
    item.addEventListener('click',()=>{popup.close();select(j,true,filter==='old');if(!wide.open)jump()});
  });
  if(!list.children.length)add(list,'p',say('未找到图式，请更换关键词或筛选条件。','No matching schemes. Change the filter or search term.'));
  list.scrollTop=0;
}
function browse(){
  $('find').value='';filter='all';$('filterBar').replaceChildren();
  for(const [key,zh,en,test] of filters){
    const btn=add($('filterBar'),'button',say(zh,en)+' '+DRAWINGS.filter(test).length);
    btn.dataset.filter=key;btn.onclick=()=>{filter=key;directory()};
  }
  directory();popup.showModal();$('find').focus();
}
$('browse').onclick=browse;
$('allStudies').onclick=browse;
$('find').oninput=directory;
$('find').addEventListener('keydown',e=>{
 if(e.key==='Enter'&&$('indexList').children.length===1){
   e.preventDefault();e.stopPropagation();$('indexList').querySelector('button')?.click();
 }
});
function kind(r){
  return tr({outline:['矢量 · 自动复刻','Vector · auto'],scan:['位图 · 自动复刻','Raster · auto'],vector:['矢量 · 复核稿','Vector · reviewed'],stereo:['矢量 · 补录构型','Vector · assigned'],raster:['位图 · 人工标点','Raster · annotated'],graphic:['矢量 · 人工标注','Vector · annotated']}[r.kind]);
}
function editionBar(){
 const r=DRAWINGS[ix], bar=$('switches');
 bar.replaceChildren();$('editionRow').hidden=+r.id>15&&!r.alt;
 const choice=(name,on,fn)=>{const b=add(bar,'button',name);attr(b,on);b.onclick=fn};
 if(+r.id<=15){
  choice(say('0.4 自动稿','0.4 automatic'),!archive,()=>{if(archive)select(ix)});
  choice(say('0.3 复核稿','0.3 reviewed'),archive,()=>{if(!archive)select(ix,true,true)});
  text('editionNote',r.id==='11'?say('新版含整条路线，旧版节选末两步。','Full scheme in 0.4, final two steps in 0.3.'):r.id==='13'?say('可在旧版复核稿中切换括号表示。','The reviewed sheet includes bracket notation.'):say('同一文献的两次重绘','Two drawings of the same source'));
 }else if(r.alt){
  r.variants.forEach((title,j)=>choice(title,j===+alternate,()=>switchSheet(j===1)));
  text('editionNote',say('同一原图，两份可编辑 CDX','One source, two editable CDX sheets'));
 }
}
function switchSheet(second){
 if(!current().alt||second===alternate)return;
 const existing=table()[chosen],oldFrame=parts().frames[0];
 alternate=second;
 const next=parts().frames[0];
 cx=next[0]+(cx-oldFrame[0])*next[2]/oldFrame[2];
 cy=next[1]+(cy-oldFrame[1])*next[3]/oldFrame[3];
 if(existing&&!appears(existing)){
  chosen=table().findIndex(r=>r.pos===existing.pos&&appears(r));
  siteNo=-1;
 }
 focal=false;meta();paint();updateZoom();refreshImages();keepURL();
}
function meta(){
  const r=current(),p=parts(),id=r.id;
  text('miniTitle',id+'　'+tr(r.title));
  text('caseNo',id+' / 69');text('method',kind(r));text('caseName',tr(r.title));
  editionBar();
  $('notation').hidden=!r.short;attr($('explicit'),!notation);attr($('compact'),notation);
  text('look',tr(r.look));text('warning',tr(r.warn));
  $('caution').classList.toggle('disputed',!!flagged(r));
  $('related').replaceChildren();
  for(const [cn,en,link] of r.refs||[]){
    const a=add($('related'),'a',say(cn,en)+' ↗');a.href=link;a.target='_blank';a.rel='noopener noreferrer';
  }
  text('nLabel',archive?say('结构位置','Structures'):say('结构匹配','Full match'));
  text('n',archive?r.n:statusCount(r));text('f1',pct(p.f1));text('iou',pct(p.iou));
  $('n').classList.toggle('amber',!archive&&r.good<r.n);
  text('article',r.author+' ('+r.year+') ↗');$('article').href=r.url;$('article').title=r.bibtitle;
  text('sourcePDF',caseTitle(r)+(archive&&id==='11'?say(' 末两步',' excerpt'):'')+' · PDF p. '+r.page+' ↗');
  $('sourcePDF').href=r.pdf;
  $('credit').href='sources.html#s-'+id;
  $('license').href=r.licurl;text('license',r.lic);$('nc').hidden=!r.lic.includes('-NC');
  $('editPack').href=destination(r)+'MolQuill-'+id+'.zip';$('editPack').download='MolQuill-'+id+(archive?'-reviewed':'')+'.zip';
  $('editPack').querySelector('small').textContent=r.alt?'2 × CDX + CDXML + SDF':'CDX + CDXML + SDF';
  if(archive){
    text('checked',say('外部对照 ','Referenced ')+r.measured+' / '+r.n);
    text('checks',say('早期复核稿。共 '+r.ns+' 次补充材料组成比对、'+r.nk+' 次指定 PubChem 结构比对。'+r.arrows+' 支直箭头中有 '+r.linked+' 支已指定结构两端。','Reviewed sheet with '+r.ns+' SI composition checks and '+r.nk+' selected PubChem comparisons. '+r.linked+' of '+r.arrows+' straight arrows have assigned endpoints.'));
  }else{
    text('checked',say('图面参照 ','Reference match ')+statusCount(r));
    text('checks',say('按图读得 '+r.nT+' 个已指定的四面体中心和 '+r.nD+' 处已指定的双键构型，另有 '+r.nU+' 处未指定。点结构查看并定位。数字为图中标号或内部定位名，重复图形按所在位置计数。','Drawn assignments include '+r.nT+' tetrahedral centres and '+r.nD+' double bonds. '+r.nU+' sites are open. Choose a structure to locate it. Labels identify figure numbers or local positions. Separate depictions count separately.'));
  }
  records();lens();
  text('wideCredit',id+' / 69'+'　'+r.author+' · '+r.year+' · '+caseTitle(r)+' · '+r.lic+(r.lic.includes('-NC')?say(' · 仅限非商业',' · Noncommercial'):''));
  setWipe(wipe);updateMode();
}
function updateMode(){
  const pair=view==='pair', swipe=view==='swipe', double=pair||swipe;
  stage.dataset.mode=view;
  all('[data-view]').forEach(el=>attr(el,el.dataset.view===view));
  orient();refreshLegend();
  $('wipeRange').tabIndex=swipe?0:-1;
  updateZoom();
}
function refreshLegend(){
  const pair=view==='pair', swipe=view==='swipe', double=pair||swipe;
  const list=$('legend');list.replaceChildren();list.classList.toggle('color',!double);
  list.style.setProperty('--key',view==='diff'?'#cedbdc':'#1b3241');
  const stacked=pair&&stage.classList.contains('stack');
  a.dataset.key='A';b.dataset.key='B';
  add(list,'span',(stacked?'A · ':'')+(double?say('文献原图','Paper'):say('仅原图','Paper only')));
  let center=swipe?say('拖动分界线','Drag divider'):pair?say('同步缩放','Linked zoom'):view==='overlay'?say('重合笔画','Shared ink'):say('容差 1 像素','1 px tolerance');
  if(pair&&stacked)center=say('上下同步','Linked rows');
  add(list,'span',center);
  add(list,'span',(stacked?'B · ':'')+(double?say('ChemDraw 复刻','ChemDraw'):say('仅复刻','Redraw only')));
  if(swipe){
    const active=all('#legend>span');
    active.forEach((span,j)=>{
      const btn=add(span,'button',span.textContent);span.firstChild.remove();
      btn.onclick=()=>setWipe([100,50,0][j]);
      title(btn,[say('只看文献原图','Paper only'),say('分界线居中','Centre divider'),say('只看 ChemDraw 复刻','ChemDraw only')][j]);
    });
  }
}
function updateZoom(){
  text('reset',Math.round(zoom*100)+'%');
  $('grow').disabled=zoom>=8;$('shrink').disabled=zoom<=1;
  stage.classList.toggle('zoomed',zoom>1);
  text('viewHint',zoom>1?say('拖动平移，点百分比复位','Drag to pan · click % to fit'):say('双击放大 · 方向键切图','Double-click to zoom · ← → to browse'));
  text('focusCap',focal?say('返回整图','Fit drawing'):say('放大','Inspect')+' '+tr(current().focus));
  attr($('focus'),focal);
}
function geom(){
  const width=a.clientWidth,height=a.clientHeight;
  const p=parts(),ratio=(view==='diff'||view==='overlay')&&paper.naturalWidth?paper.naturalWidth/paper.naturalHeight:p.w/p.h;
  const w=Math.max(1,Math.min(width-10,(height-10)*ratio)),h=w/ratio;
  return {width,height,w,h};
}
function paint(){
  orient();
  const {width,height,w,h}=geom(),W=w*zoom,H=h*zoom;
  if(!width||!height)return;
  const limit=(c,l,m)=>l<=m ? .5 : clamp(c,m/(2*l),1-m/(2*l));
  cx=limit(cx,W,width);cy=limit(cy,H,height);
  const left=width/2-W*cx,top=height/2-H*cy;
  const maps=view==='diff'||view==='overlay';
  for(const [i,im] of [paper,remake].entries()){
    const frame=!maps&&parts().frames?parts().frames[i]:[0,0,1,1];
    im.style.width=W*frame[2]+'px';im.style.height=H*frame[3]+'px';
    im.style.transform='translate('+(left+W*frame[0])+'px,'+(top+H*frame[1])+'px)';
  }
  pin(W,H,left,top);
}
function fit(){zoom=1;cx=.5;cy=.5;focal=false;clearChoice();paint();updateZoom()}
function magnify(k,x=0,y=0){
  const {w,h}=geom(),z=clamp(k,1,8);
  cx+=x/w*(1/zoom-1/z);cy+=y/h*(1/zoom-1/z);
  zoom=z;focal=false;paint();updateZoom();
}
function openFocus(){
  if(focal){fit();return}
  const [x,y,z]=current().at;showPin=true;
  if(!archive){
    const pos=table()[current().hot].pos;
    chosen=table().findIndex(r=>r.pos===pos&&appears(r));
    const row=table()[chosen];siteNo=row.sites.findIndex(t=>t[5]==='!');
    if(current().id==='65')siteNo=row.sites.findIndex(t=>t[5]==='J');
    showRecord(chosen);lens();[cx,cy]=restore([x,y]);
    if(view==='swipe'&&Math.abs(wipe-50)<6)setWipe(30);
  }else{cx=x;cy=y}
  zoom=z;focal=true;paint();updateZoom();
}
function local(e){
 const pane=view==='pair'&&b.contains(e.target)?b:a;
 const rect=pane.getBoundingClientRect();
 return [e.clientX-rect.left-rect.width/2,e.clientY-rect.top-rect.height/2];
}
const pending=new WeakMap(), retries=new Map();
function refreshImages(){
  const r=current(),serial=++loadRevision;
  const base=destination(r), maps=view==='overlay'||view==='diff';
  const url=key=>{
    if(archive)return base+(notation?(key==='cdx'?'short':'short-'+key):key)+'.png';
    if(key==='src'||key==='cdx')return base+(alternate&&key==='cdx'?'alt':key)+'.webp';
    return base+key+(alternate?'-2':'')+'.png';
  };
  loaded=false;stage.classList.add('busy');stage.setAttribute('aria-busy','true');$('loading').hidden=true;$('retry').hidden=true;
  const timer=setTimeout(()=>{if(serial===loadRevision&&!loaded){
    text('loading',say('正在载入图式 ','Loading scheme ')+r.id+'…');$('loading').hidden=false;
  }},180);
  const load=(img,path,alt)=>{
    img.alt=alt;
    const original=path;
    if(retries.has(path))path+='?reload='+retries.get(path);
    // Wait for the load event of this exact URL. During rapid changes some
    // engines can finish decoding the previous image while a new one loads.
    pending.get(img)?.();
    const desired=new URL(path,document.baseURI).href;
    const complete=()=>img.complete&&img.naturalWidth>0&&img.currentSrc===desired;
    return new Promise((resolve,reject)=>{
      function forget(){
        img.removeEventListener('load',done);img.removeEventListener('error',failed);
        pending.delete(img);
      }
      function done(){
        if(!complete())return;
        forget();
        if(!img.decode){resolve();return}
        img.decode().then(()=>complete()?resolve():reject(),()=>complete()?resolve():reject());
      }
      function failed(){
        if(img.src!==desired||!img.complete)return;
        retries.set(original,serial);
        forget();reject();
      }
      pending.set(img,()=>{forget();resolve()});
      img.addEventListener('load',done);img.addEventListener('error',failed);
      if(img.src!==desired||(img.complete&&!img.naturalWidth))img.src=path;
      if(complete())done();
    });
  };
  const tasks=[load(paper,url(maps?view:'src'),tr(r.title)+' · '+(maps?(view==='overlay'?say('叠色','Overlay'):say('差异','Differences')):say('论文原图','Published scheme')))];
  if(!maps)tasks.push(load(remake,url('cdx'),tr(r.title)+' · '+say('ChemDraw 重开 CDX 后的图稿','ChemDraw export from reopened CDX')));
  Promise.all(tasks).then(()=>{
    if(serial!==loadRevision)return;
    const expected=maps?[paper]:[paper,remake];
    if(expected.some(el=>!el.complete||!el.naturalWidth||el.currentSrc!==el.src))throw new Error('Image changed during load');
    loaded=true;paint();stage.classList.remove('busy');
  }).catch(()=>{if(serial===loadRevision)$('retry').hidden=false})
    .finally(()=>{clearTimeout(timer);if(serial===loadRevision){$('loading').hidden=true;stage.setAttribute('aria-busy','false')}});
}
function select(j,remember=true,review=false){
  const len=DRAWINGS.length;
  ix=(j+len)%len;
  archive=review&&+DRAWINGS[ix].id<=15;
  showPin=true;chosen=siteNo=-1;notation=false;alternate=false;wipe=50;
  meta();fit();highlight();refreshImages();
  if(remember)keepURL();
}
$('previous').onclick=()=>select(ix-1);
$('next').onclick=()=>select(ix+1);
$('openCover').onclick=e=>go(e,'66');
$('coverOverlay').onclick=e=>go(e,'66','overlay');
$('retry').onclick=()=>{
  for(const img of [paper,remake]){
    if(!img.complete||!img.naturalWidth){
      const path=img.getAttribute('src').split('?')[0];
      retries.set(path,loadRevision);
    }
  }
  refreshImages();
};
function setNotation(useShort){
 if(!current().short||notation===useShort)return;
 notation=useShort;meta();paint();refreshImages();keepURL();
}
$('explicit').onclick=()=>setNotation(false);$('compact').onclick=()=>setNotation(true);
for(const el of all('[data-view]'))el.onclick=()=>{
  if(view===el.dataset.view)return;
  view=el.dataset.view;updateMode();paint();refreshImages();keepURL();
};
$('grow').onclick=()=>magnify(zoom*1.5);
$('shrink').onclick=()=>magnify(zoom/1.5);
$('reset').onclick=fit;$('focus').onclick=openFocus;
$('share').onclick=()=>{
  const link=shareUrl('#lab',true);
  const shared=link.protocol==='file:'?'https://huangchengzhi123.github.io/molquill-chemdraw/'+link.search+link.hash:link.href;
  copy(shared);
};
const obs=new ResizeObserver(paint);obs.observe(stage);
matchMedia('(max-width:655px)').addEventListener('change',()=>{updateMode();paint()});
stage.addEventListener('dblclick',e=>{if(e.target.closest('button,input'))return;
  if(e.sourceCapabilities?.firesTouchEvents)return;if(zoom>1)fit();else magnify(2.6,...local(e))});
stage.addEventListener('wheel',e=>{
  if(!loaded||!wide.open||e.ctrlKey||e.metaKey)return;
  e.preventDefault();magnify(zoom*Math.exp(-clamp(e.deltaY,-120,120)*.003),...local(e));
},{passive:false});
let moving=null,pinch=null,prevTap=null;
const points=new Map();
stage.addEventListener('pointerdown',e=>{
  if(!loaded||e.button!==0||e.target.closest('button,input'))return;
  points.set(e.pointerId,[e.clientX,e.clientY]);stage.setPointerCapture(e.pointerId);
  if(points.size===2){
    const [p,q]=[...points.values()];pinch={dist:Math.hypot(p[0]-q[0],p[1]-q[1]),zoom};moving=null;prevTap=null;
  }else if(points.size===1){
    moving={x:e.clientX,y:e.clientY,cx,cy,id:e.pointerId,t:Date.now(),anchor:local(e)};
    if(zoom>1)stage.classList.add('dragging');
  }
});
stage.addEventListener('pointermove',e=>{
  if(!points.has(e.pointerId))return;
  points.set(e.pointerId,[e.clientX,e.clientY]);
  if(pinch&&points.size===2){
    const [p,q]=[...points.values()];
    magnify(pinch.zoom*Math.hypot(p[0]-q[0],p[1]-q[1])/Math.max(pinch.dist,1));return;
  }
  if(!moving||moving.id!==e.pointerId)return;
  const dx=e.clientX-moving.x,dy=e.clientY-moving.y;
  if(zoom>1){
    const {w,h}=geom();
    cx=moving.cx-dx/(zoom*w);cy=moving.cy-dy/(zoom*h);
    if(focal&&Math.hypot(dx,dy)>4){focal=false;updateZoom()}paint();
  }else if(view==='swipe'&&Math.abs(dx)>3)setWipe(pointerPercent(e,stage));
});
function endMove(e){
  if(!points.has(e.pointerId))return;
  points.delete(e.pointerId);
  if(moving&&e.type==='pointerup'&&e.pointerType==='touch'&&Date.now()-moving.t<330&&Math.hypot(moving.x-e.clientX,moving.y-e.clientY)<10){
    if(prevTap&&Date.now()-prevTap.t<340&&Math.hypot(prevTap.x-e.clientX,prevTap.y-e.clientY)<22){
      e.preventDefault();if(zoom>1)fit();else magnify(2.6,...moving.anchor);prevTap=null;
    }else prevTap=moving;
  }
  pinch=null;moving=null;stage.classList.remove('dragging');
}
for(const event of ['pointerup','pointercancel','lostpointercapture'])stage.addEventListener(event,endMove);
function expansion(toggle){
  const button=$('expandView');
  button.querySelector('use').setAttribute('href',toggle?'#close':'#expand');
  title(button,toggle?say('退出全屏对照','Close expanded view'):say('全屏对照','Expand comparison'));
  updateMode();paint();highlight();
}
let yBefore=0;
$('expandView').onclick=()=>{
  if(wide.open){wide.close();return}
  yBefore=window.scrollY;
  $('desk').style.height=$('bench').offsetHeight+'px';
  wide.append($('bench'));wide.showModal();expansion(true);$('expandView').focus({preventScroll:true});
};
wide.addEventListener('close',()=>{
  $('desk').append($('bench'));$('desk').style.height='';expansion(false);
  window.scrollTo({top:yBefore,behavior:'instant'});$('expandView').focus({preventScroll:true});
});
document.addEventListener('keydown',e=>{
  if(e.altKey||e.metaKey||e.ctrlKey||e.target.matches('input,select,textarea')||popup.open||$('pictureDialog').open)return;
  if(!wide.open&&!$('bench').contains(document.activeElement))return;
  if(e.target.closest('a,button')&&[' ','Enter'].includes(e.key))return;
  const key=e.key,dir=['ArrowLeft','ArrowUp','ArrowRight','ArrowDown'].indexOf(key);
  if(dir>=0&&e.shiftKey&&zoom>1){
    e.preventDefault();cx+=([-.12,0,.12,0][dir])/zoom;cy+=([0,-.12,0,.12][dir])/zoom;focal=false;paint();updateZoom();return;
  }
  const commands={ArrowRight:()=>select(ix+1),ArrowLeft:()=>select(ix-1),'+':()=>magnify(zoom*1.5),'=':()=>magnify(zoom*1.5),'-':()=>magnify(zoom/1.5),'0':fit,'f':()=>$('expandView').click()};
  if(Object.hasOwn(commands,key)){e.preventDefault();commands[key]()}
});
for(const close of all('[data-close]'))close.onclick=()=>close.closest('dialog').close();
for(const dialog of [popup,$('pictureDialog')])dialog.addEventListener('click',e=>{
 if(e.target===dialog){const z=dialog.getBoundingClientRect();if(e.clientX<z.left||e.clientX>z.right||e.clientY<z.top||e.clientY>z.bottom)dialog.close()}
});
// GALLERY
function showSample(j){
  sample=j;
  const s=SAMPLES[j],base='gallery/'+s.id;
  all('#tabs button').forEach((el,n)=>attr(el,n===j));
  text('samplePos','Example '+pad(j+1)+' / 09');text('sampleName',tr(s.title));text('prompt',tr(s.text));
  $('sampleImg').src=base+'.png';$('sampleImg').alt=tr(s.title);
  const type=s.id==='chinese'?'csv':'json';
  $('exampleXML').href=base+'.cdxml';$('examplePNG').href=base+'.png';
  $('exampleCode').href='examples/'+s.id+'.'+type;text('exampleCode',type.toUpperCase()+' ↓');
}
function examples(){
  $('tabs').replaceChildren();
  SAMPLES.forEach((s,i)=>{const el=add($('tabs'),'button',tr(s.tab));el.onclick=()=>showSample(i)});
  showSample(sample);
}
$('showSample').onclick=()=>{
 const im=$('fullArt');im.src=$('sampleImg').src;im.alt=$('sampleImg').alt;
 text('artTitle',im.alt);$('pictureDialog').showModal();
};
for(const btn of all('[data-copy]'))btn.onclick=()=>copy($(btn.dataset.copy).textContent);
function setup(){
  const c=$('client').value, m=c==='mcp', cli=c==='cli';
  const name=c==='codex'?'$molquill-chemdraw':'molquill-chemdraw';
  text('step1',m||cli?say('解压源码包，在项目根目录用独立 Python 环境运行。','Unzip the source and run in a virtual environment at the project root.'):say('解压源码包，在含有 install.py 的目录运行，安装到当前用户的技能目录。','Unzip the source. From the folder containing install.py, install for your user account.'));
  text('installCode',m||cli?'python -m pip install ".['+(m?'mcp,':'')+'paper]"\npython -m molquill setup-paper':'python install.py --client '+c+' --scope user --paper');
  text('step2',m?say('将下列命令拆成程序和参数，替换为实际的绝对路径。','Split the following into the executable and arguments. Use absolute paths.'):cli?say('用附带的原创 PDF 重绘两个分子。','Reconstruct two molecules from the supplied practice PDF.'):say('重启客户端，在新会话中附上论文 PDF，试试这句话。','Restart the client, attach a paper PDF and try this request.'));
  text('tryCode',m?'python -m molquill mcp --root drawings --engine portable --inbox papers':cli?'python -m molquill replicate --input gallery/reference.pdf --map gallery/recipe.json --out replica':say('用 '+name+' 复刻附件中的 Scheme 2。逐个核对键连、立体化学和箭头，标出存疑处，交付可编辑图稿与原图对照。','Use '+name+' to redraw Scheme 2 from the attached PDF. Check connectivity, stereo and arrows, flag uncertainties and return editable files with a source comparison.'));
  text('tip',m?say('请先创建专用输入目录 papers。仅放入允许客户端读取的文件，预览内容可能传给 AI 服务商。','Create a dedicated papers directory first. Use only files approved for the client. Previews may reach the AI provider.'):cli?say('请使用新输出目录。打开 replica/review.html 核对。','Use a fresh output directory. Inspect replica/review.html.'):say('安装程序会保留已有目录。客户端需有本地执行权限，上传论文前请核对其隐私设置。','Existing installations are preserved. The client needs local execution access. Check its privacy settings before attaching papers.'));
  text('skillCode','python scripts/setup_env.py --paper'+(m?' --mcp':''));
}
$('client').onchange=setup;
function appears(rec){
 const list=table();
 return rec.sheet===2?alternate:!alternate||!list.some(other=>other.sheet===2&&rec.pos===other.pos);
}
function defaultRecord(){
 const all=table();
 if(archive)return 0;
 if(chosen>=0&&all[chosen]&&appears(all[chosen]))return chosen;
 const hot=all[current().hot];
 if(alternate&&all.some(r=>r.sheet===2))return all.findIndex(r=>r.sheet===2);
 return hot?current().hot:0;
}
function changeMolecule(n){
 const valid=table().map((r,i)=>appears(r)?i:-1).filter(i=>i>=0);
 const k=valid.indexOf(defaultRecord());
 locate(valid[(k+valid.length+n)%valid.length]);
}
$('backMol').onclick=()=>changeMolecule(-1);
$('nextMol').onclick=()=>changeMolecule(1);
function togglePin(){
 const el=$('clearSpot');
 el.hidden=chosen<0;
 attr(el,showPin);
 el.querySelector('use').setAttribute('href',showPin?'#close':'#target');
 title(el,showPin?say('隐藏定位圈，保持缩放','Hide marker and keep zoom'):say('显示定位圈','Show marker'));
}
$('clearSpot').onclick=()=>{showPin=!showPin;togglePin();paint()};
$('molChoice').onchange=e=>{if(e.target.value!=='')locate(+e.target.value)};
function inspector(rec){
 const info=$('inspector');
 info.replaceChildren();info.hidden=archive;if(archive||!rec)return;
 const point=chosen>=0?rec.sites[siteNo]:null;
 const top=add(info,'div',undefined,'index-head');
 const jump=add(top,'button',say('结构 ','Entry ')+rec.label+' ↗');
 jump.onclick=()=>{locate(defaultRecord());if(!wide.open)$('stage').scrollIntoView({block:'center',behavior:motion()})};
 title(jump,say('在图中定位 ','Locate ')+rec.label);
 const cp=add(top,'button',say('复制 SMILES','Copy SMILES'),'clip-structure');cp.onclick=()=>copy(rec.smiles);
 const line=add(info,'div',undefined,'index-formula');
 const formula=add(line,'b');
 for(const bit of rec.formula.split(/(\d+)/))if(/^\d/.test(bit))add(formula,'sub',bit);else formula.append(bit);
 const verdict=rec.print?say('标注冲突','Label conflict'):rec.checked?say('图面匹配','Graph match'):say('构型待核','Stereo conflict');
 add(line,'span',verdict,rec.print||!rec.checked?'flag':'agree');
 const msg=add(info,'p');
 if(point){
   const [,,cip,type,evidence,flag]=point;
   const cues={projection:['透视关系','perspective'],geometry:['几何关系','geometry'],wedge:['楔形键','wedge'],wavy:['波浪键','wavy bond'],inside_angle:['小夹角内的楔键','narrow-angle wedge'],split_outline:['轮廓中断','interrupted outline']};
   msg.textContent=say('位点 ','Site ')+(siteNo+1)+'  ·  '+(type==='t'?say('四面体中心','tetrahedral centre'):say('双键','double bond'))+'  ·  '+(cip==='?'?say('未指定','open'):cip)+(cues[evidence]?'  ·  '+tr(cues[evidence]):'')+(flag==='J'?say(' · 环结点',' · ring junction'):'');
 }else{
   const open=rec.sites.filter(s=>s[2]==='?').length;
   const groups=[['t','四面体中心','tetrahedral'],['d','双键','alkene']];
   let terms=[];
   groups.forEach(([key,cn,en])=>{const values=rec.sites.filter(s=>s[3]===key&&s[2]!=='?').map(s=>s[2]);
    if(values.length)terms.push(say(cn+' '+values.length,values.length+' '+en)+(values.length<=8?' ('+values.join(', ')+')':''))});
   if(open)terms.push(say('未指定 '+open,open+' open'));
   msg.textContent=terms.join(' · ')||say('未检测到可标记的立体位点。','No stereochemical site to mark.');
 }
}
function lens(){
 $('lens').hidden=archive;
 if(archive){inspector(null);return}
 const list=table(),k=defaultRecord(),item=list[k],sel=$('molChoice');
 inspector(item);sel.replaceChildren();
 const top=add(sel,'option',say('定位结构','Locate molecule'));top.value='';top.disabled=true;
 list.forEach((a,i)=>{
  if(!appears(a))return;
  const label=(!a.checked||a.print?'!  ':'')+a.label;
  const opt=add(sel,'option',label);opt.value=i;opt.title=a.formula;opt.setAttribute("aria-label",label+" · "+a.formula);
 });
 sel.value=k;sel.title=item.label+'  ·  '+item.formula;
 togglePin();
 const panel=$('sites');panel.replaceChildren();
 if(!item.sites.length){
  const goMol=add(panel,'button',say('放大分子','Inspect molecule'));goMol.onclick=()=>locate(k);return;
 }
 const caption=add(panel,'span',say('定位','Site'),'lens-tag');
 caption.title=say('从左往右按软件记录顺序编号，非文献碳号','Listed in software order, not source carbon numbering');
 item.sites.forEach((entry,i)=>{
  const [,,cip,kind,ev,flag]=entry;
  const btn=add(panel,'button',undefined,'site-dot');
  const label=cip==='?'?say('未指定','open'):cip;
  add(btn,'small',String(i+1));add(btn,'b',cip);
  if(flag==='!'){btn.classList.add('attention');add(btn,'i','!')}
  title(btn,item.label+' · '+say('位点 ','site ')+(i+1)+' · '+(kind==='d'?say('双键 ','alkene '):say('四面体 ','tetrahedral '))+label+(flag==='!'?say(' · 分歧',' · conflict'):''));
  attr(btn,chosen===k&&siteNo===i);btn.onclick=()=>{locate(k,i);const next=all('#sites button')[i];next?.focus({preventScroll:true})};
 });
 const selected=panel.querySelector('[aria-pressed=true]')||panel.querySelector('.attention');
 if(selected)panel.scrollLeft=selected.offsetLeft-panel.offsetLeft-panel.clientWidth/2+22;
}
function clearChoice(){
 chosen=siteNo=-1;
 if(!archive){lens();showRecord(defaultRecord())}
}
function restore(v){
 const base=current().frames[0],next=parts().frames[0];
 return [(v[0]-base[0])/base[2]*next[2]+next[0],(v[1]-base[1])/base[3]*next[3]+next[1]];
}
function locate(k,s=-1,remember=true,customView=false){
 const row=table()[k];if(!row||archive)return;
 if(!appears(row))switchSheet(row.sheet===2);
 showPin=true;chosen=k;siteNo=row.sites[s]?s:-1;focal=false;
 const [x,y,u,v]=row.rect;
 const pt=siteNo>=0?row.sites[siteNo]:[(x+u)/2,(y+v)/2];
 if(!customView){
  [cx,cy]=restore(pt);
  zoom=siteNo>=0?Math.min(8,Math.max(3.6,1.05/Math.max(u-x,v-y))):clamp(.68/Math.max(u-x,v-y),1.85,6);
  if(view==='swipe'&&Math.abs(wipe-50)<7)setWipe(28);
 }
 showRecord(k);lens();paint();updateZoom();
 if(remember)keepURL();
}
const marks=[a,b].map(el=>add(el,'span',undefined,'pointer-ring'));
function pin(W,H,left,top){
 const row=showPin&&!archive&&chosen>=0&&table()[chosen];
 for(const marker of marks){
  marker.hidden=!row;
  if(!row)continue;
  const t=row.sites[siteNo], [x,y,u,v]=row.rect;
  const loc=restore(t||[(x+u)/2,(y+v)/2]);
  const [x0,y0]=restore([x,y]), [x1,y1]=restore([u,v]);
  marker.classList.toggle('around',!t);marker.classList.toggle('warn',t?t[5]==='!':!row.checked||row.print===true);
  marker.style.left=(left+W*loc[0])+'px';marker.style.top=(top+H*loc[1])+'px';
  marker.style.width=t?'34px':(W*(x1-x0)+27)+'px';
  marker.style.height=t?'34px':(H*(y1-y0)+27)+'px';
  marker.dataset.name=t?t[2]:row.label;
  marker.setAttribute('aria-hidden','true');
 }
}
function showRecord(k){
  const items=table(), rec=items[k];
  all('#formulaList button').forEach((btn,i)=>attr(btn,i===k));
  const wrap=$('record');wrap.replaceChildren();
  const atomHead=add(wrap,'div',undefined,'record-head');
  add(atomHead,'b',say('图中标号 ','Label ')+rec.label+'  ·  '+rec.formula);
  const cp=add(atomHead,'button',say('复制 SMILES','Copy SMILES'),'plain');cp.onclick=()=>copy(rec.smiles);
  add(wrap,'code',rec.smiles);add(wrap,'code','InChIKey  '+rec.ik);
  if(!archive){
    const note=rec.print?say('印刷 R 与图示 S 有冲突。','Printed R conflicts with the S drawn here.'):rec.checked?say('该位置与图面参照匹配。','This position matches the figure reference.'):say('该位置有立体化学分歧，复用前请查原文。','This position has a stereo discrepancy. Consult the paper before reuse.');
    const tip=add(wrap,'p',note+say('  CDX 图稿 ','  CDX sheet ')+rec.sheet+say('，结构 ',' · structure ')+rec.pos,rec.checked&&!rec.print?'ok':'bad');
    const action=add(wrap,'button',say('在图中查看','Locate on drawing')+' ↗','plain');
    action.onclick=()=>{if(!wide.open)view='pair';updateMode();locate(k);refreshImages();jump()};
    return;
  }
  if(!rec.checks.length)add(wrap,'p',say('该位置没有补充材料组成或指定 PubChem 结构对照。','This occurrence has no SI composition or selected PubChem comparison.'));
  for(const check of rec.checks){
    const line=add(wrap,'div',undefined,'evidence'), row=add(line,'div',undefined,'reference');
    let name=check.name.replace(/^10\.[^|]*\| /,'');
    const isDoc=check.url.includes('.doc');
    const label=add(row,'a',name+(isDoc?say(' · 下载文档',' · DOC download'):'')+' ↗');
    label.href=check.url;label.rel='noopener noreferrer';label.target='_blank';
    add(row,'b',check.match?say('相符','Match'):say('有差异','Mismatch'),check.match?'ok':'bad');
    if(check.ref)add(line,'p',check.ion+'　'+say('来源组成 ','Reported ')+check.ref+'　·　'+say('按图计算 ','Calculated ')+check.read);
    if(check.expected){
      add(line,'p',say('来源 InChIKey ','Reference InChIKey ')+check.expected);
      if(check.expected!==check.struct)add(line,'p',say('按图读回 ','Read back ')+check.struct);
    }
  }
}
function records(){
  const items=table();$('formulaList').replaceChildren();
  items.forEach((rec,j)=>{
    const t=add($('formulaList'),'button');
    t.onclick=()=>showRecord(j);
    add(t,'b',rec.label);
    for(const bit of rec.formula.split(/(\d+)/))if(/^\d/.test(bit))add(t,'sub',bit);else t.append(bit);
    if(archive?rec.checks.some(c=>!c.match):!rec.checked||rec.print)add(t,'i','!');
    title(t,say('核对 ','Review ')+rec.label+' · '+rec.formula);
  });
  if(!archive){showRecord(defaultRecord());return}
  let idx=items.findIndex(it=>it.checks.some(x=>!x.match));
  if(idx===-1)idx=items.findIndex(it=>it.checks.length);
  showRecord(Math.max(0,idx));
}
function orient(){
  const ratio=parts().w/parts().h, W=stage.clientWidth, H=stage.clientHeight;
  const stack=view==='pair'&&(matchMedia('(max-width:655px)').matches||ratio>W/H*1.035);
  const changed=stage.classList.contains('stack')!==stack;
  stage.classList.toggle('stack',stack);
  if(changed&&view==='pair')refreshLegend();
}
function markers(){
  const rings=[a,b].map(pane=>add(pane,'i',undefined,'reticle'));
  stage.addEventListener('pointermove',e=>{
    if(e.pointerType!=='mouse'||view!=='pair'||e.buttons||!loaded)return;
    const p=e.target.closest('.pane');
    if(!p){rings.forEach(el=>el.hidden=true);return}
    const rect=p.getBoundingClientRect();
    for(const ring of rings){
      ring.style.left=(e.clientX-rect.left)+'px';
      ring.style.top=(e.clientY-rect.top)+'px';
      ring.hidden=false;
    }
  });
  const hide=()=>rings.forEach(el=>el.hidden=true);
  hide();stage.addEventListener('pointerleave',hide);stage.addEventListener('pointerdown',hide);
}
function jump(){
  const arrive=$('bench'), bounds=arrive.getBoundingClientRect();
  const room=window.innerHeight-bounds.height;
  const dy=room<150?Math.max(8,room/2):Math.min(207,room-14);
  window.scrollTo({top:window.scrollY+bounds.top-dy,behavior:motion()});
}

function draw(){
 updateStatic();highlights();makeFilm();highlight();meta();examples();setup();setIntro(+$('frontRange').value);refreshImages();
}
$('lang').onclick=()=>{english=!english;draw();keepURL(fitHash())};
markers();draw();
function applyDetail(query){
 const number=(key,min,max,fallback)=>{
   if(!query.has(key))return fallback;
   const n=Number(query.get(key));
   return Number.isFinite(n)?clamp(n,min,max):fallback;
 };
 if(query.get('focus')==='1')openFocus();
 else{
   zoom=number('zoom',1,8,1);cx=number('x',0,1,.5);cy=number('y',0,1,.5);
   if(!archive&&query.has('mol'))locate(Number(query.get('mol'))-1,Number(query.get('site'))-1,false,query.has('zoom'));
 }
 if(!archive&&chosen>=0&&query.get('marker')==='0'){showPin=false;togglePin()}
 setWipe(number('wipe',0,100,wipe));
 updateZoom();paint();
}
applyDetail(param);
for(const link of all('a[href="#lab"]')){
 link.onclick=e=>{
   if(e.ctrlKey||e.metaKey||e.shiftKey)return;
   e.preventDefault();
   try{history.pushState(null,'',shareUrl('#lab',true))}catch(_){}
   jump();
 };
}
window.addEventListener('popstate',()=>{
 const incoming=new URLSearchParams(location.search);
 const id=posInList(incoming.get('scheme')||66);
 if(id<0)return;
 english=incoming.get('lang')==='en';view=modes.includes(incoming.get('view'))?incoming.get('view'):'swipe';
 select(id,false,incoming.get('edition')==='review'||incoming.get('notation')==='1');
 alternate=!!current().alt&&incoming.get('variant')==='2';
 notation=archive&&!!current().short&&incoming.get('notation')==='1';draw();
 applyDetail(incoming);
 if(fitHash())requestAnimationFrame(jump);
});
if(fitHash())window.addEventListener('load',()=>requestAnimationFrame(jump),{once:true});
})();
