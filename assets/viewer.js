/* MolQuill 0.3.1. All artwork is local. No telemetry or document uploads. */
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
let ix=STUDIES.findIndex(r=>r.id===param.get('scheme'));
if(ix<0)ix=3;
let view=modes.includes(param.get('view'))?param.get('view'):'swipe';
let notation=ix===12&&param.get('notation')==='1';
let zoom=1,cx=.5,cy=.5,focal=false,wipe=50,sample=0,loadRevision=0,loaded=false;
const current=()=>STUDIES[ix];
const parts=()=>notation?current().short:current();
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
  if(includeDetail){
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
    const u=shareUrl(hasCase?'#lab':location.hash);
    if(!hasCase&&!param.has('scheme')&&ix===3&&view==='swipe')u.searchParams.delete('scheme');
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
  const range=$('frontRange'),art=$('heroCanvas');
  const x=clamp(Math.round(val),0,100);
  range.value=x;range.setAttribute('aria-valuetext',say('文献原图 ','Paper ')+x+'%');
  art.style.setProperty('--split',x+'%');
  const im=art.querySelector('img');
  if(im.clientWidth)art.style.setProperty('--hero-cut',clamp(50+(x-50)*art.clientWidth/im.clientWidth,0,100)+'%');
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
  STUDIES.forEach((r,j)=>{
    const f=add($('film'),'button',undefined,'frame');
    title(f,r.id+' · '+tr(r.title));f.dataset.case=r.id;
    const thumb=add(f,'img');thumb.alt='';thumb.src='lab/'+r.id+'/thumb.png';thumb.decoding='async';
    add(f,'b',r.id);
    f.addEventListener('click',()=>select(j));
  });
}
function highlight(scroll=true){
  const frames=all('.frame'),f=frames[ix];
  frames.forEach((el,j)=>attr(el,j===ix));
  if(!scroll)return;
  const film=$('film'), rect=f.getBoundingClientRect(), bounds=film.getBoundingClientRect();
  if(rect.left<bounds.left+3 || rect.right>bounds.right-3){
    film.scrollTo({left:film.scrollLeft+rect.left-bounds.left+(rect.width-bounds.width)/2,behavior:motion()});
  }
}
function directory(){
  const q=$('find').value.toLowerCase().trim().replace(/[₀-₉]/g,n=>n.charCodeAt(0)-0x2080);
  const list=$('indexList');list.replaceChildren();
  STUDIES.forEach((r,j)=>{
    if(q&&![r.id,r.author,r.doi,r.bibtitle,r.title,r.year,r.tag,r.formulas,kind(r)].join(' ').toLowerCase().includes(q))return;
    const item=add(list,'button');attr(item,j===ix);item.dataset.index=r.id;
    add(item,'b',r.id);const im=add(item,'img');im.src='lab/'+r.id+'/thumb.png';im.alt='';
    const body=add(item,'span',tr(r.title));add(body,'small',r.author+' · '+r.year+' · '+tr(r.tag));
    item.addEventListener('click',()=>{popup.close();select(j)});
  });
  if(!list.children.length)add(list,'p',say('没有找到相符的图式，试试作者姓氏或图号。','No match. Try a surname or scheme number.'));
}
$('browse').onclick=()=>{$('find').value='';directory();popup.showModal();$('find').focus()};
$('find').oninput=directory;
$('find').addEventListener('keydown',e=>{
 if(e.key==='Enter'&&$('indexList').children.length===1){
   e.preventDefault();e.stopPropagation();$('indexList').querySelector('button')?.click();
 }
});
function kind(r){
  return tr({vector:['矢量图 · 复核稿','Vector · reviewed'],stereo:['矢量图 · 补录构型','Vector · assigned stereo'],
    raster:['位图 · 人工标点','Raster · marked by hand'],graphic:['矢量图 · 人工标注','Vector · annotated']}[r.kind]);
}
function meta(){
  const r=current(), p=parts(), id=r.id;
  text('caseNo',id+' / 15');text('method',kind(r));text('caseName',tr(r.title));
  $('notation').hidden=!r.short;attr($('explicit'),!notation);attr($('compact'),notation);
  text('look',tr(r.look));text('warning',tr(r.warn));
  text('n',r.n);text('f1',pct(p.f1));text('iou',pct(p.iou));
  text('article',r.author+' ('+r.year+') ↗');$('article').href=r.url;$('article').title=r.bibtitle;
  text('sourcePDF','Scheme '+r.scheme+(r.id==='11'?say(' 末两步',' excerpt'):'')+' · PDF p. '+r.page+' ↗');
  $('sourcePDF').href=r.pdf;
  $('credit').href='sources.html#s-'+id;
  $('license').href=r.licurl;text('license',r.lic);$('nc').hidden=!r.lic.includes('-NC');
  $('editPack').href='lab/'+id+'/MolQuill-'+id+'.zip';$('editPack').download='MolQuill-'+id+'.zip';
  text('checked',say('外部对照 ','Referenced ')+r.measured+' / '+r.n);
  text('checks',say('各位置由图内标号和分子式标识。本图有 '+r.ns+' 次补充材料组成比对、'+r.nk+' 次指定 PubChem 结构比对，覆盖可能重叠。'+r.arrows+' 支直箭头中有 '+r.linked+' 支已指定结构两端。','Occurrences are listed by figure label and formula. There are '+r.ns+' SI composition checks and '+r.nk+' comparisons with selected PubChem records. Coverage may overlap. '+r.linked+' of '+r.arrows+' straight arrows have assigned molecular endpoints.'));
  records();
  text('wideCredit',id+' / 15　'+r.author+' · '+r.year+' · Scheme '+r.scheme+' · '+r.lic+(r.lic.includes('-NC')?say(' · 仅限非商业',' · Noncommercial'):''));
  setWipe(wipe);
  updateMode();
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
  for(const im of [paper,remake]){
    im.style.width=W+'px';im.style.height=H+'px';
    im.style.transform='translate('+left+'px,'+top+'px)';
  }
}
function fit(){zoom=1;cx=.5;cy=.5;focal=false;paint();updateZoom()}
function magnify(k,x=0,y=0){
  const {w,h}=geom(),z=clamp(k,1,8);
  cx+=x/w*(1/zoom-1/z);cy+=y/h*(1/zoom-1/z);
  zoom=z;focal=false;paint();updateZoom();
}
function openFocus(){
  if(focal){fit();return}
  const [x,y,z]=current().at;
  zoom=z;cx=x;cy=y;focal=true;paint();updateZoom();
}
function local(e){
 const pane=view==='pair'&&b.contains(e.target)?b:a;
 const rect=pane.getBoundingClientRect();
 return [e.clientX-rect.left-rect.width/2,e.clientY-rect.top-rect.height/2];
}
const pending=new WeakMap(), retries=new Map();
function refreshImages(){
  const r=current(),serial=++loadRevision;
  const base='lab/'+r.id+'/', maps=view==='overlay'||view==='diff';
  const url=key=>base+(notation?(key==='cdx'?'short':'short-'+key):key)+'.png';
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
  if(!maps)tasks.push(load(remake,url('cdx'),tr(r.title)+' · '+say('ChemDraw 复核稿','Reviewed ChemDraw export')));
  Promise.all(tasks).then(()=>{
    if(serial!==loadRevision)return;
    const expected=maps?[paper]:[paper,remake];
    if(expected.some(el=>!el.complete||!el.naturalWidth||el.currentSrc!==el.src))throw new Error('Image changed during load');
    loaded=true;paint();stage.classList.remove('busy');
  }).catch(()=>{if(serial===loadRevision)$('retry').hidden=false})
    .finally(()=>{clearTimeout(timer);if(serial===loadRevision){$('loading').hidden=true;stage.setAttribute('aria-busy','false')}});
}
function select(j,remember=true){
  ix=(j+STUDIES.length)%STUDIES.length;
  notation=false;wipe=50;meta();fit();highlight();refreshImages();
  if(remember)keepURL();
}
$('previous').onclick=()=>select(ix-1);$('next').onclick=()=>select(ix+1);
$('show04').onclick=e=>{e.preventDefault();view='swipe';select(3);setWipe(+$('frontRange').value);jump()};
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
function showRecord(k){
  const items=RECORDS[current().id], rec=items[k];
  all('#formulaList button').forEach((btn,i)=>attr(btn,i===k));
  const wrap=$('record');wrap.replaceChildren();
  const atomHead=add(wrap,'div',undefined,'record-head');
  add(atomHead,'b',say('图中标号 ','Label ')+rec.label+'  ·  '+rec.formula);
  const cp=add(atomHead,'button',say('复制 SMILES','Copy SMILES'),'plain');cp.onclick=()=>copy(rec.smiles);
  add(wrap,'code',rec.smiles);add(wrap,'code','InChIKey  '+rec.ik);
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
  const items=RECORDS[current().id];$('formulaList').replaceChildren();
  items.forEach((rec,j)=>{
    const t=add($('formulaList'),'button');
    t.onclick=()=>showRecord(j);
    add(t,'b',rec.label);
    for(const bit of rec.formula.split(/(\d+)/))if(/^\d/.test(bit))add(t,'sub',bit);else t.append(bit);
    if(rec.checks.some(c=>!c.match))add(t,'i','!');
    title(t,say('核对 ','Review ')+rec.label+' · '+rec.formula);
  });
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
 updateStatic();makeFilm();highlight();meta();examples();setup();setIntro(+$('frontRange').value);refreshImages();
}
$('lang').onclick=()=>{english=!english;draw();keepURL(fitHash())};
markers();draw();
function number(key,min,max,fallback){
  if(!param.has(key))return fallback;
  const n=Number(param.get(key));
  return Number.isFinite(n)?clamp(n,min,max):fallback;
}
if(param.get('focus')==='1')openFocus();
else{
  zoom=number('zoom',1,8,1);cx=number('x',0,1,.5);cy=number('y',0,1,.5);updateZoom();paint();
}
setWipe(number('wipe',0,100,50));
for(const link of all('a[href="#lab"]')){
 link.onclick=e=>{
   if(e.ctrlKey||e.metaKey||e.shiftKey)return;
   e.preventDefault();
   try{history.pushState(null,'',shareUrl('#lab',true))}catch(_){}
   jump();
 };
}
if(fitHash())window.addEventListener('load',()=>requestAnimationFrame(jump),{once:true});
})();
