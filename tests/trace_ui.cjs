// Minimal DOM and file download mock. Only run on the project's own generated test page.
const vm = require("node:vm");
const fs = require("node:fs");
const assert = require("node:assert/strict");
const html = fs.readFileSync(process.argv[2], "utf8");
const script = html.split("<script>")[1].split("</script>")[0];
const nodes = Object.create(null);
let blob;
class El {
  constructor() {
    this.children=[]; this.style={}; this.clientWidth=520;
  }
  appendChild(v) { this.children.push(v); }
  replaceChildren() { this.children=[]; }
  setAttribute(k,v) { this[k]=v; }
  getBoundingClientRect() { return {width:520,height:260,left:0,top:0}; }
  click() {}
}
for(const [,id] of html.matchAll(/\bid="(\w+)"/g))nodes[id]=new El();
nodes.visible.checked=true;
const ctx=vm.createContext({
  document:{getElementById:id=>nodes[id],createElementNS:()=>new El(),createElement:()=>new El()},
  window:{addEventListener(){}},Blob,Option:El,setTimeout(){},
  URL:{createObjectURL:x=>{blob=x;return "mock"},revokeObjectURL(){}}
});
const run=s=>vm.runInContext(s,ctx,{timeout:2000});
run(script);
const {atom,done,fit,save,source,guide,undo,clear}=nodes;
const click=(x,y)=>source.onclick({clientX:x,clientY:y});
function pick(i) {
  const m=run("model()");
  const [x,y]=m.atoms[i];
  guide.onclick({clientX:x/m.dimensions[0]*520,clientY:y/m.dimensions[1]*260});
  assert.equal(Number(atom.value),i);
}
if (process.argv[4]==="exercise"){
  assert.equal(atom.children.length,14);
  pick(0);click(472*520/1200,177*260/645);
  pick(7);click(976*520/1200,395*260/645);
  fit.onclick();
  assert.equal(nodes.message.textContent,"");
  const row=run("documentData().molecules[0]");
  assert.equal(row.points.length,14);
  assert(Math.abs(row.points[1][0]*1200-410)<3);
  assert(Math.abs(row.points[1][1]*645-284)<4);
  done.checked=true;done.onchange();save.onclick();assert(blob);
  blob.text().then(raw=>{
    assert.deepEqual(JSON.parse(raw).molecules[0].anchor_atoms,[0,7]);
    fs.writeFileSync(process.argv[3],raw,{flag:"wx"});
  });
}else{
assert.equal(atom.children.length,3);
assert(save.disabled && fit.disabled);
click(90,170);
assert(fit.disabled);
pick(2); click(300,170);
assert(!fit.disabled);
fit.onclick();
const coords=run("documentData().molecules[0].points");
assert(Math.abs(coords[1][0]*520-195)<.01);
assert(Math.abs(coords[1][1]*260-109.38)<.1);
assert(save.disabled);
pick(1); click(195,110);
assert(!run("documentData().molecules[0].anchor_atoms"));
undo.onclick();
assert.equal(run("documentData().molecules[0].anchor_atoms.length"),2);
clear.onclick();
assert(fit.disabled && save.disabled);
undo.onclick();
assert(!fit.disabled && save.disabled);
done.checked=true;
done.onchange();
assert(!save.disabled);
save.onclick();
assert(blob);
blob.text().then(raw=>{
 const parsed=JSON.parse(raw);
 assert.deepEqual(parsed.molecules[0].anchor_atoms,[0,2]);
 fs.writeFileSync(process.argv[3],raw,{flag:"wx"});
});
}
