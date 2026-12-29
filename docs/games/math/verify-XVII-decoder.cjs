const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XVII-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {addEventListener(){},append(){},replaceChildren(){}}}};
const samples=JSON.parse(fs.readFileSync(require('node:path').join(__dirname,'checks-XVII.json'),'utf8')).laver.samples;
const ctx=vm.createContext({document:doc,assert,samples});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(forms.length,120);
for(let r of plans)assert.equal(new Set(r.flat()).size,60);
for(let i=0;i<=5;i++){
 load(i);let v=ins.map(t=>BigInt(t.value)),{x,L}=decode(v);
 if(i<=2)assert.equal(L[0].diff.length,i?7:0);
 if(i===3)assert.deepEqual(L.map(z=>z.diff.length),[7,8]);
 if(i===4){assert.equal(L.length,15);assert.ok(L.every(z=>z.diff.length===14))}
 if(i===5)assert.equal(x[0],0n)
}
let seed=270017;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let k=0;k<3000;k++){
 const x=V.map(()=>BigInt(rnd()%150-75)),y=forms.map(f=>sum(x,f)),q=new Set();
 while(q.size<7)q.add(rnd()%120);
 for(const j of q)y[j]+=BigInt(1+rnd()%90);
 assert.deepEqual(plans.map(r=>r.map(([a,b,c,d])=>2n*y[a]-y[b]-y[c]+y[d]).sort(cmp)[7]),x.map(t=>2n*t));
 if(k<100){
  while(q.size<14){let j=rnd()%120;if(!q.has(j)){q.add(j);y[j]-=37n}}
  assert.ok(decode(y).L.some(z=>z.x.every((a,i)=>a===2n*x[i])))
 }
}
load(2);ins.forEach(t=>t.value='-0,75');compute();assert.equal($('r0_0').textContent,'−0,375');
ins[0].value='';compute();assert.match($('status').textContent,/Заполните/);
assert.equal(series.length,129);
for(const [X,c,d] of samples){
 const r=series.find(w=>w[0]===X);
 assert.ok(Math.abs(r[1]-c)<1e-8&&Math.abs(r[2]-d)<1e-9);
}
for(let i=0;i<=128;i++){
 $('slider').value=String(i);graph();
 assert.ok(!$('graph').innerHTML.includes('NaN'));
 for(let k of [2,4])assert.ok(series[i][k]>0&&series[i][k]<3);
}
assert.ok(series[128][2]-series[128][4]>2);
`,ctx);
console.log('OK: 6 demos, 3000 seven-error trials, 100 list trials, 129 chart positions, 5 Python samples');
console.log(vm.runInContext('series[128]',ctx));
