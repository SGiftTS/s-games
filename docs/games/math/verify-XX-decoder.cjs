const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XX-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {addEventListener(){},append(){},replaceChildren(){}}}};
const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(forms.length,171);assert.equal(new Set(keys).size,171);
for(let i of V){
 const c=F.map(()=>0);assert.equal(plans[i].length,19);
 for(const row of plans[i]){
  for(const [q] of row){assert.ok(q>=0);c[q]++}
  for(let k of V)assert.equal(row.reduce((s,[q,a])=>s+(F[q].includes(k)?a:0n),0n),k===i?3n:0n)
 }
 assert.equal(Math.max(...c),1);assert.equal(c.reduce((a,b)=>a+b),86)
}
for(let i=0;i<=5;i++){
 load(i);let v=ins.map(t=>BigInt(t.value)),L=(i===2?pairOnly(v):mixed(v)).L;
 if(i<2)assert.equal(L[0].diff.length,9*i);
 if(i===2)assert.deepEqual(L.map(z=>z.diff.length),[9,9]);
 if(i===3)assert.deepEqual(L.map(z=>z.diff.length),[9,10]);
 if(i===4)assert.deepEqual(L.map(z=>z.diff.length),[16,17,17,17,17,17,17,17,17]);
 if(i===5)assert.equal($('r0_0').textContent,'0')
}
let seed=260020;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let k=0;k<3000;k++){
 let x=V.map(()=>BigInt(rnd()%150-75)),y=encode(x,F),q=new Set();
 while(q.size<9)q.add(rnd()%171);
 for(const j of q)y[j]+=BigInt(1+rnd()%90);
 assert.deepEqual(votes(y).map(v=>v[9]),x.map(t=>3n*t));
 assert.deepEqual(direct(y),x);
 if(k<100){
  const p=encode(x,P);for(const j of q)p[j]+=20n;
  assert.ok(pairOnly(p).L.some(z=>z.x.every((a,i)=>a===2n*x[i])));
  while(q.size<17){let j=rnd()%171;if(!q.has(j)){q.add(j);y[j]-=37n}}
  assert.ok(mixed(y).L.some(z=>z.x.every((a,i)=>a===3n*x[i])))
 }
}
load(2);ins.forEach(t=>t.value='-0,75');compute();assert.equal($('r0_0').textContent,'−0,375');
ins[0].value='';compute();assert.match($('status').textContent,/Заполните/);


for(let i=0;i<=10;i++){
 $('slider').value=String(i);let [pos,neg]=paint();
 assert.ok(!$('graph').innerHTML.includes('NaN')&&Math.min(pos,neg)>0);
 if(i===0)assert.ok(pos>neg);
 if(i===10)assert.ok(pos<neg);
}
for(const rows of secondPlans)assert.equal(new Set(rows.flat().map(r=>r[0])).size,70);
`,ctx);
console.log('OK: 6 demos, 3000 nine-error trials with both methods, 100 pure-pair trials and list17 trials, 11 sizes');
