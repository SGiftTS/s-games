const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XVI-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {addEventListener(){},append(){},replaceChildren(){}}}};
const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(forms.length,105);assert.equal(new Set(keys).size,105);
for(let i of V){
 const c=F.map(()=>0);assert.equal(plans[i].length,15);
 for(const row of plans[i]){
  for(const [q] of row){assert.ok(q>=0);c[q]++}
  for(let k of V)assert.equal(row.reduce((s,[q,a])=>s+(F[q].includes(k)?a:0n),0n),k===i?3n:0n)
 }
 assert.equal(Math.max(...c),1);assert.equal(c.reduce((a,b)=>a+b),66)
}
for(let i=0;i<=5;i++){
 load(i);let v=ins.map(t=>BigInt(t.value)),L=(i===2?pairOnly(v):mixed(v)).L;
 if(i<2)assert.equal(L[0].diff.length,7*i);
 if(i===2)assert.deepEqual(L.map(z=>z.diff.length),[7,7]);
 if(i===3)assert.deepEqual(L.map(z=>z.diff.length),[7,8]);
 if(i===4)assert.deepEqual(L.map(z=>z.diff.length),[12,13,13,13,13,13,13]);
 if(i===5)assert.equal($('r0_0').textContent,'0')
}
let seed=260016;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let k=0;k<3000;k++){
 let x=V.map(()=>BigInt(rnd()%150-75)),y=encode(x,F),q=new Set();
 while(q.size<7)q.add(rnd()%105);
 for(const j of q)y[j]+=BigInt(1+rnd()%90);
 assert.deepEqual(votes(y).map(v=>v[7]),x.map(t=>3n*t));
 if(k<100){
  const p=encode(x,P);for(const j of q)p[j]+=20n;
  assert.ok(pairOnly(p).L.some(z=>z.x.every((a,i)=>a===2n*x[i])));
  while(q.size<13){let j=rnd()%105;if(!q.has(j)){q.add(j);y[j]-=37n}}
  assert.ok(mixed(y).L.some(z=>z.x.every((a,i)=>a===3n*x[i])))
 }
}
load(2);ins.forEach(t=>t.value='-0,75');compute();assert.equal($('r0_0').textContent,'−0,375');
ins[0].value='';compute();assert.match($('status').textContent,/Заполните/);
const full=data[1];assert.equal(full.a[1],1);assert.equal(data[0].a[1],0);
assert.equal(Array.from(full.a).filter(Boolean).length,21243);
for(let n=1;n<=N;n++)assert.ok(Math.abs(full.a[n]*ln[n]-full.dy[n]-full.first[n]-full.higher[n])<1e-8)
for(const v of full.series)assert.ok(Math.abs(v.left-v.right)<1e-7);
assert.ok(Math.abs(data[0].series[0].left-data[0].series[0].right)>1);
for(which=0;which<=1;which++)for(let j of [0,16,64]){
 $('slider').value=String(j);graph();assert.ok(!$('graph').innerHTML.includes('NaN'))
}
`,ctx);
console.log('OK: 225 formulas, 6 scenarios, 3000 mixed tests, 100 list and 100 pair tests, 65536 coefficients and 65 scales.')
