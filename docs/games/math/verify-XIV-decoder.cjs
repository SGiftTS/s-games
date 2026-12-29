const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XIV-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {addEventListener(){},append(){},replaceChildren(){}}}};
const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(new Set(keys).size,78);
for(let i of V){
 const c=F.map(()=>0);
 for(const row of plans[i]){
  for(const [q] of row){assert.ok(q>=0);c[q]++}
  for(let k of V)assert.equal(row.reduce((s,[q,a])=>s+(F[q].includes(k)?a:0n),0n),k===i?3n:0n)
 }
 assert.equal(Math.max(...c),2);
}
for(let i=0;i<=5;i++){
 load(i);let v=ins.map(t=>BigInt(t.value)),L=(i===2?pairOnly(v):mixed(v)).L;
 if(i<2)assert.equal(L[0].diff.length,6*i);
 if(i===2)assert.deepEqual(L.map(z=>z.diff.length),[6,6]);
 if(i===3)assert.deepEqual(L.map(z=>z.diff.length),[6,7]);
 if(i===4)assert.deepEqual(L.map(z=>z.diff.length),[8,9,9]);
 if(i===5)assert.equal($('r0_0').textContent,'0')
}
let seed=260014;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let k=0;k<2500;k++){
 let x=V.map(()=>BigInt(rnd()%150-75)),y=encode(x,F),q=new Set();
 while(q.size<6)q.add(rnd()%78);
 for(const j of q)y[j]+=BigInt(1+rnd()%90);
 assert.deepEqual(votes(y).map(v=>v[12]),x.map(t=>3n*t));
 if(k<100){
  for(let j=0;j<3;j++)y[rnd()%78]-=37n;
  assert.ok(mixed(y).L.some(z=>z.x.every((a,i)=>a===3n*x[i])));
  const p=encode(x,P);for(const j of q)p[j]+=20n;
  assert.ok(pairOnly(p).L.some(z=>z.x.every((a,i)=>a===2n*x[i])))
 }
}
load(2);ins.forEach(t=>t.value='-0,75');compute();assert.equal($('r0_0').textContent,'−0,375');
ins[0].value='';compute();assert.match($('status').textContent,/Заполните/);
assert.equal(coeff(35),4);assert.equal(coeff(385),-8);assert.equal(coeff(25),0);
for(const [X,A,B] of series)for(const v of [A,B])assert.ok(v.p>0&&v.n>0&&Math.abs(v.b)<=1);
for(const v of [0,64,128]){$('slider').value=String(v);graph();assert.ok(!$('graph').innerHTML.includes('NaN'))}
`,ctx);
const data=JSON.parse(fs.readFileSync(require('node:path').join(__dirname,'checks-XIV.json'),'utf8')).laver;
assert.equal(vm.runInContext('terms.length',ctx),data.coefficients);
for(const [x,p,n] of data.truncated){
 const a=vm.runInContext('bal('+x+',65536)',ctx);assert.ok(Math.abs(a.p-p)+Math.abs(a.n-n)<1e-8)
}
console.log('OK: basis and loads, six examples, 2500 mixed tests, 100 list and 100 pair tests, decimals, 129 scales, Python cross-check.');
