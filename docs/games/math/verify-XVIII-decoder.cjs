const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XVIII-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {addEventListener(){},append(){},replaceChildren(){}}}};
const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(forms.length,136);assert.equal(new Set(keys).size,136);
for(let i of V){
 const c=F.map(()=>0);assert.equal(plans[i].length,17);
 for(const row of plans[i]){
  for(const [q] of row){assert.ok(q>=0);c[q]++}
  for(let k of V)assert.equal(row.reduce((s,[q,a])=>s+(F[q].includes(k)?a:0n),0n),k===i?3n:0n)
 }
 assert.equal(Math.max(...c),1);assert.equal(c.reduce((a,b)=>a+b),76)
}
for(let i=0;i<=5;i++){
 load(i);let v=ins.map(t=>BigInt(t.value)),L=(i===2?pairOnly(v):mixed(v)).L;
 if(i<2)assert.equal(L[0].diff.length,8*i);
 if(i===2)assert.deepEqual(L.map(z=>z.diff.length),[8,8]);
 if(i===3)assert.deepEqual(L.map(z=>z.diff.length),[8,9]);
 if(i===4)assert.deepEqual(L.map(z=>z.diff.length),[14,15,15,15,15,15,15,15]);
 if(i===5)assert.equal($('r0_0').textContent,'0')
}
let seed=260018;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let k=0;k<3000;k++){
 let x=V.map(()=>BigInt(rnd()%150-75)),y=encode(x,F),q=new Set();
 while(q.size<8)q.add(rnd()%136);
 for(const j of q)y[j]+=BigInt(1+rnd()%90);
 assert.deepEqual(votes(y).map(v=>v[8]),x.map(t=>3n*t));
 if(k<100){
  const p=encode(x,P);for(const j of q)p[j]+=20n;
  assert.ok(pairOnly(p).L.some(z=>z.x.every((a,i)=>a===2n*x[i])));
  while(q.size<15){let j=rnd()%136;if(!q.has(j)){q.add(j);y[j]-=37n}}
  assert.ok(mixed(y).L.some(z=>z.x.every((a,i)=>a===3n*x[i])))
 }
}
load(2);ins.forEach(t=>t.value='-0,75');compute();assert.equal($('r0_0').textContent,'−0,375');
ins[0].value='';compute();assert.match($('status').textContent,/Заполните/);

for(let i=0;i<=200;i++){
 $('slider').value=String(i);paint();
 assert.ok(!$('graph').innerHTML.includes('NaN'));
 if(i>=100)for(let k=0;k<=500;k++)assert.ok(toy(k/5,i/100)>=.9-1e-12);
}
assert.ok(toy(41*Math.PI/10,0)<0);
assert.ok(toy(41*Math.PI/10,1)>0);
assert.equal(F.length,136);assert.ok(F.every(f=>f.every(i=>i>=0&&i<17)));
`,ctx);
console.log('6 demos, 4913 identities, 3000 eight-error trials, 100 list and pure-pair trials, 201 slider positions OK');
