const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XXI-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {style:{},addEventListener(){},append(){},replaceChildren(){}}}};

const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(forms.length,190);
for(let r of plans)assert.equal(new Set(r.flat()).size,76);
for(let i=0;i<=5;i++){
 load(i);let v=ins.map(t=>BigInt(t.value)),{x,L}=decode(v);
 if(i<=2)assert.equal(L[0].diff.length,i?9:0);
 if(i===3)assert.deepEqual(L.map(z=>z.diff.length),[9,10]);
 if(i===4){assert.equal(L.length,19);assert.ok(L.every(z=>z.diff.length===18))}
 if(i===5)assert.equal(x[0],0n)
}
let seed=270021;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let k=0;k<3000;k++){
 const x=V.map(()=>BigInt(rnd()%150-75)),y=forms.map(f=>sum(x,f)),q=new Set();
 while(q.size<9)q.add(rnd()%190);
 for(const j of q)y[j]+=BigInt(1+rnd()%90);
 assert.deepEqual(plans.map(r=>r.map(([a,b,c,d])=>2n*y[a]-y[b]-y[c]+y[d]).sort(cmp)[9]),x.map(t=>2n*t));
 if(k<100){
  while(q.size<18){let j=rnd()%190;if(!q.has(j)){q.add(j);y[j]-=37n}}
  assert.ok(decode(y).L.some(z=>z.x.every((a,i)=>a===2n*x[i])))
 }
}
load(2);ins.forEach(t=>t.value='-0,75');compute();assert.equal($('r0_0').textContent,'−0,375');
ins[0].value='';compute();assert.match($('status').textContent,/Заполните/);


for(let i=0;i<=10;i++){
 $('slider').value=String(i);
 for(focusIndex=0;focusIndex<4;focusIndex++){
  const {M,ev}=paint();
  assert.ok(!$('graph').innerHTML.includes('NaN'));
  assert.ok(Math.abs(ev.reduce((s,a,i)=>s+a-M[i][i],0))<1e-11);
  assert.ok(Math.abs(M.flat().reduce((s,a)=>s+a*a,0)-ev.reduce((s,a)=>s+a*a,0))<1e-11);
  if(i===10)assert.ok(ev.every(x=>x< -1e-10))
 }
}
assert.ok(data(16).ev.some(x=>x>0));
`,ctx);
console.log('OK: 6 demos, 3000 nine-error trials, 100 list18 trials, 44 chart settings');
