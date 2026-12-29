const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XV-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {addEventListener(){},append(){},replaceChildren(){}}}};
const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(forms.length,91);
for(let r of plans)assert.equal(new Set(r.flat()).size,52);
for(let i=0;i<=5;i++){
 load(i);let v=ins.map(t=>BigInt(t.value)),{x,L}=decode(v);
 if(i<=2)assert.equal(L[0].diff.length,i?6:0);
 if(i===3)assert.deepEqual(L.map(z=>z.diff.length),[6,7]);
 if(i===4){assert.equal(L.length,13);assert.ok(L.every(z=>z.diff.length===12))}
 if(i===5)assert.equal(x[0],0n)
}
let seed=270015;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let k=0;k<3000;k++){
 const x=V.map(()=>BigInt(rnd()%150-75)),y=forms.map(f=>sum(x,f)),q=new Set();
 while(q.size<6)q.add(rnd()%91);
 for(const j of q)y[j]+=BigInt(1+rnd()%90);
 assert.deepEqual(plans.map(r=>r.map(([a,b,c,d])=>2n*y[a]-y[b]-y[c]+y[d]).sort(cmp)[6]),x.map(t=>2n*t));
 if(k<100){
  while(q.size<12){let j=rnd()%91;if(!q.has(j)){q.add(j);y[j]-=37n}}
  assert.ok(decode(y).L.some(z=>z.x.every((a,i)=>a===2n*x[i])))
 }
}
load(2);ins.forEach(t=>t.value='-0,75');compute();assert.equal($('r0_0').textContent,'−0,375');
ins[0].value='';compute();assert.match($('status').textContent,/Заполните/);
assert.equal(terms.length,1324);assert.ok(flips.size>0);for(const z of flips)assert.ok(coeff(z)<0);
for(const [X,A,B] of series){
 assert.ok(Math.abs(A.p+A.n-B.p-B.n)<1e-7);
 assert.ok(Math.abs(A.b)<=1&&Math.abs(B.b)<=1)
}
for(const v of [0,64,128])for(side=0;side<=4;side++){
 $('slider').value=String(v);graph();assert.ok(!$('graph').innerHTML.includes('NaN'));
 if(side===4)assert.match($('mass').innerHTML,/не определён/)
}
`,ctx);
const prev=JSON.parse(fs.readFileSync(require('node:path').join(__dirname,'checks-XIV.json'),'utf8')).laver;
for(const [x,p,n] of prev.truncated){
 const a=vm.runInContext('masses('+x+',false)',ctx);assert.ok(Math.abs(a.p-p)+Math.abs(a.n-n)<1e-8)
}
console.log('OK: 6 cases, 3000 recovery sets, 100 list sets, decimal validation, 129 scales, 5 dual views, XIV cross-check.');
