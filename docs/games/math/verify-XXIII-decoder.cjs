const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XXIII-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {style:{},addEventListener(){},append(){},replaceChildren(){}}}};

const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(forms.length,231);
for(let r of plans)assert.equal(new Set(r.flat()).size,84);
for(let i=0;i<=5;i++){
 load(i);let v=ins.map(t=>BigInt(t.value)),{x,L}=decode(v);
 if(i<=2)assert.equal(L[0].diff.length,i?10:0);
 if(i===3)assert.deepEqual(L.map(z=>z.diff.length),[10,11]);
 if(i===4){assert.equal(L.length,21);assert.ok(L.every(z=>z.diff.length===20))}
 if(i===5)assert.equal(x[0],0n)
}
let seed=270023;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let k=0;k<3000;k++){
 const x=V.map(()=>BigInt(rnd()%150-75)),y=forms.map(f=>sum(x,f)),q=new Set();
 while(q.size<10)q.add(rnd()%231);
 for(const j of q)y[j]+=BigInt(1+rnd()%90);
 assert.deepEqual(plans.map(r=>r.map(([a,b,c,d])=>2n*y[a]-y[b]-y[c]+y[d]).sort(cmp)[10]),x.map(t=>2n*t));
 if(k<100){
  while(q.size<20){let j=rnd()%231;if(!q.has(j)){q.add(j);y[j]-=37n}}
  assert.ok(decode(y).L.some(z=>z.x.every((a,i)=>a===2n*x[i])))
 }
}
load(2);ins.forEach(t=>t.value='-0,75');compute();assert.equal($('r0_0').textContent,'−0,375');
ins[0].value='';compute();assert.match($('status').textContent,/Заполните/);



for(let k=2;k<=6;k++){
 $('slider').value=String(k);let last=0;
 for(let j=0;j<=27;j++){
  $('timer').value=String(j);let {count,N,length}=paint();
  assert.ok(count>=last);last=count;
  assert.ok(!$('graph').innerHTML.includes('NaN'));
  if(j===27){assert.equal(count,N/2);assert.equal(length,16384)}
 }
}
`,ctx);
console.log('OK: 6 demos, 3000 ten-error trials, 100 list20 trials, 140 threshold settings');
