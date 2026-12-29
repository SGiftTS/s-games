const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XIX-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {style:{},addEventListener(){},append(){},replaceChildren(){}}}};
const samples=JSON.parse(fs.readFileSync(require('node:path').join(__dirname,'checks-XIX.json'),'utf8')).laver.toy_det;
const ctx=vm.createContext({document:doc,assert,samples});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(forms.length,153);
for(let r of plans)assert.equal(new Set(r.flat()).size,68);
for(let i=0;i<=5;i++){
 load(i);let v=ins.map(t=>BigInt(t.value)),{x,L}=decode(v);
 if(i<=2)assert.equal(L[0].diff.length,i?8:0);
 if(i===3)assert.deepEqual(L.map(z=>z.diff.length),[8,9]);
 if(i===4){assert.equal(L.length,17);assert.ok(L.every(z=>z.diff.length===16))}
 if(i===5)assert.equal(x[0],0n)
}
let seed=270019;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let k=0;k<3000;k++){
 const x=V.map(()=>BigInt(rnd()%150-75)),y=forms.map(f=>sum(x,f)),q=new Set();
 while(q.size<8)q.add(rnd()%153);
 for(const j of q)y[j]+=BigInt(1+rnd()%90);
 assert.deepEqual(plans.map(r=>r.map(([a,b,c,d])=>2n*y[a]-y[b]-y[c]+y[d]).sort(cmp)[8]),x.map(t=>2n*t));
 if(k<100){
  while(q.size<16){let j=rnd()%153;if(!q.has(j)){q.add(j);y[j]-=37n}}
  assert.ok(decode(y).L.some(z=>z.x.every((a,i)=>a===2n*x[i])))
 }
}
load(2);ins.forEach(t=>t.value='-0,75');compute();assert.equal($('r0_0').textContent,'−0,375');
ins[0].value='';compute();assert.match($('status').textContent,/Заполните/);

assert.equal(samples,'-1/32');
for(let w=-90;w<=90;w++){
 $('slider').value=String(w);
 const [a,b,c,d]=paint();
 assert.ok(Math.abs(a*d-b*c-w/1600)<1e-12);
 assert.ok(Math.abs(a-b-c+d-w/1600)<1e-12);
 assert.ok(Math.min(a,b,c,d)>0);
 assert.ok(!$('graph').innerHTML.includes('NaN'));
}
`,ctx);
console.log('OK: 6 demos, 3000 eight-error trials, 100 list16 trials, 181 weights');
