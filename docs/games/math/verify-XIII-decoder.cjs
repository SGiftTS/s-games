const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XIII-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {addEventListener(){},append(){},replaceChildren(){}}}};
const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(pairs.length,66);
assert.equal(new Set(range.flatMap(i=>range.map(j=>id(i,j)))).size,144);
for(const p of plans)assert.equal(new Set(p.flat()).size,44);
for(let n=0;n<6;n++){
 load(n);const L=list9(ins.map(t=>BigInt(t.value)));
 if(n<=2){
  assert.match($('status').textContent,/найдена/);
  assert.equal(L[0].diff.length,n?5:0)
 }
 if(n===3)assert.deepEqual(L.map(t=>t.diff.length),[5,6]);
 if(n===4)assert.equal($('c0_0').textContent,'0');
 if(n===5)assert.equal(L.length,5)
}
let seed=20261226;
const next=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let r=0;r<4000;r++){
 const x=range.map(i=>BigInt(next()%999-500)),v=pairs.map(([i,j])=>x[i]+x[j]);
 for(let q=0;q<5;q++)v[next()%66]+=BigInt(1+next()%99);
 assert.deepEqual(estimate(v),x.map(t=>2n*t));
 if(r<40){
  for(let q=0;q<4;q++)v[next()%66]-=100n;
  assert.ok(list9(v).some(t=>t.x.every((a,i)=>a===2n*x[i])))
 }
}
for(let z=1;z<=1001;z+=2)assert.ok(new Set(rows(z,1).map(t=>t[4]).filter(Boolean)).size<=1);
for(let [z,a,b] of [[15,4,0],[35,4,4],[45,-2,0],[385,-8,-8],[1225,1,0]]){
 let d=rows(z,2),sum=k=>d.reduce((s,v)=>s+v[k],0);
 assert.equal(sum(4),a);assert.equal(sum(5),2*a);assert.equal(sum(6),b)
}
ins.forEach(t=>t.value='-0,75');compute();assert.equal($('c0_0').textContent,'−0,375');
ins[0].value='';compute();assert.match($('status').textContent,/Заполните/);
$('num').value='2';show();assert.match($('sums').textContent,/нечётное/);
`,ctx);
console.log("OK: six scenarios, 4000 decoder trials, 40 list trials, odd products, decimals and invalid inputs.");
