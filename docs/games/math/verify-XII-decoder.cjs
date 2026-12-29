const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XII-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {addEventListener(){},append(){},replaceChildren(){}}}};
const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
$('odd').value='3';$('clock').value='4';update();
for(let i=0;i<5;i++){
 load(i);
 if(i<2)assert.match($('status').textContent,/Одна версия/);
 if(i===2)assert.match($('status').textContent,/Две/);
 if(i===4)assert.match($('vals').innerHTML,/x1<b>0</);
}
load(2);ins.forEach(t=>t.value='-3,5');compute();assert.match($('vals').innerHTML,/−1,75/);
ins[0].value='';compute();assert.match($('status').textContent,/55/);
for(let n=1;n<=4096;n++){
 const v=31-Math.clz32(n&-n),r=v>>2;
 assert.equal(jump(n,16)-jump(n,256),[0,-1,2,-1][r%4]*mu(n/(16**r))+0);
 assert.equal(conv(n),({16:-1,32:2,256:2,512:-4,4096:-1})[n]||0)
}
for(const i of V){
 const indices=sets[i].flatMap(row=>row.map(([k])=>k));assert.equal(new Set(indices).size,44);assert.equal(indices.length,44);
 for(const j of V)assert.ok(votes(M.map(e=>BigInt(+e.includes(j))),i).every(v=>v===(i===j?6n:0n)))
}
let count=0,tests=0;
const xx=V.map(i=>BigInt(i*i-17)),y=M.map(e=>sum(xx,e));
const used=new Uint16Array(55);
sets[0].forEach((row,i)=>row.forEach(([k])=>used[k]=1<<i));
const bits=Array.from({length:2048},(_,i)=>i.toString(2).split('1').length-1);
for(let a=0;a<55;a++)for(let b=a+1;b<55;b++)for(let c=b+1;c<55;c++)for(let d=c+1;d<55;d++)for(let e=d+1;e<55;e++){
 if(bits[used[a]|used[b]|used[c]|used[d]|used[e]]>5)throw Error('mask');
 if(count++%997===0){
 const z=y.slice();z[a]+=1n;z[b]-=7n;z[c]+=99n;z[d]-=5n;z[e]+=137n;
 const L=decode(z,M);assert.equal(L[0].bad.length,5);assert.ok(L[0].x.every((t,i)=>t===6n*xx[i]));tests++
 }
}
assert.equal(count,3478761)
`,ctx);
console.log('OK',vm.runInContext('[count,tests]',ctx))
