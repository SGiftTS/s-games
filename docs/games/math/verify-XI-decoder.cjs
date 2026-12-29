const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XI-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {addEventListener(){},append(){},replaceChildren(){}}}};
const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
for(let i=0;i<=4;i++){
 load(i);
 if(i<=2)assert.match($('status').textContent,/найдена/);
 if(i===3)assert.match($('diff').textContent,/версий 2/);
 if(i===4)assert.equal($('c00').textContent,'0');
}
ins.forEach(t=>t.value='-3,5');compute();assert.equal($('c00').textContent,'−1,75');
ins[0].value='';compute();assert.equal($('c00').textContent,'·');
for(let n=1;n<=65536;n++)for(let q of [16,256]){
 const t=signal(n,q);
 assert.equal(t[3]+signal(Math.floor(n/q),q)[3],MM[n]);
}
assert.equal(signal(65536,16)[3],34);
const xx=range.map(i=>BigInt(i*i-17)),y0=pairs.map(([i,j])=>xx[i]+xx[j]);
let cnt=0;
for(let a=0;a<45;a++)for(let b=a+1;b<45;b++)for(let c=b+1;c<45;c++)for(let d=c+1;d<45;d++){
 const y=y0.slice();y[a]+=1n;y[b]-=7n;y[c]+=99n;y[d]-=5n;
 const L=list5(y);assert.equal(L[0].diff.length,4);
 assert.ok(L[0].x.every((t,i)=>t===2n*xx[i]));
 if(cnt%199===0)assert.ok(estimate(y).every((t,i)=>t===2n*xx[i]));
 cnt++
}
assert.equal(cnt,148995)
`,ctx);
console.log("OK",vm.runInContext("cnt",ctx));
