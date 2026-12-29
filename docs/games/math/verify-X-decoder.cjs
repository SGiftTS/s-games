const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-X-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={};
const doc={getElementById(k){return cells[k]??=(this.createElement())},querySelectorAll(){return []},createElement(){return {addEventListener(){},append(){},replaceChildren(){}}}};
const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
for(let i=0;i<4;i++){vm.runInContext('load('+i+')',ctx);console.log(i,cells.vals.innerHTML.slice(0,26),cells.status.textContent,cells.diff.textContent.slice(0,70))}
vm.runInContext("load(2);ins.forEach(t=>t.value='-3,5');compute()",ctx);
assert.match(cells.vals.innerHTML,/−1,75/);
vm.runInContext("ins[1].value='';compute()",ctx);assert.match(cells.status.textContent,/36/);
for(let i of [0,3,4,8]){cells.clock.value=i;vm.runInContext('update()',ctx);console.log(i,cells.total.textContent,cells.cards.innerHTML.slice(0,85))}
vm.runInContext(`
const xx=V.map(i=>BigInt(i*i-17)),yy=M.map(e=>sum(xx,e));
let count=0;
for(let i=0;i<36;i++)for(let j=i+1;j<36;j++)for(let k=j+1;k<36;k++)for(let l=k+1;l<36;l++){
 const w=yy.slice();w[i]+=1n;w[j]-=7n;w[k]+=99n;w[l]-=5n;
 const o=decode(w,M);assert.equal(o.length,1);assert.ok(o[0].x.every((z,t)=>z===xx[t]*2n));count++;
}
`,ctx);console.log(vm.runInContext('count',ctx))
