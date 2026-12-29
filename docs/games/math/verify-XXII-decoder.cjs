const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const code=fs.readFileSync(require('node:path').join(__dirname,'S42-XXII-decoder.html'),'utf8').split('<script>')[1].split('</script>')[0];
const cells={},doc={querySelectorAll(){return []},getElementById(k){return cells[k]??={value:'4',addEventListener(){}}}};
const ctx=vm.createContext({document:doc,assert});
vm.runInContext(code,ctx);
vm.runInContext(`
assert.equal(F.length,147);assert.equal(new Set(F.map(key)).size,147);
for(let n=0;n<6;n++){
 load(n);let a=decode(raw.map(s=>6n*BigInt(s)),pure);
 assert.equal(a.length,n===5?2:1);
 assert.equal(a[0].diff.length,n===0?0:10);
 if(n===4)assert.equal(a[0].x[0],6n);
 if(n===3)assert.equal(a[0].x[0],0n)
}
let seed=571;
function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}
let paths={};
for(let j=0;j<1800;j++){
 let x=V.map(()=>BigInt(rnd()%300-150)*6n),y=encode(x,F),mask=new Set();
 if(j%4===0){while(mask.size<6)mask.add(rnd()%35);for(let k=0;k<4;k++)mask.add(105+k)}
 else if(j%4===1){while(mask.size<5)mask.add(rnd()%35);while(mask.size<10)mask.add(35+rnd()%35)}
 else while(mask.size<10)mask.add(rnd()%(j%4===2?35:147));
 for(let k of mask)y[k]+=6n*(j%4===0?1n:BigInt(1+rnd()%99));
 let got=decode(y,false)[0];assert.deepEqual(got.x,x);
 paths[got.how]=(paths[got.how]||0)+1;
 if(j<60){let py=encode(x,P);for(let k of mask)py[k]-=42n;
 assert.ok(decode(py,true).some(o=>o.x.every((a,i)=>a===x[i])))}
}
assert.ok(Object.keys(paths).length>=3);
for(let j=0;j<=21;j++){$('limit').value=String(j);paint();assert.ok(!$('spectrum').innerHTML.includes('NaN'))}
assert.equal(fmt(-15n,1),'−0,25');assert.equal(fmt(2n,0),'1/3');
load(0);raw[0]='';render();assert.match($('verdict').textContent,/Заполните/);
`,ctx);
console.log('OK: six demos, 1800 triple and 60 pair cases, 22 threshold positions, fractions and empty inputs');
