'use strict'
const $=id=>document.getElementById(id)
const initial=['0002200000','0200000200','0020030030','0004444440','0444006200','2400550002','0405500200','0344400020','0007402600','0000400000'].join('')
const tileNames=['Трава','Песок','Ель','Дом','Тропа','Вода','Цветы','Башня']
const grass=['#95d276','#ffda8f','#94d577','#addc7c','#ecbd78','#41b5cd','#b1de77','#a8d977']
const art=[
'<path d="M-6 -2l-4 -6 6 4 3 -8 1 9 9 -6 -6 8" fill="#539c59"/>',
'<g fill="#ce924d"><ellipse rx="3" ry="1.5"/><ellipse cx="9" cy="-4" rx="2" ry="1"/><circle cx="-7" cy="4" r="1.6"/></g>',
'<ellipse cx="2" rx="18" ry="7" fill="#43884f66"/><rect x="-4" y="-22" width="8" height="23" rx="2" fill="#895938"/><path fill="#156354" d="M-20 -14L0 -51 20 -14Q0 -2-20 -14"/><path fill="#228660" d="M-17 -25L0 -58 17 -25Q0 -15-17 -25"/><path fill="#55b560" d="M-13 -36L0 -62 13 -36Q0 -28-13 -36"/><path d="M0 -61L-13 -36 -6 -34Z" fill="#afe16e"/>',
'<path fill="#ffecc2" d="M-25 -26L-11 -49 3 -33V8L-25 -6Z"/><path fill="#dc964e" d="M3 8V-27L26 -39V-4Z"/><path fill="#e96043" d="M-12 -48L11 -59 30 -36 4 -23Z"/><path fill="#ac4938" d="M-30 -26L-12 -49 6 -24 3 -21 -12 -40 -26 -23Z"/><path fill="#226473" d="M-15 -1V-16Q-10 -20 -6 -12V3ZM11 -10V-20L19 -24V-14Z"/><circle cx="-11" cy="-27" r="4" fill="#4c938f"/><path d="M12 -51V-64L18 -61V-44Z" fill="#833d33"/>',
'<path d="M-18 0L-5 -6 4 -2 -7 4ZM1 3L10 -2 19 2 10 7Z" fill="#ffe2ac"/>',
'<path d="M-20 -1q6 -4 12 0t12 0t12 0M-2 6q6 -4 12 0" fill="none" stroke="#baf1ed" stroke-width="3" stroke-linecap="round"/>',
'<path d="M-10 1V-13M1 4V-18M12 0V-10" stroke="#29784f" stroke-width="3"/><circle cx="-10" cy="-14" r="6" fill="#fff7e8"/><circle cy="-20" r="6" fill="#f76842"/><circle cx="12" cy="-12" r="5" fill="#ffe050"/><circle cy="-20" r="2" fill="gold"/>',
'<path d="M-17 -5L-12 -45H12L17 -5Q0 6-17 -5" fill="#fff3ce"/><path d="M-15 -18L-14 -31Q0 -24 14 -31L15 -18Q0 -12 -15 -18" fill="#ef694d"/><path d="M0 -51V-80" stroke="#365565" stroke-width="3"/><path d="M1 -80L24 -73 1 -66" fill="#f95d43"/><path fill="#154960" d="M-17 -45L0 -65 17 -45Q0 -38-17 -45M-4 -2V-11Q0 -15 4 -11V-2"/>'
]
const diamond='<path d="M0 -18L34 0 0 18 -34 0Z"'
const icon=v=>'<svg viewBox="-37 -72 74 94" aria-hidden="true">'+diamond+' fill="'+grass[v]+'"/>'+art[v]+'</svg>'
const cloud='<path d="M0 0q0-14 17-15c-2-23 35-27 40-6q20-9 27 6 19 1 20 15Z" fill="#fffdf0"/>'
const sky='<g opacity=".86"><g transform="translate(55 96) scale(1.25)">'+cloud+'</g><g transform="translate(525 117) scale(.75)">'+cloud+'</g><g transform="translate(630 148)">'+cloud+'</g><circle cx="611" cy="69" r="34" fill="#fff2a2"/></g><path fill="#71bfad" d="M0 190L66 145 123 180 170 155 265 190M540 190L617 164 656 185 760 133V190"/><path stroke="#225574" stroke-width="3" stroke-linecap="round" fill="none" d="M195 103q8-5 15 4 4-10 14-9M229 82q6-4 12 4 4-9 12-7M503 79q6-4 12 4 4-9 12-7"/><g transform="translate(665 351)"><path d="M-27 0H28L16 10H-19Z" fill="#995042"/><path d="M-1 -48V-4H-25Z" fill="#fffce2"/><path d="M4 -39V-4H24Z" fill="#ffb14a"/></g>'
const waves=Array.from({length:60},(_,i)=>'<path d="M'+(i*167%760)+' '+(196+i*71%272)+'q6 -3 12 0t12 0" stroke="#e0ffff88" stroke-width="2" fill="none"/>').join('')
const pos=i=>[380+(i%10-Math.floor(i/10))*34,76+(i%10+Math.floor(i/10))*18]
const order=Array.from({length:100},(_,i)=>i).sort((a,b)=>pos(a)[1]-pos(b)[1])
let map=initial,choice=2,mouse=-1,found=false,guesses=[],mode='build',focusTile=44
function draw(){
 const cells=[],pieces=[]
 for(const i of order){
  const [x,y]=pos(i),v=Number(map[i]),at=' transform="translate('+x+' '+y+')"'
  if(i>=90||i%10===9)cells.push('<g'+at+'><path d="M-34 0L0 18 34 0V24L0 42 -34 24Z" fill="#ae7544"/><path d="M-34 0L0 18 34 0V8L0 26 -34 8Z" fill="#59995b"/><path d="M0 18L34 0V24L0 42Z" fill="#45264033"/></g>')
  cells.push('<g'+at+'>'+diamond+' class="cell" role="button" data-i="'+i+'" tabindex="'+(focusTile===i?0:-1)+'" aria-label="'+(Math.floor(i/10)+1)+', '+(i%10+1)+' · '+tileNames[v]+'" fill="'+(v===0&&i%3===0?'#a2db75':grass[v])+'"/></g>')
  const mark=guesses.includes(i)
  pieces.push('<g'+at+'>'+(mark?(i===mouse?'<text text-anchor="middle" font-size="40">🐭</text>':'<circle r="7" fill="#e85d3e" stroke="white" stroke-width="3"/>'):v||i%5===1?art[v]:'')+'</g>')
 }
 $('board').innerHTML=sky+waves+'<path d="M380 114L740 294 380 474 20 294Z" fill="#1489a85e"/>'+cells.join('')+'<g pointer-events="none">'+pieces.join('')+lines()+'</g>'
}
function palette(){
 $('palette').innerHTML=tileNames.map((n,v)=>'<button data-tool="'+v+'" aria-pressed="'+(v===choice)+'">'+icon(v)+n+'</button>').join('')
}
$('palette').onclick=e=>{let b=e.target.closest('button');if(!b)return;choice=Number(b.dataset.tool);palette();$('tip').textContent=tileNames[choice]+' · выбери клетку'}
$('board').onclick=e=>{let a=e.target.closest('[data-i]');if(a)turn(+a.dataset.i)}
$('board').onkeydown=e=>{
 let i=Number(e.target.dataset.i);if(!Number.isInteger(i))return
 if(['Enter',' '].includes(e.key)){e.preventDefault();turn(i);return}
 const j=i+({ArrowDown:10,ArrowUp:-10,ArrowLeft:-1,ArrowRight:1}[e.key]??100)
 if(j>=0&&j<100){e.preventDefault();focusTile=j;e.target.tabIndex=-1;const a=$('board').querySelector('[data-i="'+j+'"]');a.tabIndex=0;a.focus()}
}
