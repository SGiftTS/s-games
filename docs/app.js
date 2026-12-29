'use strict'
const read=k=>{try{return localStorage.getItem('isle.'+k)}catch{return null}}
const remember=(k,v)=>{try{if(v==null)localStorage.removeItem('isle.'+k);else localStorage.setItem('isle.'+k,v);return true}catch{return false}}
const valid=m=>typeof m==='string'&&/^[0-7]{100}$/.test(m)
const rand=()=>Array.from(crypto.getRandomValues(new Uint8Array(20)),x=>x.toString(16).padStart(2,'0')).join('')
const tag=()=>location.hash.slice(1)
const player=rand()
let homeMap=valid(read('map'))?read('map'):initial,undo=[],room='',slot=-1,revision=-1,busy=false,lastAsk=0,online=[],network=false
let key=read('key'),avatar=Number(read('avatar'))||0,axes=[0,0,0,0],pending=null
const badges=['Кит','Лис','Сова','Кот','Бобр','Заяц','Ёж','Енот']
const notice=s=>$('notice').textContent=s
const msg=s=>$('msg').textContent=s
function modal(html){
 $('content').innerHTML=html;msg('');if(!$('box').open)$('box').showModal()
}
function closeBox(){$('box').close()}
$('close').onclick=closeBox
const button=(id,text,cls='')=>'<button id="'+id+'" class="'+cls+'">'+text+'</button>'
const on=(id,f)=>$(id).onclick=async()=>{const b=$(id);if(b.disabled)return;b.disabled=true;try{await f()}catch(e){if($('box').open)msg(e.message);else notice(e.message)}finally{b.disabled=false}}
function clip(title,value,note=''){
 modal('<h2>'+title+'</h2><p>'+note+'</p><input id="copyText" readonly aria-label="Ссылка или код">'+button('copy','Скопировать','primary'))
 $('copyText').value=value
 on('copy',async()=>{try{await navigator.clipboard.writeText(value);msg('Скопировано')}catch{$('copyText').select();msg('Скопируй выделенный текст')}})
}
const url=fragment=>location.href.split('#')[0]+'#'+fragment
const errors={closed:'Комната закрыта. Твой остров на месте.',key:'Проверь код и адрес площадки.',retry:'Связь прервалась. Попробуй ещё раз.',full:'Все шесть мест заняты.',join:'Пора войти заново по приглашению.'}
async function api(op,extra={}){
 let a
 try{
  const r=await fetch('./api/board',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({op,room,player,...extra}),signal:AbortSignal.timeout(8000)})
  a=await r.json()
 }catch{throw Error('Сервер недоступен. Можно играть на устройстве и передавать копии.')}
 if(a.error)throw Object.assign(Error(errors[a.error]||'Ход не принят.'),{code:a.error})
 network=true;return a
}
function profileLabel(){$('profile').textContent=key?badges[avatar]+' · профиль':'Мой профиль'}
function profile(){
 if(!key){
 modal('<h2>Мой профиль</h2><p>Гость может играть бесплатно. Для входа с другого устройства выбери зверя. Сервер сохранит только его номер и рисунок острова. Код входа держи у себя.</p><div id="badges">'+badges.map((n,i)=>'<button data-n="'+i+'" aria-pressed="'+(avatar===i)+'">'+n+'</button>').join('')+'</div>'+button('register','Зарегистрироваться','primary')+'<p>Уже есть профиль на этой площадке?</p><input id="loginCode" maxlength="40" type="password" placeholder="Личный код" autocomplete="off" aria-label="Код входа">'+button('login','Войти'))
 $('badges').onclick=e=>{if(!e.target.dataset.n)return;avatar=+e.target.dataset.n;for(const b of $('badges').children)b.setAttribute('aria-pressed',b===e.target)}
 on('register',async()=>{
  key=(await api('register',{map:homeMap,icon:avatar})).key
  remember('key',key);remember('avatar',avatar);profileLabel()
  clip('Твой личный код',key,'Сохрани его в безопасном месте. По этому коду можно менять и удалить твой остров. Не отправляй его друзьям.')
 })
 on('login',async()=>{
  const k=$('loginCode').value.trim(),a=await api('load',{key:k})
  key=k;avatar=a.icon;remember('key',k);remember('avatar',avatar);profileLabel();profile();msg('Вход выполнен. Нажми «Загрузить», чтобы открыть сохранённый остров.')
 })
 }else{
 modal('<h2>'+badges[avatar]+'</h2><p>Профиль на этой площадке. Сохраняется только личный остров. Из общей комнаты сначала возьми копию.</p>'+button('save','Сохранить','primary')+button('load','Загрузить')+button('secret','Показать код')+button('logout','Выйти из профиля')+button('erase','Удалить профиль'))
 on('save',async()=>{await api('save',{key,map:homeMap});msg('Личный остров сохранён')})
 on('load',async()=>{if(room)return msg('Сначала выйди из комнаты.');const a=await api('load',{key});localEdit(a.map);closeBox();notice('Остров загружен. Можно отменить.')})
 on('secret',()=>clip('Код входа',key,'Не делись им. Для друзей есть отдельная ссылка на комнату.'))
 const logout=()=>{key=null;remember('key',null);remember('avatar',null);profileLabel();closeBox();notice('Профиль отключён. Рисунок остался на устройстве.')}
 on('logout',logout)
 on('erase',()=>{modal('<h2>Удалить профиль?</h2><p>На сервере исчезнут остров и код входа. Рисунок на устройстве останется.</p>'+button('remove','Удалить навсегда'));on('remove',async()=>{await api('remove',{key});logout()})})
 }
}
$('profile').onclick=profile
on('store',async()=>{if(!key)return profile();await api('save',{key,map:homeMap});notice('Остров сохранён в профиле')})
function snapshot(){clip('Копия острова',location.protocol==='file:'?map:url('map='+map),'Только клетки. Комната и код входа не передаются.'+(location.protocol==='file:'?' Открой копию игры и вставь эти цифры через «Зеркала».':''))}
$('snapshot').onclick=snapshot
const axisNames=['Поперёк острова','Вдоль острова','Слева направо','Сверху вниз']
function reflect(i,n){const x=i%10,y=Math.floor(i/10);return [y*10+9-x,(9-y)*10+x,x*10+y,(9-x)*10+9-y][n]}
function reflections(i,secret){
 const cells=new Set([i])
 for(const j of cells)axes.forEach((a,n)=>{if(a===1||secret&&a===2)cells.add(reflect(j,n))})
 return [...cells]
}
function lines(){
 if(mode!=='build')return ''
 return axes.map((a,i)=>!a?'':'<path d="'+['M550 148L210 328','M210 148L550 328','M380 58V418','M40 238H720'][i]+'" stroke="'+(a===2?'#493a69':'white')+'" stroke-width="4" stroke-dasharray="'+(a===2?'8 6':'18 4')+'"/>').join('')
}
function axisLabel(){
 $('mirror').textContent=pending?'Раскрыть тайну':axes.includes(2)?'Тайна · зеркало закрыто':axes.some(Boolean)?'Зеркала · '+axes.filter(Boolean).length:'Расставить зеркала'
}
function mirrorSetup(){
 if(pending)return reveal()
 modal('<h2>Игра в зеркала</h2><p>Поставь зеркало и сделай ход. Узор отразится. Нажми на зеркало ещё раз, чтобы закрыть его. Угадай, где появится скрытый ответ.</p><div id="axes"></div>'+button('done','К острову','primary')+button('clear','Убрать все'))
 function show(){$('axes').innerHTML=axes.map((a,i)=>'<button data-axis="'+i+'" aria-pressed="'+!!a+'" data-closed="'+(a===2)+'">'+['╱','╲','│','─'][i]+'　'+axisNames[i]+' · '+['нет','открыто','закрыто'][a]+'</button>').join('');axisLabel();draw()}
 $('axes').onclick=e=>{let n=e.target.dataset.axis;if(n==null)return;axes[n]=(axes[n]+1)%3;show()}
 $('clear').onclick=()=>{axes.fill(0);show()};$('done').onclick=closeBox;show()
}
$('mirror').onclick=mirrorSetup
function refresh(){
 draw();axisLabel();$('undo').disabled=!undo.length;$('undo').hidden=$('reset').hidden=!!room||mode==='cat'
 $('local').hidden=!!room;$('shared').hidden=!room
 $('title').textContent=room?'Общий остров':'Мой остров'
 $('state').textContent=room?('Вместе · '+online.length+(room==='pair'?' из 2':' из 6')):'На этом устройстве'
 $('invite').textContent=room?'Тебе хорошо?':'Играть вместе'
 $('leave').textContent=slot===0?'Закрыть комнату':'Выйти'
}
function keep(v){homeMap=v;remember('map',v)}
function localEdit(v){
 if(!valid(v)||room)return
 undo.push(map);if(undo.length>60)undo.shift();map=v;keep(map);refresh()
}
$('undo').onclick=()=>{if(!room&&undo.length){map=undo.pop();pending=null;keep(map);refresh();$('tip').textContent='Ход отменён'}}
$('reset').onclick=()=>{pending=null;localEdit(initial);$('tip').textContent='Начальный остров. Можно отменить.'}
function setMode(m){
 mode=m;pending=null;guesses=[];found=false;mouse=-1
 $('cat').setAttribute('aria-pressed',m==='cat');$('build').setAttribute('aria-pressed',m==='build')
 $('rules').hidden=m!=='cat';$('palette').hidden=$('mirror').hidden=m==='cat'
 $('tip').textContent=m==='build'?'Выбери клетку на острове':'Спрячь мышку или выбери случайное место'
 $('clue').textContent='Коснись любой клетки, пока второй игрок не видит. Затем передай экран. Можно искать и одному.'
 $('again').textContent='Спрятать случайно';refresh()
}
$('cat').onclick=()=>setMode('cat');$('build').onclick=()=>setMode('build')
function hideMouse(i){mouse=i;guesses=[];found=false;$('tip').textContent='Мышка спрятана. Теперь ищи!';$('clue').textContent='Коснись клетки. Чем меньше расстояние до мышки, тем теплее. Это игра на одном экране.';$('again').textContent='Спрятать заново';draw()}
$('again').onclick=()=>mouse===-1?hideMouse(Math.floor(Math.random()*100)):setMode('cat')
async function edit(cells,v){
 if(room==='pair')return pairMove(cells,v)
 if(!room){
  const a=map.split('');cells.forEach(i=>a[i]=v);localEdit(a.join(''));return true
 }
 if(busy)return false
 busy=true;const target=room
 try{const a=await api('tile',{cells,v});if(room!==target)return false;apply(a);return true}
 catch(e){notice(e.message);return false}finally{busy=false}
}
async function reveal(){
 if(!pending||busy)return
 const p=pending
 if(await edit(p.cells,p.v)){pending=null;axisLabel();$('tip').textContent='Вот что было за зеркалом'}
}
async function turn(i){
 focusTile=i
 if(mode==='cat'){
  if(mouse<0)return hideMouse(i)
  if(found||guesses.includes(i))return
  const dist=Math.abs(i%10-mouse%10)+Math.abs(Math.floor(i/10)-Math.floor(mouse/10))
  guesses.push(i);found=i===mouse
  $('tip').textContent=found?'Нашли! Ходов: '+guesses.length:(dist<3?'Горячо':dist<6?'Тепло':'Холодно')+' · до мышки '+dist+' шаг.'
  draw();return
 }
 if(pending)return reveal()
 const visible=reflections(i,false),all=reflections(i,true),v=choice
 if(!await edit(visible,v))return
 const rest=all.filter(j=>!visible.includes(j))
 pending=rest.length?{cells:rest,v}:null;axisLabel()
 $('tip').textContent=pending?'Угадай отражение. Нажми «Раскрыть тайну»':tileNames[v]+(visible.length>1?' · клеток '+visible.length:'')
}
function apply(a){
 if(a.rev<revision)return
 const changed=map!==a.map||online.length!==a.online.length||slot!==a.slot
 revision=a.rev;map=a.map;online=a.online;slot=a.slot
 if(changed)refresh()
}
function inviteLink(){clip('Вход по приглашению',url('room='+room),'Только для знакомых. Любой со ссылкой может менять общий остров. Не публикуй её. Комната открыта не дольше двух часов.')}
async function join(r){
 const a=await api('join',{room:r})
 room=r;revision=-1;lastAsk=Date.now();apply(a);setMode('build');closeBox();notice('Каждый может уйти. Личный остров хранится отдельно.')
}
function abandon(){
 if(room==='pair')return stopPair()
 const old=room
 if(!old)return
 room='';slot=-1;online=[];map=homeMap;revision=-1;setMode('build');closeBox()
 notice('Ты на своём острове.')
 api('leave',{room:old}).catch(()=>notice('Ты вышел. Нет связи для подтверждения на сервере.'))
}
function checkIn(){
 lastAsk=Date.now()
 modal('<h2>Тебе хорошо?</h2><p>Можно остановиться в любой момент. Ответ останется у тебя. '+(slot===0?'При выходе комната закроется для всех.':'')+'</p>'+button('yes','Да, продолжим','primary')+button('no','Нет, выйти','safe')+button('linkRoom','Ссылка для друзей'))
 $('yes').onclick=closeBox;$('no').onclick=abandon;$('linkRoom').hidden=room==='pair';$('linkRoom').onclick=inviteLink
}
$('invite').onclick=()=>{
 if(room)return checkIn()
 modal('<h2>Играть вместе</h2><p>Начнём с копии твоего острова. До шести игроков строят по сети. Кто получит ссылку, сможет менять клетки. Зови только тех, кого знаешь.</p><p>Комната закроется через два часа или когда ты нажмёшь «Закрыть комнату».</p>'+button('create','Создать комнату','primary')+button('give','Передать рисунок')+button('pass','Играть на одном экране'))
 on('create',async()=>{let r=await api('create',{map});await join(r.room);inviteLink()})
 $('give').onclick=snapshot;$('pass').onclick=()=>{closeBox();setMode('cat')}
}
$('take').onclick=()=>{undo.push(homeMap);keep(map);notice('Копия на твоём устройстве. После выхода её можно отменить.')}
$('leave').onclick=abandon
setInterval(async()=>{
 if(!room||busy||document.hidden)return
 if(room==='pair'){if(!$('box').open&&Date.now()-lastAsk>=300000)checkIn();return}
 const r=room
 try{
 const a=await api('sync')
 if(r!==room)return
 apply(a)
 if(!$('box').open&&Date.now()-lastAsk>=300000)checkIn()
 }catch(e){
 if(r!==room)return
 if(['closed','join'].includes(e.code))abandon()
 notice(e.message)
 }
},2200)
const colors=['#fee5b7','#d7e9d1','#cdebee','#f5d7c3','#e4def5']
const catalog=[['Остров','#','Строить','Бесплатная песочница'],['Игра в зеркала','#mirrors','Строить','Расставь отражения'],['Тайна зеркала','#veil','Строить','Закрой одно зеркало'],['Кошки-мышки','#cat','Строить','Спрячь мышку'],...games]
let filter='Все'
function list(){
 const q=$('query').value.trim().toLowerCase().replaceAll('ё','е')
 $('filters').innerHTML=[...new Set(['Все',...catalog.map(g=>g[2])])].map(v=>'<button aria-pressed="'+(v===filter)+'">'+v+'</button>').join('')
 $('list').innerHTML=catalog.map(([n,path,cat,desc],i)=>(filter==='Все'||cat===filter)&&[n,cat,desc].join(' ').toLowerCase().replaceAll('ё','е').includes(q)?'<a style="--bg:'+colors[(i*3)%5]+'" href="'+(path.startsWith('#')?path:'#game='+path)+'">'+icon([3,7,2,6,5,4,1][i%7])+'<span>'+n+'<small>'+(desc||cat)+'</small></span></a>':'').join('')||'Попробуй другое название или выбери «Все».'
}
$('filters').onclick=e=>{if(e.target.tagName==='BUTTON'){filter=e.target.textContent;list()}}
$('query').oninput=list
$('back').onclick=()=>location.hash='games'
$('shareGame').onclick=()=>clip('Ссылка на игру',location.href,'В ссылке только игра, без профиля и комнаты.')
$('info').onclick=()=>{
 modal('<h2>Своя площадка</h2><p>Распакуй копию и открой index.html. Размещай её на своём сайте. Можно играть вдвоём по общей сети и передавать рисунки. Для комнат на шестерых нужен отдельный сервер S.</p><p>Профиль по желанию. На GitHub Pages профили остаются в браузере. В паре передаются игровые клетки и данные соединения. Хостинг обрабатывает технические данные соединения. Микрофон и камера не нужны. Игры на одном экране могут хранить записи в браузере. Не вводи личные сведения. Roblox открывается отдельно.</p><input id="pattern" maxlength="100" placeholder="100 цифр острова" aria-label="Код рисунка">'+button('importMap','Взять рисунок'))
 $('importMap').onclick=()=>{if(room)return msg('Сначала выйди из комнаты');if(!valid($('pattern').value))return msg('Нужно 100 цифр от 0 до 7');localEdit($('pattern').value);closeBox();location.hash=''}
}
function route(){
 const t=tag(),entry=games.find(g=>'game='+g[1]===t)
 if(entry){
  $('play').hidden=false;$('gameTitle').textContent=entry[0];$('frame').src=entry[1]==='wish.html'?'wish.html':'games/'+entry[1];return
 }
 $('play').hidden=true;$('frame').removeAttribute('src')
 if(['games','copies'].includes(t)){$(t).scrollIntoView();return}
 scrollTo(0,0)
 if(t==='cat')setMode('cat')
 if(t==='mirrors'||t==='veil'){
  setMode('build');axes=[t==='veil'?2:1,0,0,0];refresh()
  if(t==='mirrors')mirrorSetup();else $('tip').textContent='Сделай ход и угадай, где отражение'
 }
 if(!staticSite&&/^room=[a-f0-9]{40}$/.test(t)){
  history.replaceState(null,'',location.pathname)
  if(room)return
  modal('<h2>Войти в комнату?</h2><p>Входи только по приглашению знакомого. Другие игроки увидят твои постройки. Личный остров останется на устройстве.</p>'+button('accept','Да, войти','primary')+button('decline','Нет, играть отдельно'))
  $('decline').onclick=closeBox;on('accept',()=>join(t.slice(5)))
 }
 if(t.startsWith('map=')&&valid(t.slice(4))&&!room){
  modal('<h2>Открыть копию?</h2><p>Она заменит твой рисунок. Это можно отменить.</p>'+button('accept','Взять копию','primary')+button('decline','Нет'))
  $('decline').onclick=closeBox;$('accept').onclick=()=>{localEdit(t.slice(4));closeBox();location.hash=''}
 }
}
window.addEventListener('hashchange',route)
map=homeMap;list();palette();profileLabel();refresh();route()
if(location.protocol==='file:')$('zip').hidden=true
if(staticSite)setupStatic()
