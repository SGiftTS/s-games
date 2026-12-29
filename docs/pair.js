'use strict'
// Static mirrors can make a direct connection without a lobby, tracking or cloud accounts.
const staticSite=location.hostname.endsWith('.github.io')||location.protocol==='file:'||location.hostname==='127.0.0.1'&&location.port==='4197'
let peer=null,wire=null,hostPeer=false,deadline=null
const animals=['Кит','Лис','Сова','Кот','Бобр','Заяц','Ёж','Енот']
function stopPair(){
 const old=peer;peer=null;wire=null;clearTimeout(deadline);old?.close()
 if(room==='pair'){
  room='';slot=-1;online=[];map=homeMap;setMode('build');closeBox();notice('Связь закрыта. Ты на своём острове.')
 }
}
function pairMove(cells,v){
 if(!wire||wire.readyState!=='open'||wire.bufferedAmount>4096)return false
 if(hostPeer){
  const t=map.split('');for(const n of cells)t[n]=v;map=t.join('')
  wire.send(map);refresh()
 }else wire.send(JSON.stringify([cells,v]))
 return true
}
function channel(pc,c){
 if(pc!==peer||wire||c.label!=='island'){c.close();return}
 wire=c
 c.onopen=()=>{
  if(pc!==peer)return
  room='pair';online=[0,1];slot=hostPeer?0:1;lastAsk=Date.now()
  closeBox();setMode('build');notice('Вы строите вдвоём. Личный остров хранится отдельно.')
  if(hostPeer)c.send(map)
  clearTimeout(deadline);deadline=setTimeout(stopPair,7200000)
 }
 c.onclose=()=>{if(peer===pc)stopPair()}
 c.onmessage=e=>{
  if(peer!==pc||room!=='pair'||typeof e.data!=='string'||e.data.length>100)return
  if(hostPeer){
   try{const [cells,v]=JSON.parse(e.data)
    if(Array.isArray(cells)&&cells.length&&cells.length<=8&&cells.every(n=>Number.isInteger(n)&&n>=0&&n<100)&&Number.isInteger(v)&&v>=0&&v<=7)pairMove(cells,v)
   }catch{}
  }else if(valid(e.data)){map=e.data;refresh()}
 }
}
function initPair(host){
 stopPair();hostPeer=host
 const pc=peer=new RTCPeerConnection({iceServers:[]})
 pc.onconnectionstatechange=()=>{if(pc===peer&&['closed','failed'].includes(pc.connectionState)){stopPair();msg('Связь не установлена. Проверьте общую сеть и начните заново.')}}
 pc.ondatachannel=e=>channel(pc,e.channel)
 deadline=setTimeout(()=>{if(peer===pc){stopPair();msg('Время приглашения истекло. Создай новую пару.')}},300000)
 return pc
}
async function encodePair(pc,description){
 await pc.setLocalDescription(description)
 if(pc.iceGatheringState!=='complete')await new Promise(done=>{
  const t=setTimeout(done,5000)
  pc.onicegatheringstatechange=()=>{if(pc.iceGatheringState==='complete'){clearTimeout(t);done()}}
 })
 if(pc!==peer)throw Error('Приглашение закрыто.')
 return 'S1.'+btoa(pc.localDescription.sdp)
}
function parsePair(value,type){
 const v=value.trim()
 if(!/^S1\.[a-zA-Z0-9+/=]{50,16000}$/.test(v))throw Error('Нужен полный код из этой игры.')
 const sdp=atob(v.slice(3))
 if(!/^v=0/.test(sdp)||!/^m=application /m.test(sdp)||/^m=(?!application )/m.test(sdp))throw Error('Код не подходит.')
 return {type,sdp}
}
function showCode(code,initiator){
 modal('<h2>'+(initiator?'Код приглашения':'Код ответа')+'</h2><p>'+(initiator?'Передай код второму игроку. Пусть он выберет «У меня есть код» в игре и передаст тебе ответ.':'Передай этот ответ пригласившему и оставь окно открытым.')+'</p><input readonly id="outgoing" aria-label="Мой код">'+button('copyPair','Копировать код')+(initiator?'<input id="incoming" placeholder="Код ответа" maxlength="16003" autocomplete="off">'+button('connect','Соединиться','primary'):'')+button('cancelPair','Отмена'))
 $('outgoing').value=code
 on('copyPair',async()=>{try{await navigator.clipboard.writeText(code);msg('Скопировано')}catch{$('outgoing').select();msg('Скопируй выделенный код.')}})
 $('cancelPair').onclick=()=>{stopPair();closeBox()}
 if(initiator)on('connect',async()=>{if(!peer)return msg('Создай приглашение заново.');await peer.setRemoteDescription(parsePair($('incoming').value,'answer'));msg('Ждём соединения…')})
}
function direct(){
 if(room)return checkIn()
 stopPair()
 modal('<h2>Играть вместе</h2><p>Два устройства в одной сети Wi-Fi. Коды содержат данные соединения. Обменивайтесь ими только лично со знакомым. Никому не отправляйте пароли. Звук и камера не нужны.</p>'+button('hostPair','Пригласить','primary')+button('joinPair','У меня есть код')+'<p>Или играйте по очереди. Можно отправить копию рисунка без соединения.</p>'+button('turns','Один экран')+button('picture','Передать рисунок'))
 on('hostPair',async()=>{
  const pc=initPair(true);channel(pc,pc.createDataChannel('island'))
  const code=await encodePair(pc,await pc.createOffer());if(peer===pc)showCode(code,true)
 })
 $('joinPair').onclick=()=>{
  modal('<h2>Войти в пару?</h2><p>Вставь код знакомого, с которым хочешь построить остров. Можно выйти в любой момент.</p><input id="incoming" placeholder="Код приглашения" maxlength="16003" autocomplete="off">'+button('acceptPair','Да, подготовить ответ','primary')+button('cancelPair','Нет'))
  $('cancelPair').onclick=closeBox
  on('acceptPair',async()=>{
   const offer=parsePair($('incoming').value,'offer'),pc=initPair(false)
   await pc.setRemoteDescription(offer)
   const code=await encodePair(pc,await pc.createAnswer());if(peer===pc)showCode(code,false)
  })
 }
 $('turns').onclick=()=>{closeBox();setMode('cat')};$('picture').onclick=snapshot
}
function localProfile(){
 const saved=read('island-profile')
 if(saved!==null&&animals[+saved]){
  modal('<h2>'+animals[+saved]+'</h2><p>Профиль этого браузера. Он хранит одну сохранённую копию твоего острова.</p>'+button('saveHere','Сохранить','primary')+button('loadHere','Загрузить')+button('removeHere','Удалить профиль'))
  $('saveHere').onclick=()=>msg(remember('island-save',homeMap)?'Сохранено':'Браузер запретил сохранение.')
  $('loadHere').onclick=()=>{if(room)return msg('Сначала выйди из комнаты.');const m=read('island-save');if(!valid(m))return msg('Сохранённого рисунка пока нет.');localEdit(m);closeBox();notice('Остров загружен. Можно отменить.')}
  $('removeHere').onclick=()=>{modal('<h2>Удалить профиль?</h2><p>Текущий остров останется, сохранённая копия исчезнет.</p>'+button('clearHere','Удалить'));$('clearHere').onclick=()=>{remember('island-profile',null);remember('island-save',null);$('profile').textContent='Мой профиль';closeBox()}}
 }else{
  modal('<h2>Выбери себе зверя</h2><p>Профиль хранится в этом браузере. Не нужны имя, почта и телефон. На общем устройстве копия доступна тем, кто пользуется этим браузером.</p><div id="pets">'+animals.map((n,i)=>button('pet'+i,n)).join('')+'</div>')
  animals.forEach((n,i)=>$('pet'+i).onclick=()=>{
   if(!remember('island-profile',i)||!remember('island-save',homeMap))return msg('Браузер запретил сохранение.')
   $('profile').textContent=n+' · профиль';closeBox();notice('Профиль создан. Остров сохранён на устройстве.')
  })
 }
}
function setupStatic(){
 $('profile').onclick=localProfile;$('invite').onclick=direct;$('store').hidden=false
 $('store').onclick=()=>{if(read('island-profile')===null)return localProfile();notice(remember('island-save',homeMap)?'Остров сохранён в браузере.':'Браузер запретил сохранение.')}
 const n=read('island-profile')
 $('profile').textContent=n!==null&&animals[+n]?animals[+n]+' · профиль':'Мой профиль'
 $('box').addEventListener('close',()=>{if(!room&&peer&&!$('box').open)stopPair()})
 if(location.protocol==='file:')notice('Автономная копия. Прямая связь зависит от браузера и общей сети.')
}
