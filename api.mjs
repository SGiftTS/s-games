import {randomBytes,createHash} from 'node:crypto'
const random=()=>randomBytes(20).toString('hex')
const hash=s=>createHash('sha256').update(s).digest('hex')
const valid=s=>typeof s==='string'&&/^[0-9a-f]{40}$/.test(s)
const mapOK=s=>typeof s==='string'&&/^[0-7]{100}$/.test(s)
const num=(x,n)=>Number.isInteger(x)&&x>=0&&x<n
export async function run(b,db){
 const {op,room,player,key}=b||{},now=Date.now()
 const error=e=>({error:e})
 if(op==='hello')return {version:1}
 if(op==='register'){
  if(!num(b.icon,8)||!mapOK(b.map))return error('data')
  const key=random()
  if(await db.put('p'+hash(key),{icon:b.icon,map:b.map},null))return {key}
  return error('retry')
 }
 if(['load','save','remove'].includes(op)){
  if(!valid(key))return error('key')
  const k='p'+hash(key),rec=await db.read(k)
  if(!rec)return error('key')
  if(op==='load')return rec.data
  if(op==='remove'){await db.drop(k);return {ok:true}}
  if(!mapOK(b.map))return error('data')
  return await db.put(k,{...rec.data,map:b.map},rec.etag)?{ok:true}:error('retry')
 }
 if(!valid(player))return error('player')
 const id=hash(player)
 if(op==='create'){
  if(!mapOK(b.map))return error('data')
  const room=random(),state={end:now+7200000,people:[{id,slot:0,t:now}],map:b.map,rev:0}
  if(await db.put('r'+hash(room),state,null))return {room}
  return error('retry')
 }
 if(!valid(room))return error('room')
 const k='r'+hash(room)
 for(let n=0;n<5;n++){
  const rec=await db.read(k)
  if(!rec)return error('closed')
  const s=rec.data
  if(s.end<=now){await db.drop(k);return error('closed')}
  const active=p=>now-p.t<90000
  let me=s.people.find(p=>p.id===id)
  if(op==='close'&&me?.slot===0){await db.drop(k);return {closed:true}}
  let write=false
  if(op==='join'&&!me){
   s.people=s.people.filter(p=>!p.slot||active(p))
   if(s.people.length>=6)return error('full')
   me={id,slot:[1,2,3,4,5].find(i=>!s.people.some(p=>p.slot===i)),t:now}
   s.people.push(me);write=true
  }
  if(!me)return error('join')
  if(op==='leave'){
   if(!me.slot){await db.drop(k);return {closed:true}}
   s.people=s.people.filter(p=>p!==me);write=true
  }else if(op==='tile'){
   if(!Array.isArray(b.cells)||b.cells.length<1||b.cells.length>8||!b.cells.every(i=>num(i,100))||!num(b.v,8))return error('data')
   for(const i of b.cells)s.map=s.map.slice(0,i)+b.v+s.map.slice(i+1)
   s.rev++;write=true
  }else if(!['join','sync'].includes(op))return error('data')
  if(write||now-me.t>30000){
   me.t=now
   if(!await db.put(k,s,rec.etag))continue
  }
  return {map:s.map,rev:s.rev,slot:me.slot,online:s.people.filter(active).map(p=>p.slot),end:s.end}
 }
 return error('retry')
}
export async function api(request,db){
 const headers={'Content-Type':'application/json','Cache-Control':'no-store','X-Content-Type-Options':'nosniff'}
 const reply=(o,s=200)=>new Response(JSON.stringify(o),{status:s,headers})
 if(request.method!=='POST'||request.headers.get('content-type')!=='application/json'||Number(request.headers.get('content-length'))>1024||request.headers.get('sec-fetch-site')==='cross-site')return reply({error:'data'},400)
 try{
  const raw=await request.text()
  if(raw.length>1024)return reply({error:'data'},400)
  return reply(await run(JSON.parse(raw),db))
 }catch{return reply({error:'retry'},503)}
}
