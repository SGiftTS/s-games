import {createServer} from 'node:http'
import {readFileSync as read,readdirSync} from 'node:fs'
import {fileURLToPath} from 'node:url'
import {api} from './api.mjs'
import {DatabaseSync} from 'node:sqlite'
const root=fileURLToPath(new URL('./docs/',import.meta.url))
const types={html:'text/html; charset=utf-8',js:'text/javascript',json:'application/json',css:'text/css',svg:'image/svg+xml',md:'text/plain; charset=utf-8',zip:'application/zip',mp3:'audio/mpeg',py:'text/plain',cjs:'text/plain'}
const files=new Map()
function scan(path=''){
 for(const e of readdirSync(root+path,{withFileTypes:true})){
  const name=path+e.name
  if(e.name.startsWith('.')||e.isSymbolicLink())continue
  if(e.isDirectory()){scan(name+'/');continue}
  const ext=name.split('.').pop()
  if(e.isFile()&&Object.hasOwn(types,ext))files.set('/'+name,[types[ext],read(root+name)])
 }
}
scan()
const sql=new DatabaseSync(process.env.S_DB||fileURLToPath(new URL('./islands.sqlite',import.meta.url)))
sql.exec('CREATE TABLE IF NOT EXISTS objects (k TEXT PRIMARY KEY, data TEXT, etag INTEGER, expiry INTEGER)')
const db={
 read(k){const r=sql.prepare('SELECT data,etag FROM objects WHERE k=?').get(k);if(r)return {...r,data:JSON.parse(r.data)}},
 put(k,v,etag){
 if(etag===null)return sql.prepare('INSERT OR IGNORE INTO objects VALUES(?,?,1,?)').run(k,JSON.stringify(v),v.end||null).changes===1
 return sql.prepare('UPDATE objects SET data=?,etag=etag+1 WHERE k=? AND etag=?').run(JSON.stringify(v),k,etag).changes===1
 },drop(k){sql.prepare('DELETE FROM objects WHERE k=?').run(k)}
}
const counts=new Map()
setInterval(()=>{counts.clear();sql.prepare('DELETE FROM objects WHERE expiry<=?').run(Date.now())},60000).unref()
const app=createServer(async(q,r)=>{
 const fail=n=>{r.writeHead(n);r.end()}
 r.setHeader('X-Content-Type-Options','nosniff')
 r.setHeader('Referrer-Policy','no-referrer')
 r.setHeader('Permissions-Policy','microphone=(), camera=(), geolocation=()')
 r.setHeader('X-Frame-Options','SAMEORIGIN')
 try{
 let p=decodeURIComponent(q.url.split('?')[0])
 if(p==='/api/board'){
  if(q.method!=='POST')return fail(405)
  const ip=process.env.S_TUNNEL==='yes'?String(q.headers['cf-connecting-ip']||q.socket.remoteAddress):q.socket.remoteAddress
  counts.set(ip,(counts.get(ip)||0)+1)
  if(counts.get(ip)>200||counts.size>8000)return fail(429)
  let raw=''
  for await(const part of q){raw+=part;if(raw.length>1024)return fail(413)}
  const res=await api(new Request('http://localhost/api/board',{method:'POST',body:raw,headers:{'content-type':q.headers['content-type']||'','sec-fetch-site':q.headers['sec-fetch-site']||''}}),db)
  r.writeHead(res.status,Object.fromEntries(res.headers));return r.end(await res.text())
 }
 if(!['GET','HEAD'].includes(q.method))return fail(405)
 if(p.endsWith('/'))p+='index.html'
 const item=files.get(p)||files.get(p+'.html')
 if(!item)return fail(404)
 r.writeHead(200,{'Content-Type':item[0],'Content-Length':item[1].length,'Cache-Control':'no-cache'})
 r.end(q.method==='HEAD'?undefined:item[1])
 }catch{fail(400)}
})
app.listen(Number(process.env.PORT||4179),process.env.HOST||'127.0.0.1',()=>console.log('S · '+app.address().address+':'+app.address().port))
export {app}
