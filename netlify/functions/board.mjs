import {getStore} from '@netlify/blobs'
import {api} from '../../api.mjs'
export default async request=>{
 const db=getStore({name:'islands-v1',consistency:'strong'})
 return api(request,{
 read:k=>db.getWithMetadata(k,{type:'json'}),
 put:async(k,v,etag)=>(await db.setJSON(k,v,etag?{onlyIfMatch:etag}:{onlyIfNew:true})).modified,
 drop:k=>db.delete(k)
 })
}
export const config={path:'/api/board',rateLimit:{windowSize:60,windowLimit:120,aggregateBy:['ip']}}
