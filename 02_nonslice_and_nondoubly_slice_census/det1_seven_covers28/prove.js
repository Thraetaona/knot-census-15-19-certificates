'use strict'
const {fox,arcs,read}=require('./fox.js')
process.chdir(__dirname)
const names=read('seven')
const cases=read('certs')
for (const id of process.argv.slice(2).map(Number)) {
  const r=cases[id]
  const start=Date.now()
  const q=fox(arcs(names[r.k].pd),r)
  console.log(id,q,Date.now()-start)
}
