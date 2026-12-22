const fs=require('fs'),vm=require('vm'),assert=require('node:assert/strict');
const t=fs.readFileSync('Kiani_Explorer.html','utf8');
const compressed=t.split('type="application/octet-stream">')[1].split('</script>')[0];
const nodes={};
const doc={getElementById(q){if(!nodes[q])nodes[q]={value:({rmse:'6',error:'100',pattern:'0'})[q]||'',textContent:q==='data'?compressed:'',innerHTML:'',scrollIntoView(){},remove(){},classList:{remove(){}}};return nodes[q]}};
const context={document:doc,console,atob,Uint8Array,Blob,Response,DecompressionStream,Float64Array,assert};
const js=t.split('<script>')[1].split('</script>')[0].split('init().catch')[0];
vm.runInNewContext(js+`
init().then(()=>{
assert.equal(entries.length,36394);assert.equal(active,327);
assert.ok($('effects').innerHTML.includes('+5.07'));assert.ok($('criteria').innerHTML.includes('weak primacy'));
$('error').value='5'; $('rmse').value='5';filter();assert.equal(entries.length,5927);
$('pattern').value='4';filter();assert.equal(entries.length,0);
$('pattern').value='2';filter();assert.equal(entries.length,5910);
$('next').onclick();assert.equal(page,1);
for(let [name,k] of shortcuts){
 $('presets').onclick({target:{dataset:{key:k}}});assert.equal($('identifier').textContent,k);
 console.log(k,name,$('criteria').innerHTML);
}
$('rmse').value='6';$('error').value='100';$('pattern').value='0';$('search').value='c00327';filter();assert.equal(entries.length,1);assert.equal(entries[0],327);
console.log('OK');
})`,context)
