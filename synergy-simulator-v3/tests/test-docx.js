// DOCX builder test (needs: npm install): node tests/test-docx.js
const fs=require('fs');global.docx=require('docx');
const PNG='data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8z8BQDwAEhQGAhKmMIQAAAABJRU5ErkJggg==';
const d=__dirname+'/../js/';
const src=['engine.js','analysis.js','charts.js','export.js'].map(f=>fs.readFileSync(d+f,'utf8')).join('\n');
const M=new Function('docx','document','window',src+';return{DEF,buildP,analyze,reportData,makeDocx};')(global.docx,{},{});
const inp=Object.assign({},M.DEF),r=M.analyze(M.buildP(inp)),rep=M.reportData(r,inp,false);rep.img=[1,2,3].map(i=>({title:'T'+i,cap:'caption '+i,png:PNG}));
M.makeDocx(rep).then(async b=>{const buf=Buffer.from(await b.arrayBuffer());fs.writeFileSync(require('os').tmpdir()+'/synergy_test.docx',buf);console.log('docx bytes',buf.length);}).catch(e=>console.log('ERR',e.stack));
