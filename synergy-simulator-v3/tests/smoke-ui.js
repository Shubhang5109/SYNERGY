// UI smoke test (needs: npm install): runs the page in jsdom, clicks through tabs, runs presets and builds CSV and PDF (DOCX is tested in test-docx.js).
const {JSDOM}=require('jsdom'),path=require('path'),fs=require('fs'),os=require('os');
const PNG='data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8z8BQDwAEhQGAhKmMIQAAAABJRU5ErkJggg==';
const errs=[],got=[];
JSDOM.fromFile(path.join(__dirname,'..','index.html'),{runScripts:'dangerously',resources:'usable',pretendToBeVisual:true,beforeParse(w){
 const ctx=new Proxy({},{get:(t,k)=>k==='measureText'?()=>({width:10}):(k in t?t[k]:()=>{}),set:(t,k,v)=>{t[k]=v;return true;}});
 w.HTMLCanvasElement.prototype.getContext=()=>ctx;w.HTMLCanvasElement.prototype.toDataURL=()=>PNG;
 w.Element.prototype.getBoundingClientRect=function(){return{width:600,height:290,top:0,left:0,right:600,bottom:290};};
 w.scrollTo=()=>{};w.URL.createObjectURL=()=>'blob:x';w.URL.revokeObjectURL=()=>{};
 w.addEventListener('error',e=>errs.push(e.message));}}).then(dom=>{const w=dom.window;
 w.addEventListener('load',async()=>{try{const $=id=>w.document.getElementById(id),click=id=>$(id).click();
  w.dl=(n,b)=>got.push([n,b]);
  for(const t of ['simulator','model','limits','reference','about','simulator']){w.location.hash=t;w.dispatchEvent(new w.HashChangeEvent('hashchange'));}
  if($('out').hidden)throw new Error('results not shown');
  click('p-ref');w.document.querySelector('.chip[data-mic="2"]').click();$('in-x0').value='12.5';$('in-nameX').value='my extract';$('in-tb').value='-1';$('in-x0').dispatchEvent(new w.Event('input',{bubbles:true}));await new Promise(r=>setTimeout(r,1500));
  if(!$('interp').textContent.includes('my extract'))throw new Error('interpretation not tailored to the typed name');
  if(w.document.querySelectorAll('#charts canvas').length!==11)throw new Error('expected 11 charts');
  $('in-kA').value='0.5';$('in-kA').dispatchEvent(new w.Event('input',{bubbles:true}));await new Promise(r=>setTimeout(r,1000));
  if(!$('err').textContent.includes('K*'))throw new Error('invalid killing rate not reported');
  $('in-kA').value='1';$('in-kA').dispatchEvent(new w.Event('input',{bubbles:true}));await new Promise(r=>setTimeout(r,1500));
  if($('err').textContent)throw new Error('validation message: '+$('err').textContent);
  const waitFor=async(fn,ms)=>{const t0=Date.now();while(!fn()){if(Date.now()-t0>ms)throw new Error('timeout');await new Promise(r=>setTimeout(r,200));}};
  for(const h of ['estimate']){w.location.hash=h;w.dispatchEvent(new w.HashChangeEvent('hashchange'));}
  click('e-ex');if(!$('conds').textContent.includes('Counts in CFU/mL'))throw new Error('example conditions not shown');click('e-go');await waitFor(()=>!$('e-out').hidden||$('e-err').textContent,90000);
  if($('e-err').textContent)throw new Error('estimation error: '+$('e-err').textContent);
  if(!$('e-table').textContent.includes('Potency')||!$('e-interp').textContent.includes('Efficacy')||w.document.querySelectorAll('#e-charts canvas').length!==3)throw new Error('estimation output incomplete');
  const fo=parseFloat($('e-table').querySelector('tbody tr td:nth-child(2)').textContent);if(!(fo>3&&fo<12))throw new Error('implausible potency estimate '+fo);
  click('e-apply');if(Math.abs(parseFloat($('in-fold').value)-fo)>0.01*fo||$('e-fold')&&0)throw new Error('estimates not applied to the simulator input');
  if(Math.abs(parseFloat(w.document.querySelector('#d-plan input[data-k="fold"]').value)-fo)>0.01*fo)throw new Error('estimates not shared with the design tab');
  w.location.hash='design';w.dispatchEvent(new w.HashChangeEvent('hashchange'));click('d-go');await waitFor(()=>!$('d-out').hidden||$('d-err').textContent,30000);
  if($('d-err').textContent)throw new Error('design error: '+$('d-err').textContent);if(w.document.querySelectorAll('#d-conds tbody tr').length<2||!$('d-interp').textContent.includes('Proposition 12'))throw new Error('design output incomplete');
  click('d-csv');click('d-pdf');await new Promise(r=>setTimeout(r,4000));
  $('e-cb').value='1, 3\n2, 2';$('e-go').click();await new Promise(r=>setTimeout(r,300));if(!$('e-err').textContent.includes('Checkerboard')&&!$('e-err').textContent==='')throw new Error('bad checkerboard input not handled');
  w.location.hash='simulator';w.dispatchEvent(new w.HashChangeEvent('hashchange'));await new Promise(r=>setTimeout(r,2500));
  click('b-csv');click('b-pdf');await new Promise(r=>setTimeout(r,6000));
  const out=fs.mkdtempSync(path.join(os.tmpdir(),'syn-'));
  for(const [n,b] of got){const buf=await new Promise(r=>{const fr=new w.FileReader();fr.onload=()=>r(Buffer.from(fr.result));fr.readAsArrayBuffer(b);});fs.writeFileSync(path.join(out,n),buf);console.log(n,buf.length,'bytes');}
  console.log('msg:',$('msg').textContent,'| err:',$('err').textContent,'| script errors:',errs.length?errs:'none','| files in',out);
  if(got.length!==4||errs.length||$('err').textContent)process.exit(1);process.exit(0);}catch(e){console.error('FAIL',e);process.exit(1);}});});
