'use strict';
const $=id=>document.getElementById(id);let RES=null,INP=null,TM=null,REFDONE=false,CHKDONE=false;
const field=m=>`<div class="f"><label for="in-${m[0]}">${m[1]}${m[2]?' <span class="u">('+m[2]+')</span>':''}</label><input id="in-${m[0]}" data-k="${m[0]}" type="number" step="any" value="${m[5]}"><small>${m[8]}<span id="h-${m[0]}"></span></small>${m[0]==='a0'?'<div class="chips">'+[0.5,1,2,4,8].map(k=>`<button type="button" class="chip" data-mic="${k}">${k} × MIC</button>`).join('')+'</div>':''}${m[0]==='tb'?'<div class="chips"><button type="button" class="chip" data-ts="1" id="chip-ts">use t*</button></div>':''}</div>`;
function buildForm(){const groups=[...new Set(IN.filter(m=>!m[7]).map(m=>m[6]))];
 $('fields').innerHTML=groups.map((g,k)=>`<fieldset><legend>${k+1}. ${g}</legend><div class="grid3">${IN.filter(m=>!m[7]&&m[6]===g).map(field).join('')}</div></fieldset>`).join('');
 const ag=[...new Set(IN.filter(m=>m[7]).map(m=>m[6]))];
 $('adv').innerHTML=ag.map(g=>`<h3>${g}</h3><div class="grid3">${IN.filter(m=>m[7]&&m[6]===g).map(field).join('')}</div>`).join('')+
 `<h3>Labels and output</h3><div class="grid3"><div class="f"><label for="in-nameA">Antibiotic name</label><input id="in-nameA" type="text" maxlength="40" value="${DEF.nameA}"><small>Used in the interpretation and report.</small></div><div class="f"><label for="in-nameX">Plant preparation name</label><input id="in-nameX" type="text" maxlength="40" value="${DEF.nameX}"><small>Extract, fraction or phytochemical.</small></div><div class="f"><label for="in-samples">Sampling times for the output table (h)</label><input id="in-samples" type="text" value="${DEF.samples}"><small>Comma-separated, within the read time.</small></div></div>`;
 $('charts').innerHTML=CHARTS.map(c=>`<figure><canvas id="cv-${c[0]}"></canvas><figcaption><b>${c[1]}.</b> ${c[3]}</figcaption></figure>`).join('');hints();}
function readInp(){const o={};IN.forEach(m=>o[m[0]]=parseFloat($('in-'+m[0]).value));o.halfA=o.halfA;['nameA','nameX','samples'].forEach(k=>o[k]=$('in-'+k).value.trim());return o;}
let DIRTY=false;function syncKey(k,v,src){document.querySelectorAll('input[data-k="'+k+'"]').forEach(e=>{if(e!==src)e.value=v;});}function markDirty(){DIRTY=true;hints();}
function setDefaults(){IN.forEach(m=>{$('in-'+m[0]).value=m[5];syncKey(m[0],m[5],null);});['nameA','nameX','samples'].forEach(k=>$('in-'+k).value=DEF[k]);}
function hints(){const v=k=>parseFloat($('in-'+k).value),set=(k,t)=>{$('h-'+k).textContent=t?' '+t:'';};
 const g=v('g0'),fo=v('fold'),ta=v('tau'),hx=v('halfX');
 set('g0',g>0?'Doubling time: '+f(Math.LN2/g)+' h.':'');set('fold',fo>0?'φ = ln(fold) = '+f(Math.log(fo))+'.':'');set('tau',ta>0?'90% reached after about '+f(ta*Math.LN10)+' h.':'');
 const lt=Math.LN2/hx*ta,ts=Math.abs(lt-1)<1e-9?ta:ta*Math.log(lt)/(lt-1);set('halfX',hx>0&&ta>0?'Peak engagement after a single dose: t* = '+f(ts)+' h (linear regime).':'');
 const c=$('chip-ts');if(c){c.dataset.v=Number.isFinite(ts)?+ts.toPrecision(4):'';c.textContent=Number.isFinite(ts)?'use t* = '+f(ts)+' h':'use t*';}}
const card=(l,v,n)=>`<div class="card"><span>${l}</span><b>${v}</b><small>${n||''}</small></div>`;
const tableHtml=(head,rows)=>'<table class="tl"><thead><tr>'+head.map(h=>`<th>${h}</th>`).join('')+'</tr></thead><tbody>'+rows.map(r=>'<tr>'+r.map(c=>`<td>${c}</td>`).join('')+'</tr>').join('')+'</tbody></table>';
function render(r){const P=r.P,g=f,RT=8.314*310.15/1000;
 $('cards').innerHTML=[card('Critical hazard K*',g(r.Ks)+' /h','Loss rate above which the population declines'),
 card('MIC with the preparation',g(r.micX)+' mg/L','Steady engagement; alone: '+g(r.mic0)+' mg/L (Prop. 6)'),card('Potentiation at steady engagement',g(r.Phi)+'-fold','Engagement '+g(r.einf)+'; FIC of antibiotic '+g(r.micX/r.mic0)),
 card('Peak engagement',g(r.pe),Number.isFinite(r.tpe)&&P.x0>0?'at '+g(r.tpe)+' h in this run':''),card('Optimal delay t*',g(r.ts)+' h','Linear regime (Eq. 34); numerical peak '+g(r.tpk)+' h'),card('Best delay in the scan',g(r.best.d)+' h','Excess kill '+g(r.best.ek)+' log10 (full model)'),
 card('Hazard above K*',g(r.cr.dur)+' h','null: '+g(r.cz.dur)+' h'),card('Final population',g(r.finObs)+' log10 CFU/mL','null: '+g(r.finNull)+'; minimum '+g(r.nmin)+' at '+g(r.tmin)+' h'),
 card('Excess kill at read time',g(r.ekT)+' log10','Max '+g(r.mx/L10)+' at '+g(r.tmx)+' h; potency only '+g(r.ekPot)),card('2-log10 excess kill reached',Number.isFinite(r.T2)?g(r.T2)+' h':'not reached','Against the interaction-null reference'),
 card('Free-energy equivalents (37 °C)','RTφ = '+g(RT*P.phi)+'; RT ln θ = '+g(RT*Math.log(P.th))+' kJ/mol','Eqs. 20–21; valid only under the stated physical assumptions'),
 card('Resistance functional',g(r.Lo),'null: '+g(r.Ln)+'; P(resistance) '+g(1-Math.exp(-r.Lo))),card('Replicates extinct',P.nrep?r.ext+' of '+P.nrep:'none run','Stochastic tau-leaping')].join('');
 $('interp').innerHTML=interpret(r).map(i=>`<div><h4>${i[0]}</h4><p>${i[1]}</p></div>`).join('');
 $('out').hidden=false;drawCharts(r);
 $('t-samp').innerHTML=tableHtml(['Time (h)','Antibiotic (mg/L)','Preparation (mg/L)','Engagement','Potency factor','Hazard (1/h)','log10 N, interaction','log10 N, null','Excess kill (log10)'],r.table.map(t=>[t.t,t.a,t.x,t.e,t.Phi,t.K,t.N,t.Nn,t.EK].map(v=>g(v))));
 $('t-egcg').innerHTML='<b>Preparation dose series</b>'+tableHtml(['Dose (mg/L)','Steady engagement','Final log10 CFU/mL','Excess kill (log10)','Hours above K*'],r.doses.map(e=>[e.x,e.e,e.fin,e.ek,e.above].map(v=>g(v))));
 $('t-delay').innerHTML='<b>Delay scan</b>'+tableHtml(['Delay (h)','Final log10 CFU/mL','Excess kill (log10)','Hours above K*'],r.delay.map(e=>[e.d,e.fin,e.ek,e.above].map(v=>g(v))));}
function run(){const inp=readInp(),err=validate(inp);$('err').textContent=err.join(' ');if(err.length)return false;
 try{const P=buildP(inp);INP=inp;RES=analyze(P);DIRTY=false;render(RES);$('msg').textContent='';return true;}catch(e){$('err').textContent='Calculation error: '+e.message;return false;}}
function later(){clearTimeout(TM);$('msg').textContent='Calculating...';TM=setTimeout(run,350);}
function refTab(){const P=buildP(DEF),r=analyze(P),R=r.R,n=r.n;
 const rows=[['Critical hazard K*','0.6739 /h (titles of Figs. 5, 11a)',f(r.Ks)+' /h'],['Initial hazard K(0)','0.5 /h (Figs. 2, 12)',f(R.K[0])+' /h'],['Peak engagement e','about 0.555 at about 5.8 h (Fig. 2)',f(r.pe)+' at '+f(r.tpe)+' h'],['Peak potency factor','about 2.16 (Fig. 2)',f(Math.exp(P.phi*r.pe))],
 ['Peak hazard','about 1.03 /h at about 4.7 h (Figs. 2, 12)',f(r.pK)+' /h at '+f(r.tpK)+' h'],['Minimum total population','about 1.8e5 cells/mL at about 10.5 h (Figs. 1, 11a)',f(Math.pow(10,r.nmin))+' at '+f(r.tmin)+' h'],['Total population at 24 h','about 1.8e7 cells/mL (Figs. 1, 11a)',f(R.S[n]+R.P[n])],
 ['Tolerant population at 24 h','about 1e6 cells/mL (Fig. 1)',f(R.P[n])],['Null population at 24 h','about 8e8 cells/mL (Fig. 11a)',f(r.Z.S[n]+r.Z.P[n])],['Maximum excess kill','about 2.7 log10 at about 16.5 h (Fig. 11b)',f(r.mx/L10)+' log10 at '+f(r.tmx)+' h'],
 ['Optimal delay t*','5.16 h (Fig. 10)',f(r.ts)+' h'],['Steady 1/Φ at 20 mg/L','about 0.25 (Fig. 4a)',f(1/Math.exp(P.phi*H(20,P.Ce,P.he)))],['MIC ratio at 20 mg/L','about 0.16 (Fig. 9)',f(micAt(P,20,r.Ks)/r.mic0)]];
 $('reftab').innerHTML=tableHtml(['Quantity','Read from the reference figures','This website, demo values'],rows);
 $('calt').innerHTML=tableHtml(['Constant','Unit','Value'],CONSTS.map(m=>[m[1],m[2]||'-',f(P[m[0]])]));}
function chkTab(){$('chk').innerHTML=checks(buildP(DEF)).map(c=>`<li><b class="${c[1]?'ok':'no'}">${c[1]?'PASS':'FAIL'}</b> ${c[0]}<br><small>${c[2]}</small></li>`).join('');}
function showTab(t){if(!['about','estimate','design','simulator','model','limits','reference'].includes(t))t='about';
 document.querySelectorAll('.tab').forEach(s=>s.classList.toggle('on',s.id===t));document.querySelectorAll('#nav a').forEach(a=>a.classList.toggle('on',a.dataset.t===t));window.scrollTo(0,0);
 if(t==='simulator'){if(RES&&!DIRTY){$('out').hidden=false;drawCharts(RES);}else run();}
 if(t==='estimate'&&ES.est)drawSpecs(estSpecs(ES.est,ES.data,ES.cb,ES.thr),'ecv-');if(t==='design'&&ES.ds)drawSpecs(designSpecs(ES.ds),'dcv-');
 if(t==='model'&&!CHKDONE){chkTab();CHKDONE=true;}if(t==='reference'&&!REFDONE){refTab();REFDONE=true;}}
function guard(fn,name){return async()=>{if(!(RES||run()))return;$('msg').textContent='Preparing '+name+'...';try{await fn();$('msg').textContent=name+' downloaded.';}catch(e){$('msg').textContent='';$('err').textContent='Export failed: '+e.message;}};}
function init(){buildForm();
 $('fields').addEventListener('click',e=>{const b=e.target.closest('.chip');if(!b)return;if(b.dataset.mic){const m=parseFloat($('in-mic').value);if(m>0)$('in-a0').value=+(parseFloat(b.dataset.mic)*m).toPrecision(4);}else if(b.dataset.ts&&b.dataset.v!==''&&b.dataset.v!==undefined)$('in-tb').value=b.dataset.v;hints();later();});
 document.addEventListener('input',e=>{const t=e.target;if(t.dataset&&t.dataset.k){syncKey(t.dataset.k,t.value,t);DIRTY=true;hints();}if(t.closest&&t.closest('#simulator .panel'))later();});
 $('go').onclick=run;$('p-ref').onclick=()=>{setDefaults();hints();run();};
 $('b-csv').onclick=guard(async()=>dl('synergy_results.csv',new Blob([buildCSV(RES,INP)],{type:'text/csv'})),'CSV');
 $('b-docx').onclick=guard(async()=>dl('synergy_report.docx',await makeDocx(reportData(RES,INP,true))),'DOCX report');
 $('b-pdf').onclick=guard(async()=>dl('synergy_report.pdf',makePdf(reportData(RES,INP,true))),'PDF report');
 window.addEventListener('hashchange',()=>showTab(location.hash.slice(1)));window.addEventListener('resize',()=>{if(RES&&$('simulator').classList.contains('on'))drawCharts(RES);});
 showTab(location.hash.slice(1));}
window.addEventListener('DOMContentLoaded',init);
