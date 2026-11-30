// Estimation and design tests on synthetic data: node tests/test-fit.js
const fs=require('fs'),path=require('path'),assert=require('assert');
const src=['engine.js','analysis.js','fit.js'].map(f=>fs.readFileSync(path.join(__dirname,'..','js',f),'utf8')).join('\n');
const M=new Function(src+';return{DEF,buildP,fitData,prepareData,parseCounts,exampleData,fitCheckerboard,parseCheckerboard,designAdvisor,eigSym,applyTheta,curve,micAt,Kstar,H};')();
let n=0;const ok=(c,m)=>{assert(c,m);n++;console.log('PASS',m);};
const inp=Object.assign({},M.DEF),base=M.buildP(inp),truth={fold:6,th:1.5,tau:2.5,Ce:10},inside=(v,ci)=>v>=ci[0]&&v<=ci[1];
const mk=(ex,DL)=>M.prepareData(ex.map(e=>({name:e.name,a:e.a,x:e.x,tb:e.tb,obs:M.parseCounts(e.text,DL||10).rows})),base,DL||10);
(async()=>{
 const E=M.eigSym([[2,1,0],[1,3,1],[0,1,4]]).vals.sort((a,b)=>a-b);ok(Math.abs(E[0]-1.267949)<1e-5&&Math.abs(E[2]-4.732051)<1e-5,'Jacobi eigenvalues');
 const pc=M.parseCounts('0, 1e6, 2e6\n4, <10, 0\n6, nd, 5e3',10);ok(pc.rows.length===6&&pc.rows.filter(r=>r.cens).length===3&&pc.err.length===0,'counts parser handles <DL, 0 and nd as censored');
 // 1. recovery with an effect
 let est=await M.fitData(base,mk(M.exampleData(base,truth,7,0.15)),{});
 ok(inside(truth.fold,est.foldCI)&&inside(truth.th,est.thCI)&&inside(truth.tau,est.tauCI)&&inside(truth.Ce,est.CeCI),'true potency, efficacy, onset time and half-engagement concentration lie inside the 95% intervals');
 ok(Math.abs(est.s-0.15)<0.03&&est.rank===4&&!est.bad.some(Boolean),'residual SD matches the noise SD and all four parameters are identifiable');
 ok(est.rssNull>5*est.rss,'null model fits much worse than the fitted model');
 // 2. null data: no interaction
 est=await M.fitData(base,mk(M.exampleData(base,{fold:1,th:1,tau:2.5,Ce:10},11,0.15)),{});
 ok(inside(1,est.foldCI)&&(est.bad[2]||est.bad[3]||est.tauCI[1]/est.tauCI[0]>20||est.CeCI[1]/est.CeCI[0]>20),'no interaction: potency interval includes 1 and onset time / half-engagement are not pinned down (Proposition 12(i))');
 // 3. a single antibiotic concentration with one preparation concentration: potency and efficacy cannot both be estimated
 const full=M.exampleData(base,truth,7,0.15),sub=[full[0],full[1],full[3]];
 est=await M.fitData(base,mk(sub),{});
 ok(est.bad.some(Boolean)||est.rank<4||Math.max(...est.se.map(v=>v===Infinity?1e9:v))>1,'one antibiotic and one preparation concentration leaves some parameter poorly determined (Proposition 12(iii))');
 // 4. censored data do not break the fit
 const cens=full.map(e=>({name:e.name,a:e.a,x:e.x,tb:e.tb,text:e.text.replace(/(\d)\.?\d*e?-?\d*$/gm,m=>m)}));
 est=await M.fitData(base,mk(cens,200),{});ok(Number.isFinite(est.fold)&&est.nCens>=0,'fit runs when a detection limit is set');
 // 5. optional re-estimation of growth and killing rates
 est=await M.fitData(base,mk(full),{free0:true});ok(inside(base.g0,est.g0CI)&&inside(base.kA,est.kACI)&&inside(truth.fold,est.foldCI),'growth rate and killing rate recovered when freed (controls present)');
 // 6. checkerboard screening, Proposition 6 with theta = 1
 const Pt=Object.assign({},base,{phi:Math.log(6),th:1,Ce:10,he:2}),Ks=M.Kstar(Pt),xs=[1,2,5,10,20,40,80],rows=xs.map(x=>({x,mic:M.micAt(Pt,x,Ks)}));
 const cb=M.fitCheckerboard(base.mic,rows,2);ok(Math.abs(cb.fold-6)<0.05&&Math.abs(cb.Ce-10)<0.2,'checkerboard screening recovers potency and half-engagement concentration (Eq. 14)');
 ok(Math.abs(rows[3].mic-base.mic/Math.exp(Math.log(6)*M.H(10,10,2)))<1e-6,'MIC shift equals MIC(0)/Phi_ss (Proposition 6)');
 const cb2=M.fitCheckerboard(base.mic,rows.slice(0,2),2);ok(cb2.err&&cb2.pts.length===2,'checkerboard with fewer than three concentrations reports the shift only');
 // 7. design advisor
 const Pd=Object.assign({},base,{phi:Math.log(6),th:1.5,tau:2.5,Ce:10}),t0=Date.now(),ds=M.designAdvisor(Pd,{sd:0.3,reps:3,T:24});
 ok(ds.rank===4&&ds.twoA&&ds.conds.length===3&&ds.times.length===8,'design advisor: full-rank Fisher information, at least two antibiotic concentrations, 3 conditions, 8 times');
 ok(ds.se.every(v=>Number.isFinite(v)&&v>0)&&ds.repTable[5].foldCI[1]/ds.repTable[5].foldCI[0]<ds.repTable[0].foldCI[1]/ds.repTable[0].foldCI[0],'predicted precision improves with replicates');
 console.log('design time',Date.now()-t0,'ms; conditions',ds.conds.map(c=>c.aMult+'xMIC/'+c.xMult+'xCe/delay '+c.tb).join(' | '),'; times',ds.times.join(','));
 console.log('\nAll '+n+' estimation tests passed.');})().catch(e=>{console.error('FAIL',e.message);process.exit(1);});
