'use strict';
/* Estimation and design layer. Observation model: log10 counts with independent Gaussian errors (the large-count limit of Eq. 25, as in Proposition 12);
   estimates by least squares (= maximum likelihood), Wald intervals from the Fisher information (Eq. 27), checkerboard MICs from Proposition 6 (Eq. 14). */
const FDT=0.02;
const dot=(a,b)=>{let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s;};
const TQ=[12.706,4.303,3.182,2.776,2.571,2.447,2.365,2.306,2.262,2.228,2.201,2.179,2.160,2.145,2.131,2.120,2.110,2.101,2.093,2.086,2.080,2.074,2.069,2.064,2.060,2.056,2.052,2.048,2.045,2.042];
const tq=df=>df>=1?(df<=30?TQ[Math.round(df)-1]:1.96):Infinity;
function solveLin(A,b){const n=b.length,M=A.map((r,i)=>r.concat([b[i]]));for(let i=0;i<n;i++){let p=i;for(let r=i+1;r<n;r++)if(Math.abs(M[r][i])>Math.abs(M[p][i]))p=r;[M[i],M[p]]=[M[p],M[i]];if(Math.abs(M[i][i])<1e-300)return null;for(let r=i+1;r<n;r++){const q=M[r][i]/M[i][i];for(let c=i;c<=n;c++)M[r][c]-=q*M[i][c];}}
 const x=Array(n).fill(0);for(let i=n-1;i>=0;i--){let s=M[i][n];for(let c=i+1;c<n;c++)s-=M[i][c]*x[c];x[i]=s/M[i][i];}return x;}
function eigSym(A){const n=A.length,a=A.map(r=>r.slice()),V=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1:0));
 for(let sw=0;sw<80;sw++){let off=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)off+=a[i][j]*a[i][j];if(off<1e-24)break;
  for(let p=0;p<n;p++)for(let q=p+1;q<n;q++){if(Math.abs(a[p][q])<1e-300)continue;const th=(a[q][q]-a[p][p])/(2*a[p][q]),t=(th<0?-1:1)/(Math.abs(th)+Math.sqrt(th*th+1)),c=1/Math.sqrt(t*t+1),s=t*c;
   for(let k=0;k<n;k++){const x=a[k][p],y=a[k][q];a[k][p]=c*x-s*y;a[k][q]=s*x+c*y;}
   for(let k=0;k<n;k++){const x=a[p][k],y=a[q][k];a[p][k]=c*x-s*y;a[q][k]=s*x+c*y;}
   for(let k=0;k<n;k++){const x=V[k][p],y=V[k][q];V[k][p]=c*x-s*y;V[k][q]=s*x+c*y;}}}
 return{vals:a.map((r,i)=>r[i]),vecs:V};}
/* covariance from a Fisher information matrix F (already divided by the error variance); null-space directions give infinite variance */
function covFromInfo(F){const n=F.length,{vals,vecs}=eigSym(F),mx=Math.max(...vals,1e-300),tol=1e-9*mx,cov=Array.from({length:n},()=>Array(n).fill(0)),bad=Array(n).fill(false);
 for(let i=0;i<n;i++){if(vals[i]>tol){for(let a=0;a<n;a++)for(let b=0;b<n;b++)cov[a][b]+=vecs[a][i]*vecs[b][i]/vals[i];}else for(let a=0;a<n;a++)if(vecs[a][i]*vecs[a][i]>0.05)bad[a]=true;}
 const se=cov.map((r,i)=>bad[i]?Infinity:Math.sqrt(Math.max(r[i],0)));return{cov,se,bad,vals,rank:vals.filter(v=>v>tol).length,cond:mx/Math.max(Math.min(...vals),1e-300)};}
/* ---------- data ---------- */
function condType(c){return c.a===0&&c.x===0?'growth control':c.x===0?'antibiotic alone':c.a===0?'preparation alone':'combination';}
function parseCounts(text,DL){const rows=[],err=[];String(text||'').split(/\r?\n/).forEach((ln,k)=>{ln=ln.trim();if(!ln)return;const tk=ln.split(/[\s,;\t]+/).filter(Boolean);const t=parseFloat(tk[0]);if(!Number.isFinite(t)||t<0){err.push('Line '+(k+1)+': the first value must be a time in hours (0 or more).');return;}
  tk.slice(1).forEach(v=>{let cens=false,n;if(/^[<≤]/.test(v)){cens=true;n=parseFloat(v.replace(/^[<≤]\s*/,''));}else{n=parseFloat(v);if(/^(nd|n\/d|na)$/i.test(v)||n===0){cens=true;n=DL;}}
   if(!Number.isFinite(n)||n<0){if(!/^(nd|n\/d|na|-)$/i.test(v))err.push('Line '+(k+1)+': "'+v+'" is not a count.');return;}
   if(cens)n=Math.max(n,1e-9);rows.push({t,y:Math.log10(Math.max(n,1e-9)),cens});});});return{rows,err};}
function prepareData(conds,base,DL){const out={conds:[],err:[],nObs:0,nCens:0,nUsed:0};
 conds.forEach((c,k)=>{const nm=c.name||('Condition '+(k+1)),obs=c.obs.map(o=>Object.assign({},o));if(!obs.length){out.err.push(nm+' has no counts.');return;}
  if(!(c.a>=0&&c.x>=0&&Number.isFinite(c.a)&&Number.isFinite(c.x)&&Number.isFinite(c.tb))){out.err.push(nm+': doses and delay must be numbers (doses 0 or more).');return;}
  const z=obs.filter(o=>o.t===0&&!o.cens);let N0=base.N0;if(z.length){N0=Math.pow(10,z.reduce((s,o)=>s+o.y,0)/z.length);obs.forEach(o=>{if(o.t===0)o.skip=true;});}
  obs.forEach(o=>{if(!o.skip){out.nUsed++;if(o.cens)out.nCens++;}});out.nObs+=obs.length;
  out.conds.push({name:nm,a:c.a,x:c.x,tb:c.tb,N0,Tmax:Math.max(...obs.map(o=>o.t)),obs,type:condType(c)});});
 if(out.conds.some(c=>c.Tmax<=0))out.err.push('Each condition needs at least one count after time 0.');return out;}
/* ---------- model ---------- */
const PNAMES={phi:'phi',lth:'ln theta',ltau:'ln tau',lCe:'ln Ce',lg0:'ln g0',lkA:'ln kappaA'};
function applyTheta(base,names,v){const P=Object.assign({},base);names.forEach((n,i)=>{if(n==='phi')P.phi=v[i];else if(n==='lth')P.th=Math.exp(v[i]);else if(n==='ltau')P.tau=Math.exp(v[i]);else if(n==='lCe')P.Ce=Math.exp(v[i]);else if(n==='lg0')P.g0=Math.exp(v[i]);else if(n==='lkA')P.kA=Math.exp(v[i]);});
 const Ks=Kstar(P);if(!(P.kA>Ks*1.0000001))return null;P.CA=P.mic*Math.pow((P.kA-Ks)/Ks,1/P.hA);return P;}
function condP(Pm,c){return Object.assign({},Pm,{a0:c.a,x0:c.x,tA:c.tb>=0?c.tb:0,tX:c.tb>=0?0:-c.tb,N0:c.N0,T:c.Tmax});}
function curve(Pm,c,floor){const Pc=condP(Pm,c),R=sim(Pc,Pc.phi,Pc.th,FDT),n=R.n,v=i=>Math.max(Math.log10(Math.max(R.S[i]+R.P[i],1e-300)),floor);
 return t=>{const f=t/FDT,i=Math.min(n-1,Math.max(0,Math.floor(f))),w=f-i;return(1-w)*v(i)+w*v(i+1);};}
function makeResiduals(base,data,names,floor){return th=>{const Pm=applyTheta(base,names,th);if(!Pm)return null;const out=[];data.conds.forEach(c=>{const f=curve(Pm,c,floor);c.obs.forEach(o=>{if(o.skip)return;const m=f(o.t);out.push(o.cens?(m>o.y?m-o.y:0):m-o.y);});});return out;};}
function jacobian(rf,p,r0,lo,hi){return p.map((v,k)=>{let h=1e-4*Math.max(1,Math.abs(v));if(v+h>hi[k])h=-h;const q=p.slice();q[k]+=h;const r1=rf(q);return r1?r1.map((x,i)=>(x-r0[i])/h):r0.map(()=>0);});}
function lmFit(rf,p0,lo,hi,maxIter){let p=p0.map((v,k)=>Math.min(hi[k],Math.max(lo[k],v))),r=rf(p);if(!r)return null;let rss=dot(r,r),lam=1e-3;
 for(let it=0;it<(maxIter||30);it++){const J=jacobian(rf,p,r,lo,hi),n=p.length,A=J.map(a=>J.map(b=>dot(a,b))),g=J.map(c=>dot(c,r));let ok=false;
  for(let tr=0;tr<12;tr++){const Ad=A.map((row,i)=>row.map((v,j)=>i===j?v+lam*(A[i][i]||1e-12)+1e-12:v)),d=solveLin(Ad,g.map(v=>-v));if(!d){lam*=10;continue;}
   const pn=p.map((v,k)=>Math.min(hi[k],Math.max(lo[k],v+d[k]))),rn=rf(pn);if(rn){const rs=dot(rn,rn);if(rs<rss){const rel=(rss-rs)/Math.max(rss,1e-300);p=pn;r=rn;rss=rs;lam=Math.max(lam/3,1e-10);ok=true;if(rel<1e-9)return{p,rss,r};break;}}lam*=4;}
  if(!ok)break;}
 return{p,rss,r};}
const tick=()=>new Promise(r=>setTimeout(r,0));
/* Fit phi, ln theta, ln tau, ln Ce (and optionally ln g0, ln kappaA). base = parameter set from buildP; data = prepareData(...); opt = {free0, init:{phi,Ce}, onProgress} */
async function fitData(base,data,opt){opt=opt||{};const names=['phi','lth','ltau','lCe'].concat(opt.free0?['lg0','lkA']:[]),floor=Math.log10(1/base.Om)-1;
 const xs=data.conds.map(c=>c.x).filter(x=>x>0);if(!xs.length)throw new Error('At least one condition with a preparation dose above 0 is needed.');
 const xmin=Math.min(...xs),xmax=Math.max(...xs),xmed=xs.slice().sort((a,b)=>a-b)[Math.floor(xs.length/2)];
 const lo=[-6,Math.log(0.05),Math.log(0.05),Math.log(xmin/1000)],hi=[8,Math.log(50),Math.log(100),Math.log(xmax*1000)];if(opt.free0){lo.push(Math.log(base.g0/4),Math.log(base.kA/4));hi.push(Math.log(base.g0*4),Math.log(base.kA*4));}
 const rf=makeResiduals(base,data,names,floor),ext=opt.free0?[Math.log(base.g0),Math.log(base.kA)]:[],starts=[];
 const phis=opt.init&&opt.init.phi!=null?[opt.init.phi,Math.log(2),Math.log(8)]:[Math.log(2),Math.log(6),Math.log(20)],ces=opt.init&&opt.init.Ce>0?[opt.init.Ce,xmed/4,xmed*4]:[xmed/4,xmed,xmed*4];
 phis.forEach(ph=>[0,Math.log(2)].forEach(lt=>[Math.log(1),Math.log(4),Math.log(10)].forEach(ta=>ces.forEach(ce=>{const p=[ph,lt,ta,Math.log(ce)].concat(ext).map((v,k)=>Math.min(hi[k],Math.max(lo[k],v))),r=rf(p);if(r)starts.push({p,rss:dot(r,r)});}))));
 if(!starts.length)throw new Error('The model could not be evaluated with the entered basic values.');starts.sort((a,b)=>a.rss-b.rss);let best=null;
 for(let k=0;k<Math.min(3,starts.length);k++){if(opt.onProgress)opt.onProgress('Fitting, start '+(k+1)+' of '+Math.min(3,starts.length)+'...');await tick();const f=lmFit(rf,starts[k].p,lo,hi,30);if(f&&(!best||f.rss<best.rss))best=f;}
 const p=best.p,r=rf(p),J=jacobian(rf,p,r,lo,hi),unc=[];let nU=0,rssU=0,k=0;data.conds.forEach(c=>c.obs.forEach(o=>{if(o.skip)return;if(!o.cens){nU++;rssU+=r[k]*r[k];unc.push(k);}k++;}));
 const np=p.length,df=nU-np,s2=df>0?rssU/df:NaN,Fm=J.map(a=>J.map(b=>dot(a,b))),ci=covFromInfo(Fm.map(row=>row.map(v=>v/(s2||1)))),se=ci.se.map(v=>df>0?v:Infinity);
 const atB=p.map((v,i)=>v-lo[i]<1e-3*(hi[i]-lo[i])||hi[i]-v<1e-3*(hi[i]-lo[i])),Pm=applyTheta(base,names,p),q=tq(df),corr=ci.cov.map((row,i)=>row.map((v,j)=>v/Math.sqrt(Math.max(ci.cov[i][i]*ci.cov[j][j],1e-300))));
 const lg=(v,e)=>[Math.exp(v-q*e),Math.exp(v+q*e)],est={names,p,se,bad:ci.bad.map((b,i)=>b||!Number.isFinite(se[i])),atBound:atB,P:Pm,df,nU,nCens:data.nCens,s:Math.sqrt(s2),rss:rssU,rank:ci.rank,cond:ci.cond,corr,lo,hi,q,
  phi:p[0],fold:Math.exp(p[0]),foldCI:[Math.exp(p[0]-q*se[0]),Math.exp(p[0]+q*se[0])],th:Math.exp(p[1]),thCI:lg(p[1],se[1]),tau:Math.exp(p[2]),tauCI:lg(p[2],se[2]),Ce:Math.exp(p[3]),CeCI:lg(p[3],se[3]),floor};
 if(opt.free0){est.g0=Math.exp(p[4]);est.g0CI=lg(p[4],se[4]);est.kA=Math.exp(p[5]);est.kACI=lg(p[5],se[5]);}
 /* null reference: no interaction (phi = 0, theta = 1); growth and killing rates are refitted when they are free */
 let rn;if(opt.free0){const nf=makeResiduals(base,data,['lg0','lkA'],floor),f0=lmFit(nf,[Math.log(base.g0),Math.log(base.kA)],[lo[4],lo[5]],[hi[4],hi[5]],30);rn=f0?f0.r:nf([Math.log(base.g0),Math.log(base.kA)]);}else rn=makeResiduals(base,data,[],floor)([]);
 let rssN=0,kk=0;data.conds.forEach(c=>c.obs.forEach(o=>{if(o.skip)return;if(!o.cens)rssN+=rn[kk]*rn[kk];kk++;}));est.rssNull=rssN;
 /* residual summaries by condition, pure-error SD from replicates */
 est.byCond=[];kk=0;let sp=0,dp=0;data.conds.forEach(c=>{let sum=0,sq=0,m=0;const g={};c.obs.forEach(o=>{if(o.skip)return;if(!o.cens){sum+=r[kk];sq+=r[kk]*r[kk];m++;(g[o.t]=g[o.t]||[]).push(o.y);}kk++;});
  Object.values(g).forEach(a=>{if(a.length>1){const mu=a.reduce((x,y)=>x+y,0)/a.length;sp+=a.reduce((x,y)=>x+(y-mu)*(y-mu),0);dp+=a.length-1;}});
  est.byCond.push({name:c.name,type:c.type,n:m,mean:m?sum/m:NaN,rmse:m?Math.sqrt(sq/m):NaN});});
 est.sPure=dp>0?Math.sqrt(sp/dp):NaN;est.dfPure=dp;
 est.pts=data.conds.map(c=>{const g=curve(Pm,c,floor);return c.obs.map(o=>({t:o.t,y:o.y,fit:g(o.t),cens:!!o.cens,skip:!!o.skip}));});
 est.curves=data.conds.map(c=>{const f=curve(Pm,c,floor),t=[],y=[];for(let x=0;x<=c.Tmax+1e-9;x+=Math.max(0.1,c.Tmax/150)){t.push(x);y.push(f(x));}return{t,y};});
 const Pfit=Pm;est.flagsMF=[];data.conds.forEach(c=>{const f=curve(Pfit,c,-9);c.obs.forEach(o=>{if(!o.skip&&f(o.t)<Math.log10(10/base.Om))est.flagsMF.push(c.name+' at '+o.t+' h');});});
 return est;}
/* ---------- checkerboard screening (Proposition 6 with theta = 1: Phi_ss = MIC(0)/MIC(x), Eq. 14) ---------- */
function parseCheckerboard(text){const rows=[],err=[];String(text||'').split(/\r?\n/).forEach((ln,k)=>{ln=ln.trim();if(!ln)return;const t=ln.split(/[\s,;\t]+/).map(parseFloat);if(t.length<2||!(t[0]>0)||!(t[1]>0))err.push('Line '+(k+1)+': enter the preparation concentration and the antibiotic MIC, both above 0.');else rows.push({x:t[0],mic:t[1]});});return{rows,err};}
function fitCheckerboard(mic0,rows,he){const z=rows.map(r=>Math.log(mic0/r.mic)),xs=rows.map(r=>r.x),SA=0.35;if(rows.length<3)return{err:'At least three preparation concentrations are needed to estimate potency and half-engagement concentration; with fewer, only the MIC shift at each concentration is reported.',pts:rows.map(r=>({x:r.x,Phi:mic0/r.mic}))};
 const xlo=Math.min(...xs)/100,xhi=Math.max(...xs)*100;let best=null;for(let k=0;k<=400;k++){const ce=xlo*Math.pow(xhi/xlo,k/400),Hh=xs.map(x=>H(x,ce,he)),den=dot(Hh,Hh),ph=den>0?dot(Hh,z)/den:0,rss=z.reduce((s,v,i)=>s+Math.pow(v-ph*Hh[i],2),0);if(!best||rss<best.rss)best={ce,ph,rss};}
 const rf=p=>z.map((v,i)=>(p[0]*H(xs[i],Math.exp(p[1]),he)-v)/SA),lo=[-6,Math.log(xlo)],hi=[8,Math.log(xhi)],f0=lmFit(rf,[best.ph,Math.log(best.ce)],lo,hi,60),p=f0?f0.p:[best.ph,Math.log(best.ce)],r=rf(p),J=jacobian(rf,p,r,lo,hi),ci=covFromInfo(J.map(a=>J.map(b=>dot(a,b))));
 return{phi:p[0],fold:Math.exp(p[0]),Ce:Math.exp(p[1]),se:ci.se,bad:ci.bad,foldCI:[Math.exp(p[0]-1.96*ci.se[0]),Math.exp(p[0]+1.96*ci.se[0])],CeCI:[Math.exp(p[1]-1.96*ci.se[1]),Math.exp(p[1]+1.96*ci.se[1])],pts:rows.map(r=>({x:r.x,Phi:mic0/r.mic})),rss:dot(r,r)*SA*SA,n:rows.length,he};}
/* ---------- design advisor (local D-optimal design from the Fisher information, Eq. 27 and Section 5.5) ---------- */
function logdet(F){const {vals}=eigSym(F);return vals.reduce((s,v)=>s+Math.log(Math.max(v,1e-300)),0);}
function addM(A,B,w){return A.map((r,i)=>r.map((v,j)=>v+(w||1)*B[i][j]));}
function designAdvisor(P,o){o=o||{};const names=['phi','lth','ltau','lCe'],th0=[P.phi,Math.log(P.th),Math.log(P.tau),Math.log(P.Ce)],T=o.T||P.T,sd=o.sd||0.3,floor=Math.log10(1/P.Om)-1,Ks=Kstar(P);
 const step=Math.max(0.5,Math.round(T/24*4)/4),times=[];for(let t=step;t<=T+1e-9;t+=step)times.push(+t.toFixed(4));
 const lt=P.lx*P.tau,ts=P.lx>0?(Math.abs(lt-1)<1e-9?P.tau:P.tau*Math.log(lt)/(lt-1)):NaN,delays=[0];if(Number.isFinite(ts)&&ts>0.25&&ts<T/2)delays.push(+ts.toFixed(1));
 const abxM=[0.5,1,2,4],prepM=[0.25,0.5,1,2,4],cands=[];
 abxM.forEach(am=>prepM.forEach(xm=>delays.forEach(d=>cands.push({a:am*P.mic,aMult:am,x:xm*P.Ce,xMult:xm,tb:d,N0:P.N0,Tmax:T}))));
 const eps=1e-8,I4=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?eps:0));
 cands.forEach(c=>{const f0=curve(applyTheta(P,names,th0),c,floor),y0=times.map(f0),cols=th0.map((v,k)=>{const h=1e-3,q=th0.slice();q[k]+=h;const Pp=applyTheta(P,names,q),f1=curve(Pp,c,floor);return times.map((t,i)=>(f1(t)-y0[i])/h);});
  c.y0=y0;c.F=times.map((t,i)=>cols.map(a=>cols.map(b=>a[i]*b[i])));c.Fall=c.F.reduce((A,B)=>addM(A,B),I4);});
 const chosen=[];let acc=I4;for(let s=0;s<(o.maxCond||3);s++){let bi=-1,bv=-Infinity;cands.forEach((c,i)=>{if(chosen.includes(i))return;const v=logdet(addM(acc,c.Fall));if(v>bv){bv=v;bi=i;}});if(bi<0)break;chosen.push(bi);acc=addM(acc,cands[bi].Fall);}
 const distinctA=()=>new Set(chosen.map(i=>cands[i].aMult)).size;
 if(distinctA()<2&&chosen.length>1){let bi=-1,bv=-Infinity;cands.forEach((c,i)=>{if(chosen.includes(i)||cands[chosen[0]].aMult===c.aMult)return;const v=logdet(addM(cands[chosen[0]].Fall,c.Fall));if(v>bv){bv=v;bi=i;}});if(bi>=0)chosen[chosen.length-1]=bi;}
 const nT=o.nTimes||8,sel=[],sep=T/12-1e-9;let F=I4;for(let s=0;s<Math.min(nT,times.length);s++){let bj=-1,bv=-Infinity;times.forEach((t,j)=>{if(sel.some(q=>Math.abs(times[q]-t)<sep))return;let G=F;chosen.forEach(i=>{G=addM(G,cands[i].F[j]);});const v=logdet(G);if(v>bv){bv=v;bj=j;}});if(bj<0)break;sel.push(bj);chosen.forEach(i=>{F=addM(F,cands[i].F[bj]);});}
 sel.sort((a,b)=>a-b);const stimes=sel.map(j=>times[j]);let Fs=I4;chosen.forEach(i=>sel.forEach(j=>{Fs=addM(Fs,cands[i].F[j]);}));
 const reps=o.reps||3,prec=n=>{const ci=covFromInfo(Fs.map(r=>r.map(v=>v*n/(sd*sd))));return ci;},ci=prec(reps),repTable=[1,2,3,4,6,8].map(n=>{const c=prec(n);return{n,foldCI:[Math.exp(P.phi-1.96*c.se[0]),Math.exp(P.phi+1.96*c.se[0])],seCe:c.se[3],seTau:c.se[2],seTh:c.se[1],bad:c.bad};});
 const conds=chosen.map(i=>{const c=cands[i];return{a:c.a,aMult:c.aMult,x:c.x,xMult:c.xMult,tb:c.tb,occ:H(c.a,P.CA,P.hA),y0:c.y0};});
 const ctr=(a,x)=>({a,x,tb:0,N0:P.N0,Tmax:T}),f0=applyTheta(P,names,th0),mk=(c,name)=>{const f=curve(f0,c,floor),t=[],y=[];for(let x=0;x<=T+1e-9;x+=Math.max(0.1,T/150)){t.push(x);y.push(f(x));}return{name,t,y,at:stimes.map(s=>f(s)),times:stimes};};
 const traj=[mk(ctr(0,0),'growth control')];const aSet=[...new Set(conds.map(c=>c.a))];aSet.forEach(a=>traj.push(mk(ctr(a,0),'antibiotic alone '+f(a)+' mg/L')));conds.forEach(c=>traj.push(mk({a:c.a,x:c.x,tb:c.tb,N0:P.N0,Tmax:T},'antibiotic '+f(c.a)+' + preparation '+f(c.x)+' mg/L'+(c.tb>0?', delay '+f(c.tb)+' h':''))));
 return{conds,times:stimes,sep,F:Fs,rank:ci.rank,cond:ci.cond,se:ci.se,bad:ci.bad,reps,sd,repTable,twoA:distinctA()>=2,traj,ts,xWin:[P.Ce*Math.pow(1/9,1/P.he),P.Ce*Math.pow(9,1/P.he)],aMults:abxM,T,Ks};}
/* ---------- example data: synthetic, generated from the model with Gaussian log10 noise ---------- */
function exampleData(base,truth,seed,sd){let a=seed>>>0;const u=()=>{let t=a+=0x6D2B79F5;t=Math.imul(t^t>>>15,t|1);t^=t+Math.imul(t^t>>>7,t|61);return((t^t>>>14)>>>0)/4294967296;},nz=()=>Math.sqrt(-2*Math.log(u()+1e-12))*Math.cos(6.283185307179586*u());
 const Pm=applyTheta(base,['phi','lth','ltau','lCe'],[Math.log(truth.fold),Math.log(truth.th),Math.log(truth.tau),Math.log(truth.Ce)]),mic=base.mic,times=[0,1,2,4,6,8,12,24].filter(t=>t<=base.T),
 defs=[['Growth control',0,0],['Antibiotic alone, 1 x MIC',mic,0],['Antibiotic 0.5 x MIC + preparation',0.5*mic,truth.Ce*2],['Antibiotic 1 x MIC + preparation',mic,truth.Ce*2],['Antibiotic 1 x MIC + low preparation',mic,truth.Ce*0.5]];
 return defs.map(d=>{const c={name:d[0],a:d[1],x:d[2],tb:0,N0:base.N0,Tmax:Math.max(...times)},f=curve(Pm,c,-1),lines=times.map(t=>[t,0,1,2].map((_,i)=>i===0?t:Math.pow(10,Math.max(f(t)+(t===0?0:sd*nz()),0)).toPrecision(3)).join(', '));return{name:d[0],a:d[1],x:d[2],tb:0,text:lines.join('\n')};});}
