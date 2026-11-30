'use strict';
const COL={obs:'#0f766e',nul:'#6b7280',a:'#d97706',x:'#6d28d9',p:'#c2410c',s:'#2563eb',mut:'#444',grid:'#e5e7eb'};
function ticks(a,b){const s=(b-a)/5,p=Math.pow(10,Math.floor(Math.log10(s))),q=s/p,st=(q<1.5?1:q<3.5?2:q<7.5?5:10)*p,o=[];for(let v=Math.ceil(a/st-1e-9)*st;v<=b+1e-9*st;v+=st)o.push(+v.toPrecision(12));return o;}
function plot(cv,S,o){const fixed=!!o.w,d=fixed?1:(window.devicePixelRatio||1),r=fixed?{width:o.w,height:o.h}:cv.getBoundingClientRect(),w=r.width,h=r.height;
 cv.width=Math.round(w*d);cv.height=Math.round(h*d);const c=cv.getContext('2d');c.scale(d,d);c.fillStyle='#fff';c.fillRect(0,0,w,h);
 const m={l:58,r:14,t:30,b:44},xl=!!o.xlog,tx=v=>xl?Math.log10(v):v;let x0=o.xmin==null?0:o.xmin,x1=o.xmax,y0=o.ymin,y1=o.ymax;
 if(y0==null||y1==null){let lo=Infinity,hi=-Infinity;S.forEach(s=>s.y.forEach(v=>{if(Number.isFinite(v)){lo=Math.min(lo,v);hi=Math.max(hi,v);}}));(o.hl||[]).forEach(q=>{lo=Math.min(lo,q.y);hi=Math.max(hi,q.y);});const pd=(hi-(y0==null?lo:y0))*0.06||1;if(y0==null)y0=lo-pd;if(y1==null)y1=hi+pd;}
 if(!(y1>y0))y1=y0+1;const ax0=tx(x0),ax1=tx(x1),X=v=>m.l+(tx(v)-ax0)/(ax1-ax0)*(w-m.l-m.r),Y=v=>h-m.b-(Math.min(Math.max(v,y0),y1)-y0)/(y1-y0)*(h-m.t-m.b);
 c.font='11px Arial,sans-serif';c.lineWidth=1;c.strokeStyle=COL.grid;c.fillStyle=COL.mut;c.textAlign='right';
 ticks(y0,y1).forEach(v=>{c.beginPath();c.moveTo(m.l,Y(v));c.lineTo(w-m.r,Y(v));c.stroke();c.fillText(+v.toPrecision(4),m.l-5,Y(v)+4);});
 c.textAlign='center';(xl?(()=>{const t=[];for(let k=Math.ceil(ax0);k<=ax1;k++)t.push(Math.pow(10,k));return t;})():ticks(x0,x1)).forEach(v=>{c.beginPath();c.moveTo(X(v),m.t);c.lineTo(X(v),h-m.b);c.stroke();c.fillText(xl?'1e'+Math.round(Math.log10(v)):v,X(v),h-m.b+15);});
 c.strokeStyle='#9ca3af';c.strokeRect(m.l,m.t,w-m.l-m.r,h-m.t-m.b);c.fillStyle=COL.mut;c.fillText(o.xl||'Time (h)',(w+m.l-m.r)/2,h-8);
 c.save();c.translate(14,(h+m.t-m.b)/2);c.rotate(-Math.PI/2);c.fillText(o.yl||'',0,0);c.restore();
 (o.vl||[]).forEach(q=>{if(q.x<x0||q.x>x1)return;c.strokeStyle='#9ca3af';c.setLineDash([4,3]);c.beginPath();c.moveTo(X(q.x),m.t);c.lineTo(X(q.x),h-m.b);c.stroke();c.setLineDash([]);c.textAlign='left';c.fillStyle=COL.mut;c.fillText(q.l,X(q.x)+4,m.t+12);});
 (o.hl||[]).forEach(q=>{c.strokeStyle='#9ca3af';c.setLineDash([2,3]);c.beginPath();c.moveTo(m.l,Y(q.y));c.lineTo(w-m.r,Y(q.y));c.stroke();c.setLineDash([]);c.textAlign='left';c.fillStyle=COL.mut;c.fillText(q.l,m.l+4,Y(q.y)-3);});
 c.save();c.beginPath();c.rect(m.l,m.t,w-m.l-m.r,h-m.t-m.b);c.clip();
 S.forEach(s=>{if(s.nol){s.y.forEach((v,i)=>{if(!Number.isFinite(v))return;c.beginPath();c.arc(X(s.x[i]),Y(v),s.r||3.2,0,6.3);if(s.hollow){c.strokeStyle=s.c;c.lineWidth=1.3;c.setLineDash([]);c.stroke();}else{c.fillStyle=s.c;c.fill();}});return;}c.strokeStyle=s.c;c.globalAlpha=s.a||1;c.lineWidth=s.w||1.6;c.setLineDash(s.dash||[]);c.beginPath();let st=false;
  s.y.forEach((v,i)=>{if(!Number.isFinite(v)&&v!==-Infinity){st=false;return;}const px=X(s.x[i]),py=Y(v);st?c.lineTo(px,py):c.moveTo(px,py);st=true;});c.stroke();
  if(s.pts)s.y.forEach((v,i)=>{if(Number.isFinite(v)){c.fillStyle=s.c;c.beginPath();c.arc(X(s.x[i]),Y(v),3,0,6.3);c.fill();}});});
 c.restore();c.globalAlpha=1;c.setLineDash([]);let lx=m.l;c.textAlign='left';
 S.filter(s=>s.l).forEach(s=>{c.fillStyle=s.c;c.fillRect(lx,10,12,3);c.fillStyle=COL.mut;c.fillText(s.l,lx+16,15);lx+=26+c.measureText(s.l).width;});}
const CHARTS=[
['pop','Population dynamics','log10 CFU/mL','Mean-field total population with the interaction (blue) and without it (grey dashed), the replicating (S) and tolerant (P) classes, and stochastic replicates. Below the dotted line there is less than one cell per well and the mean-field value is not meaningful.'],
['eng','Engagement e(t)','engagement (0 to 1)','Engagement is the memory of preparation exposure. It rises with the onset time after the dose and falls as the preparation decays.'],
['phi','Potency factor of the antibiotic','potency factor','Potency factor exp(phi x e): the fold-increase in effective antibiotic concentration at each time. A value of 1 means no potentiation.'],
['haz','Loss hazard against the critical hazard','loss hazard (1/h)','Hazard is the killing rate of replicating cells. While it is above K* (dotted) the population is heading toward elimination.'],
['dec','Potency and efficacy contributions','loss hazard (1/h)','Hazard with no interaction, potency only, efficacy only, and both. The two contributions are not additive and the split depends on the order of application.'],
['ek','Excess kill','log10 units','Reduction in log10 CFU/mL relative to the interaction-null reference. The dotted line marks 2 log10 units.'],
['conc','Agent concentrations','mg/L','First-order decay of the antibiotic and the preparation after their doses (Eq. 8).'],
['dose','Dose-sparing by the preparation','MIC(x) / MIC(0)','Model MIC of the antibiotic at steady engagement relative to its value without the preparation (Prop. 6). Lower means more antibiotic is spared.'],
['bif','Equilibrium under constant hazard','N* / Kc','Positive equilibrium (Eq. 7). It falls to zero at K* (the MIC threshold, a transcritical bifurcation); beyond it the population is eliminated.'],
['egcg','Preparation dose series','log10 CFU/mL','Full-model trajectories for 0, 0.25, 0.5, 1 and 2 times your chosen preparation dose, at your antibiotic dose, delay and stability.'],
['delay','Delay scan','excess kill at read time (log10)','Excess kill at the read time for antibiotic delays from 0 up to about three onset times after the preparation, using the full model.']];
function chartSpecs(r){const P=r.P,R=r.R,Z=r.Z,n=r.n,dt=r.dt,ix=[];for(let i=0;i<=n;i+=10)ix.push(i);const tt=ix.map(i=>i*dt),g=(Q,k)=>ix.map(i=>Q[k][i]),L=Q=>ix.map(i=>lg(Q,i)),lf=Math.log10(1/P.Om),T=P.T,nA=P.nameA,nX=P.nameX;
 const top=Math.max(...L(Z),...L(R))+0.3,pop=[{x:tt,y:L(Z),c:COL.nul,dash:[6,4],l:'null (no interaction)'},{x:tt,y:L(R),c:COL.obs,w:2.4,l:'total, with interaction'},{x:tt,y:ix.map(i=>Math.log10(Math.max(R.S[i],1e-300))),c:COL.s,w:1.2,l:'replicating S'},{x:tt,y:ix.map(i=>Math.log10(Math.max(R.P[i],1e-300))),c:COL.p,w:1.2,l:'tolerant P'}];
 r.reps.forEach((q,i)=>pop.push({x:q.t,y:q.y,c:COL.obs,a:0.3,w:1,l:i?'':'stochastic'}));
 const pal=['#6b7280','#0f766e','#6d28d9','#c2410c','#0369a1'],egS=[{x:tt,y:L(Z),c:'#111',dash:[6,4],l:'null'}].concat(r.doses.map((e,i)=>({x:tt,y:e.y,c:pal[i],w:1.8,l:f(e.x)+' mg/L'})));
 const D={
 pop:{s:pop,o:{xmax:T,ymin:lf-1,ymax:top,hl:[{y:lf,l:'1 cell per well'}]}},
 eng:{s:[{x:tt,y:g(R,'e'),c:COL.obs,w:2.2}],o:{xmax:T,ymin:0,ymax:1.05,vl:P.x0>0?[{x:r.tpe,l:'peak'}]:[]}},
 phi:{s:[{x:tt,y:ix.map(i=>Math.exp(P.phi*R.e[i])),c:COL.obs,w:2.2}],o:{xmax:T,ymin:Math.min(1,Math.exp(P.phi))*0.98}},
 haz:{s:[{x:tt,y:g(Z,'K'),c:COL.nul,dash:[6,4],l:'null'},{x:tt,y:g(R,'K'),c:COL.obs,w:2.2,l:'with interaction'}],o:{xmax:T,ymin:0,hl:[{y:r.Ks,l:'K*'}]}},
 dec:{s:[{x:tt,y:g(Z,'K'),c:COL.nul,l:'none'},{x:tt,y:ix.map(i=>r.Kp[i]),c:'#c2410c',l:'potency only'},{x:tt,y:ix.map(i=>r.Ke[i]),c:'#d97706',l:'efficacy only'},{x:tt,y:g(R,'K'),c:'#6d28d9',w:2.2,l:'both'}],o:{xmax:T,ymin:0,hl:[{y:r.Ks,l:'K*'}]}},
 ek:{s:[{x:tt,y:ix.map(i=>r.ek[i]/L10),c:COL.obs,w:2.2}],o:{xmax:T,ymin:0,ymax:Math.max(r.mx/L10*1.08,2.3),hl:[{y:2,l:'2 log10'}]}},
 conc:{s:[{x:tt,y:g(R,'a'),c:COL.a,w:2,l:nA},{x:tt,y:g(R,'x'),c:COL.x,w:2,l:nX}],o:{xmax:T,ymin:0}},
 dose:{s:[{x:r.doseCurve.map(q=>q[0]),y:r.doseCurve.map(q=>q[1]),c:COL.obs,w:2.2}],o:{xl:'preparation concentration (mg/L)',xmin:r.xlo,xmax:r.xhi,xlog:true,ymin:0,ymax:1.05,vl:P.x0>0&&P.x0>=r.xlo&&P.x0<=r.xhi?[{x:P.x0,l:'chosen'}]:[]}},
 bif:{s:[{x:r.bif.map(q=>q[0]),y:r.bif.map(q=>q[1]),c:COL.obs,w:2.2}],o:{xmin:0,xmax:1.25*r.Ks,ymin:0,ymax:1.05,xl:'constant loss hazard K (1/h)',vl:[{x:r.Ks,l:'K*'}]}},
 egcg:{s:egS,o:{xmax:T,ymin:lf-1,ymax:top}},
 delay:{s:[{x:r.delay.map(q=>q.d),y:r.delay.map(q=>q.ek),c:COL.obs,w:2,pts:1}],o:{xmin:0,xmax:r.dmax,xl:'delay of the antibiotic after the preparation (h)',vl:P.tb>=0&&P.tb<=r.dmax?[{x:P.tb,l:'chosen'}]:[]}}};
 return CHARTS.map(c=>({id:c[0],title:c[1],yl:c[2],cap:c[3],s:D[c[0]].s,o:D[c[0]].o}));}
function drawCharts(r){chartSpecs(r).forEach(c=>{const cv=document.getElementById('cv-'+c.id);if(cv)plot(cv,c.s,Object.assign({yl:c.yl},c.o));});}
function chartImages(r){return chartSpecs(r).map(c=>{const cv=document.createElement('canvas');plot(cv,c.s,Object.assign({yl:c.yl,w:900,h:420},c.o));return{id:c.id,title:c.title,cap:c.cap,png:cv.toDataURL('image/png')};});}

const PAL8=['#0f766e','#c2410c','#6d28d9','#0369a1','#b45309','#be185d','#4d7c0f','#475569'];
const ECH=[['fit','Time-kill data and fitted model','log10 CFU/mL','Points are your counts (hollow points are below the detection limit and drawn at the limit); lines are the fitted mean-field model for each condition. The model is not meaningful below about ten cells per well.'],
['res','Residuals','observed minus fitted (log10)','Differences between your counts and the fitted model. A pattern against time suggests that the model, or the fixed basic values, do not describe the data.'],
['pot','Potency against preparation concentration','potency factor at steady engagement','Fitted potency factor exp(phi x e) at steady engagement; points are checkerboard MIC shifts (MIC alone divided by MIC with preparation) when entered.']];
function estSpecs(est,data,cb,thr){const fit=[],res=[];let Tm=0;
 data.conds.forEach((c,i)=>{const col=PAL8[i%8];Tm=Math.max(Tm,c.Tmax);fit.push({x:est.curves[i].t,y:est.curves[i].y,c:col,w:1.8,l:c.name.length>26?c.name.slice(0,24)+'..':c.name});
  fit.push({x:est.pts[i].map(p=>p.t),y:est.pts[i].map(p=>p.y),c:col,nol:true});const q=est.pts[i].filter(p=>p.cens);if(q.length)fit.push({x:q.map(p=>p.t),y:q.map(p=>p.y),c:'#fff',nol:true,hollow:true,r:4});
  res.push({x:est.pts[i].filter(p=>!p.skip&&!p.cens).map(p=>p.t),y:est.pts[i].filter(p=>!p.skip&&!p.cens).map(p=>p.y-p.fit),c:col,nol:true,l:c.name.length>26?c.name.slice(0,24)+'..':c.name});});
 const xs=data.conds.map(c=>c.x).filter(x=>x>0),pts=cb&&cb.pts?cb.pts:[],all=xs.concat(pts.map(p=>p.x)),lo=Math.min(...all)/5,hi=Math.max(...all)*5,cu=[];for(let k=0;k<=80;k++){const x=lo*Math.pow(hi/lo,k/80);cu.push([x,Math.exp(est.phi*H(x,est.Ce,est.P.he))]);}
 const pot=[{x:cu.map(q=>q[0]),y:cu.map(q=>q[1]),c:COL.obs,w:2.2,l:'fitted (time-kill)'}];if(pts.length)pot.push({x:pts.map(p=>p.x),y:pts.map(p=>p.Phi),c:'#c2410c',nol:true,r:4,l:'checkerboard'});
 const D={fit:{s:fit,o:{xmax:Tm,ymin:Math.log10(1/est.P.Om)-1}},res:{s:res,o:{xmax:Tm,hl:[{y:0,l:''}]}},pot:{s:pot,o:{xl:'preparation concentration (mg/L)',xmin:lo,xmax:hi,xlog:true,ymin:Math.min(1,...pot[0].y)*0.95,vl:[{x:est.Ce,l:'Ce'}],hl:[{y:1,l:'no potentiation'},{y:thr,l:'threshold'}]}}};
 return ECH.map(c=>({id:c[0],title:c[1],yl:c[2],cap:c[3],s:D[c[0]].s,o:D[c[0]].o}));}
function designSpecs(ds){const s=[],Tm=ds.T;ds.traj.forEach((t,i)=>{const col=PAL8[i%8],nm=t.name.length>34?t.name.slice(0,32)+'..':t.name;s.push({x:t.t,y:t.y,c:col,w:1.8,l:nm});s.push({x:t.times,y:t.at,c:col,nol:true});});
 return[{id:'des',title:'Predicted trajectories and recommended sampling times',yl:'log10 CFU/mL',cap:'Model-predicted trajectories at the assumed parameter values for the recommended conditions and the controls; points mark the recommended sampling times.',s,o:{xmax:Tm}}];}
function drawSpecs(specs,prefix){specs.forEach(c=>{const cv=document.getElementById(prefix+c.id);if(cv)plot(cv,c.s,Object.assign({yl:c.yl},c.o));});}
function specImages(specs){return specs.map(c=>{const cv=document.createElement('canvas');plot(cv,c.s,Object.assign({yl:c.yl,w:900,h:420},c.o));return{id:c.id,title:c.title,cap:c.cap,png:cv.toDataURL('image/png')};});}
