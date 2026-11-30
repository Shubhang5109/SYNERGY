/* SYNERGY model engine: implements Eqs. 3-12, 28-29 and Eq. 34 of the manuscript. */

'use strict';
const f=v=>Number.isFinite(v)?String(Math.abs(v)>=1e5||(Math.abs(v)<1e-3&&v!==0)?v.toExponential(3):+v.toPrecision(4)):'—';
const H=(u,C,h)=>u<=0?0:1/(1+Math.pow(C/u,h));
function Kstar(P){const g=P.g0,r=P.rho,z=P.zeta;if(z<=0)return g;const b=r+z*P.sg-z*g,d=Math.sqrt(b*b+4*z*g*r);return b>=0?2*g*r/(b+d):(d-b)/(2*z);}
const G=(P,K)=>K+P.sg*P.zeta*K/(P.rho+P.zeta*K);
function domEig(P,K){const a=P.g0-K-P.sg,d=-P.rho-P.zeta*K,tr=a+d,det=a*d-P.sg*P.rho;return(tr+Math.sqrt(tr*tr-4*det))/2;}
function haz(P,a,x,e,phi,th,fR){const oA=H(a*Math.exp(phi*e),P.CA*fR,P.hA),oX=H(x,P.CX,P.hX);return(P.kA*oA+P.kX*oX)*(1+(th-1)*e*oA);}
const Wstep=(W,b,be,dt)=>Math.abs(be)<1e-12?W+b*dt:(W-b/be)*Math.exp(-be*dt)+b/be;
function sim(P,phi,th,dtv){
 const dt=dtv||0.005,n=Math.round(P.T/dt),R={n,dt};['S','P','e','K','a','x'].forEach(k=>R[k]=new Float64Array(n+1));
 const F=(t,y)=>{const a=t>=P.tA-1e-9?P.a0*Math.exp(-P.la*(t-P.tA)):0,x=t>=P.tX-1e-9?P.x0*Math.exp(-P.lx*(t-P.tX)):0,K=haz(P,a,x,y[2],phi,th,1),g=P.g0*Math.max(0,1-(y[0]+y[1])/P.Kc);
  return[(g-K-P.sg)*y[0]+P.rho*y[1],P.sg*y[0]-(P.rho+P.zeta*K)*y[1],(H(x,P.Ce,P.he)-y[2])/P.tau,K,a,x];};
 let y=[P.N0,0,0];
 for(let i=0;i<=n;i++){const t=i*dt,k1=F(t,y);R.S[i]=y[0];R.P[i]=y[1];R.e[i]=y[2];R.K[i]=k1[3];R.a[i]=k1[4];R.x[i]=k1[5];if(i===n)break;
  const k2=F(t+dt/2,y.map((v,j)=>v+dt/2*k1[j])),k3=F(t+dt/2,y.map((v,j)=>v+dt/2*k2[j])),k4=F(t+dt,y.map((v,j)=>v+dt*k3[j]));
  y=y.map((v,j)=>Math.max(0,v+dt/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j])));}
 return R;}
function engage(Q,x0,lx,T,dt){const n=Math.round(T/dt),E=new Float64Array(n+1),fn=(t,e)=>(H(x0*Math.exp(-lx*t),Q.Ce,Q.he)-e)/Q.tau;let e=0;
 for(let i=0;i<n;i++){E[i]=e;const t=i*dt,k1=fn(t,e),k2=fn(t+dt/2,e+dt/2*k1),k3=fn(t+dt/2,e+dt/2*k2),k4=fn(t+dt,e+dt*k3);e+=dt/6*(k1+2*k2+2*k3+k4);}
 E[n]=e;return E;}
function resist(P,R,phi,th){const n=R.n,dt=R.dt,b=P.g0*(1-P.cR),D=new Float64Array(n+1),m=i=>P.mu*P.g0*Math.max(0,1-(R.S[i]+R.P[i])/P.Kc)*R.S[i]*P.Om;
 for(let i=0;i<=n;i++)D[i]=haz(P,R.a[i],R.x[i],R.e[i],P.chi*phi,th,P.fR);
 let W=1,pr=m(n),L=0;for(let i=n;i>0;i--){W=Wstep(W,b,b-(D[i]+D[i-1])/2,dt);const q=m(i-1)/W;L+=0.5*dt*(pr+q);pr=q;}return L;}
function stoch(P,R,seed){let a=seed>>>0;const u=()=>{let t=a+=0x6D2B79F5;t=Math.imul(t^t>>>15,t|1);t^=t+Math.imul(t^t>>>7,t|61);return((t^t>>>14)>>>0)/4294967296;};
 const po=l=>{if(l<=0)return 0;if(l<30){const L=Math.exp(-l);let k=0,p=1;do{k++;p*=u();}while(p>L);return k-1;}const z=Math.sqrt(-2*Math.log(u()+1e-300))*Math.cos(6.283185307179586*u());return Math.max(0,Math.round(l+Math.sqrt(l)*z));};
 let nS=Math.max(1,Math.round(P.N0*P.Om)),nP=0;const dt=0.01,m=Math.floor(R.n/2),t=[],y=[];
 for(let k=0;k<=m;k++){if(k%10===0){t.push(k*dt);y.push(Math.log10((nS+nP)/P.Om));}if(k===m)break;
  const K=R.K[2*k],g=P.g0*Math.max(0,1-(nS+nP)/P.Om/P.Kc),r1=po(g*nS*dt),r2=po(K*nS*dt),r3=po(P.sg*nS*dt),r4=po(P.rho*nP*dt),r5=po(P.zeta*K*nP*dt);
  nS=Math.max(0,nS+r1-r2-r3+r4);nP=Math.max(0,nP+r3-r4-r5);}
 return{t,y,ext:nS+nP===0};}
function benchChecks(){const o=[];
 let E=engage({Ce:1e6,he:1,tau:3},1,0.1,60,0.005),k=0;E.forEach((v,i)=>{if(v>E[k])k=i;});const ts=3*Math.log(0.3)/(0.3-1);
 o.push(['Prop. 16: numerical engagement peak equals t* (τ=3 h, λx=0.1 h⁻¹; manuscript value 5.16 h)',Math.abs(k*0.005-ts)<0.011,`numerical ${f(k*0.005)} h, Eq. 34 ${f(ts)} h`]);
 E=engage({Ce:10,he:2,tau:3},20,0.1,400,0.01);let s=0;E.forEach(v=>s+=v);s=0.01*(s-(E[0]+E[E.length-1])/2);const cf=Math.log(5)/0.2;
 o.push(['Prop. 9: AUEC by integration equals Eq. 18 (x₀=20, Cₑ=10, hₑ=2, λx=0.1)',Math.abs(s-cf)/cf<1e-4,`numerical ${f(s)}, Eq. 18 ${f(cf)}`]);
 let W=1;for(let i=0;i<6000;i++)W=Wstep(W,1,0.6,0.01);
 o.push(['Prop. 13: constant rates give lineage survival 1 − d/b (b=1, d=0.4)',Math.abs(1/W-0.6)<1e-9,`p = ${f(1/W)}, 1 − d/b = 0.6`]);return o;}
let BENCH=null;
function checks(P){const Ks=Kstar(P),o=[],Gs=G(P,Ks);
 o.push(['Theorem 1(i): 𝒢(𝒦*) = g₀ for the current strain',Math.abs(Gs-P.g0)<1e-9*Math.max(1,P.g0),`𝒢(𝒦*) = ${f(Gs)}, g₀ = ${f(P.g0)}`]);
 const r0=domEig(P,Ks),ra=domEig(P,0.9*Ks),rb=domEig(P,1.1*Ks);
 o.push(['Lemmas S1–S2: dominant eigenvalue is 0 at 𝒦* and changes sign across it',Math.abs(r0)<1e-9*Math.max(1,P.g0)&&ra>0&&rb<0,`r(0.9𝒦*) = ${f(ra)}, r(𝒦*) = ${f(r0)}, r(1.1𝒦*) = ${f(rb)}`]);
 const K=0.3*Ks,Nd=P.Kc*(1-G(P,K)/P.g0),ra2=P.sg/(P.rho+P.zeta*K),Sd=Nd/(1+ra2),Pd=ra2*Sd,gd=P.g0*(1-Nd/P.Kc),res=Math.abs((gd-K-P.sg)*Sd+P.rho*Pd)+Math.abs(P.sg*Sd-(P.rho+P.zeta*K)*Pd);
 o.push(['Theorem 1(iii): positive equilibrium of Eq. 7 satisfies Eq. 3 (𝒦 = 0.3𝒦*)',res<1e-9*Math.max(1,P.g0*Nd),`N† = ${f(Nd)} cells/mL, residual ${f(res)}`]);
 return o.concat(BENCH||(BENCH=benchChecks()));}
