"use strict";
/* Model math is unchanged from the validated version — only the rendering
   and interaction below it is new. Cross-checked against model.py in tests.py. */
const DRUGS={
  "Doxorubicin":{t:"b",pka:8.30,c:0},
  "Daunorubicin":{t:"b",pka:8.30,c:0},
  "Epirubicin":{t:"b",pka:8.1,c:0},
  "Mitoxantrone":{t:"b",pka:7.9,c:1,range:[7.6,8.2]},
  "Chlorambucil":{t:"a",pka:5.8,c:2},
  "5-Fluorouracil":{t:"a",pka:7.6,c:3}
};
const COL=["var(--s1)","var(--s2)","var(--s3)","var(--s4)"];
const COLHEX_LIGHT=["#257de0","#f47230","#00b894","#f2a600"];
const REF={pHe:7.4,pHi:7.2,RK:50,Lh:45}, RV=5;
const Rb=(k,pe,pi)=>(1+Math.pow(10,k-pi))/(1+Math.pow(10,k-pe));
const Ra=(k,pe,pi)=>(1+Math.pow(10,pi-k))/(1+Math.pow(10,pe-k));
const Rd=(d,pe,pi,k)=>{const x=DRUGS[d];const p=k==null?x.pka:k;return x.t==="b"?Rb(p,pe,pi):Ra(p,pe,pi)};
const fpH=(d,pe,pi,k)=>Rd(d,pe,pi,k)/Rd(d,REF.pHe,REF.pHi,k);
function meanExp(RK,Lh){ // closed form of the area-weighted mean over a Krogh cylinder
  const k=Math.LN2/Lh,a=RV;
  return 2/(RK*RK-a*a)*((a/k+1/(k*k))-Math.exp(-k*(RK-a))*(RK/k+1/(k*k)));
}
const FREF=meanExp(REF.RK,REF.Lh);
const fperf=(RK,Lh)=>meanExp(RK,Lh)/FREF;
const $=id=>document.getElementById(id);
const fmt=(x,d=2)=>x>=100?x.toFixed(0):x.toFixed(d);
const sel=$("drug");Object.keys(DRUGS).forEach(n=>{const o=document.createElement("option");o.value=o.textContent=n;sel.appendChild(o)});

function svgLine(pts,color,w=2){return `<polyline fill="none" stroke="${color}" stroke-width="${w}" stroke-linecap="round" stroke-linejoin="round" points="${pts.map(p=>p.join(",")).join(" ")}"/>`}

/* ---------------- distance-decay chart, with hover crosshair ---------------- */
let distGeom=null;
function renderDist(RK,Lh){
  const W=440,Ht=220,L=42,R=14,T=22,B=34;
  const x=r=>L+(r-0)/(RK-RV)*(W-L-R), y=c=>T+(1-c)*(Ht-T-B);
  let s="";
  for(let g=0;g<=4;g++){const c=g/4;s+=`<line x1="${L}" x2="${W-R}" y1="${y(c)}" y2="${y(c)}" stroke="var(--border)"/><text x="${L-6}" y="${y(c)+4}" text-anchor="end">${c.toFixed(2)}</text>`}
  const pts=[];for(let i=0;i<=80;i++){const dd=(RK-RV)*i/80;pts.push([x(dd),y(Math.exp(-Math.LN2*dd/Lh))])}
  s+=svgLine(pts.map(p=>[p[0].toFixed(1),p[1].toFixed(1)]),"var(--s1)");
  s+=`<text x="${(L+W-R)/2}" y="${Ht-6}" text-anchor="middle">Distance from vessel wall (µm), 0–${(RK-RV).toFixed(0)}</text>`;
  s+=`<text x="${L}" y="13" class="t">Relative drug concentration (1 = at vessel wall)</text>`;
  s+=`<g id="dist-hover" class="off">
        <line class="crosshair" x1="0" x2="0" y1="${T}" y2="${Ht-B}"/>
        <circle class="hover-dot" r="4" stroke="var(--s1)"/>
        <g class="tt"><rect class="tt-bg" rx="3"/><text class="tt-text" x="0" y="0"/></g>
      </g>`;
  $("chart-dist").innerHTML=s;
  distGeom={W,Ht,L,R,T,B,RK,Lh,x,y};
}
function wireDistHover(){
  const svg=$("chart-dist");
  function move(evt){
    if(!distGeom)return;
    const rect=svg.getBoundingClientRect();
    const px=(evt.clientX-rect.left)/rect.width*distGeom.W;
    const {L,R,T,Ht,B,RK,Lh,x,y}=distGeom;
    let dd=(px-L)/(distGeom.W-L-R)*(RK-RV);
    dd=Math.max(0,Math.min(RK-RV,dd));
    const conc=Math.exp(-Math.LN2*dd/Lh);
    const hx=x(dd),hy=y(conc);
    const g=svg.querySelector("#dist-hover");
    g.classList.remove("off");
    g.querySelector(".crosshair").setAttribute("x1",hx);g.querySelector(".crosshair").setAttribute("x2",hx);
    const dot=g.querySelector(".hover-dot");dot.setAttribute("cx",hx);dot.setAttribute("cy",hy);
    const label=`${dd.toFixed(0)} µm · ${conc.toFixed(2)}`;
    const text=g.querySelector(".tt-text");text.textContent=label;text.setAttribute("x",0);text.setAttribute("y",0);
    const tw=label.length*6.2+12;
    let bx=hx+8; if(bx+tw>distGeom.W-2) bx=hx-tw-8;
    let by=hy-26; if(by<T) by=hy+10;
    g.querySelector(".tt").setAttribute("transform",`translate(${bx},${by})`);
    g.querySelector(".tt-bg").setAttribute("x",0);g.querySelector(".tt-bg").setAttribute("y",-13);
    g.querySelector(".tt-bg").setAttribute("width",tw);g.querySelector(".tt-bg").setAttribute("height",20);
    text.setAttribute("x",6);text.setAttribute("y",2);
  }
  svg.addEventListener("mousemove",move);
  svg.addEventListener("mouseleave",()=>{const g=svg.querySelector("#dist-hover");if(g)g.classList.add("off")});
}

function update(){
  const d=sel.value,pe=+$("pHe").value,pi=+$("pHi").value,RK=+$("RK").value,Lh=+$("Lh").value,H=+$("H").value;
  $("v-pHe").textContent=pe.toFixed(2);$("v-pHi").textContent=pi.toFixed(2);$("v-RK").textContent=RK+" µm";$("v-Lh").textContent=Lh+" µm";$("v-H").textContent="×"+H.toFixed(2);
  const a=fpH(d,pe,pi),b=fperf(RK,Lh),M=1/(a*b);
  $("o-fph").textContent=fmt(a);$("o-fperf").textContent=fmt(b);$("o-M").textContent="×"+fmt(M);
  const v=$("verdict");
  if(M<=H){v.className="verdict ok";v.innerHTML=`<b>Within headroom.</b> M (×${fmt(M)}) is within the illustrative safety headroom (×${H.toFixed(2)}). In this scenario, dose alone could restore reference exposure.`}
  else{v.className="verdict no";v.innerHTML=`<b>Exceeds the ceiling.</b> M (×${fmt(M)}) exceeds the illustrative safety headroom (×${H.toFixed(2)}). Escalation cannot restore reference exposure here; the framework points to a different agent, formulation or route.`}
  renderDist(RK,Lh);
}
["drug","pHe","pHi","RK","Lh","H"].forEach(id=>$(id).addEventListener("input",update));

/* ---------------- f_pH-vs-pH chart, with nearest-line hover ---------------- */
let phGeom=null;
function renderPh(){
  const W=520,Ht=320,L=46,R=16,T=52,B=44,lo=Math.log10(0.08),hi=Math.log10(30);
  const x=p=>L+(p-6.3)/(7.4-6.3)*(W-L-R), y=f=>T+(1-(Math.log10(f)-lo)/(hi-lo))*(Ht-T-B);
  let s="";
  [0.125,0.25,0.5,1,2,4,8,16].forEach(f=>{s+=`<line x1="${L}" x2="${W-R}" y1="${y(f)}" y2="${y(f)}" stroke="${f===1?"var(--faint)":"var(--border)"}" ${f===1?'stroke-dasharray="4 3"':""}/><text x="${L-7}" y="${y(f)+4}" text-anchor="end">${f}</text>`});
  [6.4,6.6,6.8,7.0,7.2,7.4].forEach(p=>{s+=`<text x="${x(p)}" y="${Ht-24}" text-anchor="middle">${p.toFixed(1)}</text>`});
  s+=`<text x="${(L+W-R)/2}" y="${Ht-6}" text-anchor="middle">Tumor extracellular pH (pHi fixed at 7.2)</text>`;
  s+=`<text x="${L}" y="16" class="t">Exposure factor f_pH (log scale; 1 = reference)</text>`;
  const show=["Doxorubicin","Mitoxantrone","Chlorambucil","5-Fluorouracil"];
  const curves={};
  show.forEach(n=>{const pts=[];for(let i=0;i<=100;i++){const p=6.3+1.1*i/100;pts.push([p,x(p),y(fpH(n,p,7.2))])}
    curves[n]=pts;
    s+=svgLine(pts.map(p=>[p[1].toFixed(1),p[2].toFixed(1)]),COL[DRUGS[n].c]);
  });
  show.forEach((n,i)=>{const lx=L+6+(i%2)*230,ly=30+Math.floor(i/2)*18;s+=`<line x1="${lx}" x2="${lx+18}" y1="${ly}" y2="${ly}" stroke="${COL[DRUGS[n].c]}" stroke-width="2.5" stroke-linecap="round"/><text x="${lx+23}" y="${ly+4}" class="t">${n}</text>`});
  s+=`<g id="ph-hover" class="off"><line class="crosshair" x1="0" x2="0" y1="${T}" y2="${Ht-B}"/></g>`;
  $("chart-ph").innerHTML=s;
  phGeom={W,Ht,L,R,T,B,x,y,show,curves};
}
function wirePhHover(){
  const svg=$("chart-ph");
  function nearest(px){
    let best=null,bd=Infinity;
    phGeom.show.forEach(n=>{
      const pts=phGeom.curves[n];
      pts.forEach(p=>{const d=Math.abs(p[1]-px); if(d<bd){bd=d;best={n,p}}});
    });
    return best;
  }
  function move(evt){
    if(!phGeom)return;
    const rect=svg.getBoundingClientRect();
    const px=(evt.clientX-rect.left)/rect.width*phGeom.W;
    const g=svg.querySelector("#ph-hover");
    g.classList.remove("off");
    // clear previous dots/tooltips
    g.querySelectorAll(".hv").forEach(e=>e.remove());
    g.querySelector(".crosshair").setAttribute("x1",px);g.querySelector(".crosshair").setAttribute("x2",px);
    const pH=6.3+(px-phGeom.L)/(phGeom.W-phGeom.L-phGeom.R)*1.1;
    let ty=phGeom.T+2;
    phGeom.show.forEach(n=>{
      const f=fpH(n,Math.max(6.3,Math.min(7.4,pH)),7.2);
      const hy=phGeom.y(f);
      g.insertAdjacentHTML("beforeend",`<circle class="hv hover-dot" cx="${px}" cy="${hy}" r="3.5" stroke="${COL[DRUGS[n].c]}"/>`);
    });
    const label=`pHe ${Math.max(6.3,Math.min(7.4,pH)).toFixed(2)}`;
    const tw=label.length*6.2+12;
    let bx=px+8; if(bx+tw>phGeom.W-4) bx=px-tw-8;
    g.insertAdjacentHTML("beforeend",`<g class="hv tt" transform="translate(${bx},${phGeom.T-6})"><rect class="tt-bg" width="${tw}" height="18" y="-13" rx="3"/><text class="tt-text" x="6" y="0">${label}</text></g>`);
  }
  svg.addEventListener("mousemove",move);
  svg.addEventListener("mouseleave",()=>{const g=svg.querySelector("#ph-hover");if(g)g.classList.add("off")});
}

/* ---------------- Monte Carlo ---------------- */
function mulberry(a){return function(){a|=0;a=a+0x6D2B79F5|0;let t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296}}
$("run").addEventListener("click",()=>{
  const btn=$("run");btn.disabled=true;$("mc-status").textContent="Running 100,000 draws…";
  setTimeout(()=>{
    const rnd=mulberry(20261130),N=100000;
    const res={};Object.keys(DRUGS).forEach(n=>res[n]=new Float64Array(N));
    for(let i=0;i<N;i++){
      const pe=6.4+0.8*rnd(),pi=7.0+0.4*rnd(),RK=50+150*rnd(),Lh=40+10*rnd(),u=rnd();
      const fp=fperf(RK,Lh);
      for(const n in DRUGS){const k=DRUGS[n].range?DRUGS[n].range[0]+(DRUGS[n].range[1]-DRUGS[n].range[0])*u:null;
        res[n][i]=1/(fpH(n,pe,pi,k)*fp)}
    }
    const q=(arr,p)=>{const s=Float64Array.from(arr).sort();return s[Math.min(s.length-1,Math.floor(p*s.length))]};
    const frac=(arr,h)=>{let c=0;for(let i=0;i<arr.length;i++)if(arr[i]<=h)c++;return c/arr.length};
    const tb=$("mc-table").querySelector("tbody");tb.innerHTML="";
    Object.keys(DRUGS).forEach(n=>{const a=res[n];
      tb.insertAdjacentHTML("beforeend",`<tr><td>${n}</td><td>×${fmt(q(a,.5))}</td><td>${fmt(q(a,.05))}–${fmt(q(a,.95))}</td><td>${(100*frac(a,1.5)).toFixed(1)}%</td><td>${(100*frac(a,2)).toFixed(1)}%</td></tr>`)});
    $("mc-table").hidden=false;$("mc-status").textContent="Done — 100,000 draws.";btn.disabled=false;
  },30);
});

renderPh();
wireDistHover();
wirePhHover();
update();
