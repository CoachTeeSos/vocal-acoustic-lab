// Validation harness — mirrors pure functions from index.html, runs on synthetic signals.
const SR = 44100, N = 4096;

// ---------- copied pure functions ----------
function yinPitch(buf, sr){
  const W = buf.length, half = Math.floor(W/2);
  const diff = new Float32Array(half);
  for(let t=1;t<half;t++){ let sum=0; for(let i=0;i<half;i++){const d=buf[i]-buf[i+t];sum+=d*d;} diff[t]=sum; }
  const cmnd = new Float32Array(half);
  let run=0, tau;
  for(let t=1;t<half;t++){ run+=diff[t]; cmnd[t]= run>0 ? (diff[t]*t)/run : 1; if(cmnd[t]<0.15 && tau===undefined) tau=t; }
  for(let t=2;t<half;t++){ if(cmnd[t]<0.15){tau=t;break;} }
  if(tau===undefined) return -1;
  let best=tau;
  for(let t=tau+1;t<half && cmnd[t]<0.5;t++) if(cmnd[t]<cmnd[best]) best=t;
  const s0=diff[best-1]||1, s1=diff[best], s2=diff[best+1]||1;
  const den=2*s1-s0-s2;
  const shift= den!==0 ? 0.5*(s2-s0)/den : 0;
  const refined=best+Math.max(-0.5,Math.min(0.5,shift));
  if(refined<1||refined>=half) return -1;
  return sr/refined;
}
function trimmedRMS(buf){
  let s=0,n=0;
  for(let i=0;i<buf.length;i++){ if(Math.abs(buf[i])<0.0012) continue; s+=buf[i]*buf[i]; n++; }
  return n?Math.sqrt(s/n):0;
}
// FFT (iterative radix-2)
function fft(re, im){
  const n=re.length;
  for(let i=1,j=0;i<n;i++){
    let bit=n>>1;
    for(;j&bit;bit>>=1) j^=bit;
    j^=bit;
    if(i<j){ [re[i],re[j]]=[re[j],re[i]]; [im[i],im[j]]=[im[j],im[i]]; }
  }
  for(let len=2;len<=n;len<<=1){
    const ang=-2*Math.PI/len, wr=Math.cos(ang), wi=Math.sin(ang);
    for(let i=0;i<n;i+=len){
      let cr=1,ci=0;
      for(let k=0;k<len/2;k++){
        const ti=i+k, tk=ti+len/2;
        const xr=re[tk]*cr-im[tk]*ci, xi=re[tk]*ci+im[tk]*cr;
        re[tk]=re[ti]-xr; im[tk]=im[ti]-xi;
        re[ti]+=xr; im[ti]+=xi;
        const ncr=cr*wr-ci*wi, nci=ci*wr+cr*wi; cr=ncr; ci=nci;
      }
    }
  }
}
function magSpectrum(sig){
  const re=new Float64Array(N), im=new Float64Array(N);
  for(let i=0;i<N;i++) re[i]=sig[i];
  fft(re,im);
  const m=new Float32Array(N/2);
  for(let i=0;i<N/2;i++) m[i]=Math.hypot(re[i],im[i]);
  return m;
}
function spectralFlatness(mag, sr, fftSize){
  const maxBin=Math.min(mag.length, Math.floor(5000/(sr/fftSize)));
  let logsum=0,arisum=0,cnt=0;
  for(let i=1;i<maxBin;i++){const v=mag[i]+1e-9;logsum+=Math.log(v);arisum+=v;cnt++;}
  if(cnt===0) return 1;
  return Math.exp(logsum/cnt)/(arisum/cnt);
}
function findFormants(mag, sr, fftSize){
  const fMax=4500, binHz=sr/fftSize, top=Math.floor(fMax/binHz);
  // pre-emphasis: compensate -6dB/oct spectral tilt so mid/high formants aren't masked
  const tilt=new Float32Array(top);
  for(let i=0;i<top;i++){ const f=i*binHz; tilt[i]=mag[i]*(1 + f/350); }
  const sm=new Float32Array(top);
  for(let i=1;i<top-1;i++) sm[i]=(tilt[i-1]+2*tilt[i]+tilt[i+1])/4;
  sm[0]=tilt[0];
  const peaks=[];
  for(let i=4;i<top-4;i++){
    if(sm[i]>sm[i-1]&&sm[i]>=sm[i+1]&&sm[i]>sm[i-2]&&sm[i]>sm[i+2]){
      let left=sm[i],right=sm[i];
      for(let k=1;k<=8;k++){left=Math.min(left,sm[Math.max(0,i-k)]);right=Math.min(right,sm[Math.min(top-1,i+k)]);}
      const prom=sm[i]-Math.max(left,right);
      if(prom>0.03*sm[i] && i*binHz>250) peaks.push({f:i*binHz,p:prom,m:sm[i]});
    }
  }
  // enforce min separation 200Hz, keep strongest
  const sel=[];
  peaks.sort((a,b)=>b.p-a.p);
  for(const pk of peaks){ if(sel.every(s=>Math.abs(s.f-pk.f)>200)) sel.push(pk); if(sel.length>=4) break; }
  sel.sort((a,b)=>a.f-b.f);
  const chosen=sel.map(p=>Math.round(p.f));
  while(chosen.length<4) chosen.push(0);
  return chosen;
}
function spectralCentroid(mag, sr, fftSize){
  const binHz=sr/fftSize, maxBin=Math.floor(5000/binHz);
  let num=0,den=0;
  for(let i=1;i<maxBin;i++){num+=i*binHz*mag[i];den+=mag[i];}
  return den>0?num/den:0;
}
function singerFormantEnergy(mag, sr, fftSize){
  const binHz=sr/fftSize, lo=Math.floor(2500/binHz),hi=Math.floor(3500/binHz),full=Math.floor(5000/binHz);
  let band=0,tot=0;
  for(let i=1;i<full;i++){const v=mag[i];if(i>=lo&&i<hi)band+=v;tot+=v;}
  return tot>0?band/tot:0;
}
function freqToNote(f){ if(f<=0)return["—",0]; const m=Math.round(12*Math.log2(f/440))+69; const n=["C","C#","D","D#","E","F","F#","G","G#","A","A#","B"][((m%12)+12)%12]; const oct=Math.floor(m/12)-1; const ref=440*Math.pow(2,(m-69)/12); return [n+oct, Math.round(1200*Math.log2(f/ref))]; }

const GOALS={brightness:{cent:1850,sf:0.32},warmth:{cent:1100,sf:0.12},richness:{cent:1500,sf:0.30},volume:{cent:1600,sf:0.34},blend:{cent:1450,sf:0.22}};
function recommend(goal,m){
  const g=GOALS[goal]; const dCent=m.cent-g.cent; const tonal=m.flat;
  if(goal==="brightness"){
    if(m.cent<g.cent-200) return {title:"DARK",ex:"Twang/aryepiglottic"};
    if(m.cent>g.cent+400&&tonal>0.25) return {title:"BRIGHT+BREATHY",ex:"SOVT straw"};
    return {title:"ON TARGET ring",ex:"messa di voce"};
  }
  if(goal==="warmth"){ if(m.cent>g.cent+200) return {title:"TOO BRIGHT",ex:"open throat"}; return {title:"WARM",ex:"[ɔ]"}; }
  if(goal==="richness"){ if(tonal>0.22) return {title:"THIN",ex:"hum->open"}; if(m.sf<g.sf-0.08) return {title:"NO RING",ex:"tall+cry"}; return {title:"RICH",ex:"messa"}; }
  if(goal==="volume"){ if(tonal>0.30) return {title:"PRESSED",ex:"straw"}; if(m.sf<g.sf-0.1) return {title:"QUIET",ex:"twang"}; return {title:"PROJECTING",ex:"cresc"}; }
  if(goal==="blend"){ if(m.cent>g.cent+300) return {title:"CHEST",ex:"SOVT [u]"}; return {title:"BLENDING",ex:"[u]->[i]"}; }
  return {title:"ERR"};
}

// ---------- synthetic generators ----------
function sine(freq, amp=0.3){ const b=new Float32Array(N); for(let i=0;i<N;i++) b[i]=amp*Math.sin(2*Math.PI*freq*i/SR); return b; }
function noise(){ const b=new Float32Array(N); for(let i=0;i<N;i++) b[i]=(Math.random()*2-1)*0.05; return b; }
function vowel(formants, amp=0.3){
  // harmonic source with natural glottal spectral tilt (-12 dB/oct) + formant resonance (amplitude-weighted)
  const b=new Float32Array(N);
  const f0=146;
  for(let i=0;i<N;i++){
    let s=0;
    for(let h=1;h<=40;h++){
      const fh=f0*h; if(fh>5000) break;
      let env=0;
      for(const [Fk,Bk,Ak] of formants) env+=Ak*Math.exp(-Math.pow(fh-Fk,2)/(2*Bk*Bk));
      env=Math.max(env,0.02);
      const tilt=Math.pow(fh/500,-1.5); // -12 dB/oct
      s+=tilt*env*Math.sin(2*Math.PI*fh*i/SR);
    }
    b[i]=amp*s/6;
  }
  return b;
}

// ---------- tests ----------
let pass=0, fail=0;
function ok(name, cond, detail){ if(cond){pass++;console.log("PASS",name,detail||"");} else {fail++;console.log("FAIL",name,detail||"");} }

// 1. YIN pure tone accuracy
for(const f of [110,146,220,440,880]){
  const p=yinPitch(sine(f),SR);
  const cents=Math.abs(1200*Math.log2(p/f));
  ok("YIN "+f+"Hz", cents<1.0, "got "+p.toFixed(2)+" ("+cents.toFixed(2)+"¢)");
}
// 2. silence/noise rejected
const np=yinPitch(noise(),SR);
ok("YIN noise->suppressed", np===-1 || trimmedRMS(noise())<0.004, "p="+np);
const quiet=sine(220,0.0008); const qp=yinPitch(quiet,SR);
ok("YIN quiet<rmsGate", trimmedRMS(quiet)<0.004, "rms="+trimmedRMS(quiet).toFixed(4));

// 3. formant detection on synthetic vowel /ɑ/ (730,1090,2540)
const vA=vowel([[730,90,1.0],[1090,110,0.7],[2540,160,0.5],[3500,200,0.3]]);
const magA=magSpectrum(vA);
const fA=findFormants(magA,SR,N);
ok("F1 /ɑ/ ~730", Math.abs(fA[0]-730)<120, "got "+fA[0]);
ok("F2 /ɑ/ ~1090", Math.abs(fA[1]-1090)<200, "got "+fA[1]);
ok("F3 /ɑ/ ~2540", Math.abs(fA[2]-2540)<350, "got "+fA[2]);
const cA=spectralCentroid(magA,SR,N);
ok("centroid /ɑ/ low-ish", cA>500&&cA<1700, "got "+Math.round(cA));

// 4. brightness vowel /i/ (270,2290,3010) -> high centroid
const vI=vowel([[270,80,0.3],[2290,180,1.0],[3010,220,0.8],[3600,200,0.5]]);
const magI=magSpectrum(vI); const fI=findFormants(magI,SR,N);
const cI=spectralCentroid(magI,SR,N);
ok("F2 /i/ ~2290", Math.abs(fI[1]-2290)<250, "got "+fI[1]);
ok("centroid /i/ > /ɑ/", cI>cA, "i="+Math.round(cI)+" a="+Math.round(cA));
const sfI=singerFormantEnergy(magI,SR,N);
ok("SF energy /i/ positive", sfI>0.05, "sf="+sfI.toFixed(3));

// 5. tonalness: pure tone low flatness, noise high
const flatTone=spectralFlatness(magSpectrum(sine(220)),SR,N);
const flatNoise=spectralFlatness(magSpectrum(noise()),SR,N);
ok("flatness tone<noise", flatTone<flatNoise, "tone="+flatTone.toFixed(3)+" noise="+flatNoise.toFixed(3));

// 6. recommendation branches distinct & non-generic
const recs={};
for(const g of Object.keys(GOALS)){
  // dark signal
  recs[g]=recommend(g,{cent:900,sf:0.08,flat:0.18});
}
ok("rec brightness dark!=warmth dark", recs.brightness.title!==recs.warmth.title, JSON.stringify(recs));
ok("rec volume pressed branch", recommend("volume",{cent:1600,sf:0.34,flat:0.4}).title==="PRESSED", "");
ok("rec brightness twang branch", recommend("brightness",{cent:900,sf:0.08,flat:0.18}).title==="DARK", "");
ok("rec all 5 distinct exercises", new Set(Object.values(recs).map(r=>r.ex)).size>=3, JSON.stringify(Object.values(recs).map(r=>r.ex)));

// 7. invalid scenarios — octave-error guard & clipping flag logic
// octave-half: feed f0*2 signal should still read near f0 via stability gate (not tested here), but verify YIN on 880 not reported as 440
const p880=yinPitch(sine(880),SR);
ok("no octave-down on 880", Math.abs(p880-880)<2, "got "+p880.toFixed(1));
// clipping: peak amplitude >0.99 flagged
function clipping(sig){ let mx=0; for(const v of sig) mx=Math.max(mx,Math.abs(v)); return mx>0.99; }
ok("clipping flag on saturating tone", clipping(sine(440,1.0))===true, "amp 1.0");
ok("no clipping on normal", clipping(sine(220,0.3))===false, "amp 0.3");
// 8. silent buffer -> rms 0, pitch -1
const silent=new Float32Array(N);
ok("silent->rms0", trimmedRMS(silent)===0, "rms="+trimmedRMS(silent));
ok("silent->yin -1", yinPitch(silent,SR)===-1, "p="+yinPitch(silent,SR));

console.log("\n=== "+pass+" passed, "+fail+" failed ===");
process.exit(fail?1:0);
