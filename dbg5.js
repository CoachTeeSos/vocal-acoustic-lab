const SR=44100;
function sine(f,amp=0.3){const b=new Float32Array(4096);for(let i=0;i<4096;i++)b[i]=amp*Math.sin(2*Math.PI*f*i/SR);return b;}
function betterYin(buf,sr){
  const W=buf.length, half=Math.floor(W/2);
  const yin=new Float32Array(half);
  for(let t=1;t<half;t++){
    let sum=0; for(let i=0;i<half;i++){const d=buf[i]-buf[i+t];sum+=d*d;}
    yin[t]=sum;
  }
  // cumulative mean normalized
  let run=0; const cmnd=new Float32Array(half);
  for(let t=1;t<half;t++){run+=yin[t]; cmnd[t]=run>0?(yin[t]*t)/run:1;}
  let tau=-1; for(let t=2;t<half;t++) if(cmnd[t]<0.15){tau=t;break;}
  if(tau<0) return -1;
  let best=tau; for(let t=tau+1;t<half && cmnd[t]<0.5;t++) if(cmnd[t]<cmnd[best]) best=t;
  // parabolic on cmnd, but use absolute-difference for shift
  const s0=cmnd[best-1]||1,s1=cmnd[best],s2=cmnd[best+1]||1;
  const den=2*s1-s0-s2; const shift=den!==0?0.5*(s2-s0)/den:0;
  const refined=best+Math.max(-0.5,Math.min(0.5,shift));
  return sr/refined;
}
for(const f of [130.81,146.83,174.61,196,220,261.63,293.66,329.63,392,440,523.25,659.25,880]){const p=betterYin(sine(f),SR);console.log("BYIN",f,"->",p.toFixed(2),"cents",(1200*Math.log2(p/f)).toFixed(2));}
