const SR=44100;
function sine(f,amp=0.3){const b=new Float32Array(4096);for(let i=0;i<4096;i++)b[i]=amp*Math.sin(2*Math.PI*f*i/SR);return b;}
// ACF with parabolic
function acfPitch(buf,sr){const W=buf.length;const half=Math.floor(W/2);const acf=new Float32Array(half+1);for(let t=0;t<=half;t++){let s=0;for(let i=0;i<W-t;i++)s+=buf[i]*buf[i+t];acf[t]=s;}let tau=1;for(let t=2;t<half;t++){if(acf[t]>acf[tau])tau=t;}const s0=acf[tau-1],s1=acf[tau],s2=acf[tau+1];const den=2*s1-s0-s2;const shift=den!==0?0.5*(s2-s0)/den:0;const refined=tau+Math.max(-0.5,Math.min(0.5,shift));return sr/refined;}
for(const f of [130.81,146.83,174.61,196,220,261.63,293.66,329.63,392,440,523.25,659.25,880]){const p=acfPitch(sine(f),SR);console.log("ACF",f,"->",p.toFixed(2),"cents",(1200*Math.log2(p/f)).toFixed(2));}
