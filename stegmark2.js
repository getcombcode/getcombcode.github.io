/* Comb Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit. See LICENSE.md. No warranty.
   Camera-readable hidden mark: encoder and reader. A 128x128 tile (sync pattern + 6 shifted-pattern symbols, 4 data bytes + 2 parity bytes)
   is repeated over a 1024x768 picture at a very low strength. The reader straightens the photo, locks to the sync pattern, averages all tiles and reads the symbols. */
(function(root){'use strict';
var S1=(typeof process!=='undefined'&&+process.env.S1)||2,S2=(typeof process!=='undefined'&&+process.env.S2)||12,FL=(typeof process!=='undefined'&&process.env.FL!==undefined&&+process.env.FL)||.3,W=1024,H=768,T=128,GMAX=35,KS=[4,6,8,12,16,24,32],G=7,K=4,GRID=16,SP=8,SEARCH=12,LAM_LO=(typeof process!=='undefined'&&+process.env.LAMLO)||7,LAM_HI=(typeof process!=='undefined'&&+process.env.LAMHI)||16,SEED=20260602;
// ---------- random + FFT
function mulberry32(a){return function(){a|=0;a=a+0x6D2B79F5|0;var t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296}}
function gauss(r){var u=1-r(),v=r();return Math.sqrt(-2*Math.log(u))*Math.cos(6.283185307179586*v)}
var COS=new Float64Array(T/2),SIN=new Float64Array(T/2),REV=new Uint16Array(T);
(function(){for(var i=0;i<T/2;i++){COS[i]=Math.cos(2*Math.PI*i/T);SIN[i]=Math.sin(2*Math.PI*i/T)}
 for(var j=0;j<T;j++){var r=0,x=j;for(var b=0;b<7;b++){r=(r<<1)|(x&1);x>>=1}REV[j]=r}})();
var AR=new Float64Array(T),AI=new Float64Array(T);
function fft1(re,im,off,stride,inv){var n=T,i,j,tr,ti;var ar=AR,ai=AI;
 for(i=0;i<n;i++){j=REV[i];ar[j]=re[off+i*stride];ai[j]=im[off+i*stride]}
 for(var len=2;len<=n;len<<=1){var half=len>>1,step=n/len;for(i=0;i<n;i+=len){for(j=0;j<half;j++){var wr=COS[j*step],wi=inv?SIN[j*step]:-SIN[j*step];
  var a=i+j,b=a+half;tr=ar[b]*wr-ai[b]*wi;ti=ar[b]*wi+ai[b]*wr;ar[b]=ar[a]-tr;ai[b]=ai[a]-ti;ar[a]+=tr;ai[a]+=ti}}}
 for(i=0;i<n;i++){re[off+i*stride]=ar[i];im[off+i*stride]=ai[i]}}
function fft2(re,im,inv){var y,x;for(y=0;y<T;y++)fft1(re,im,y*T,1,inv);for(x=0;x<T;x++)fft1(re,im,x,T,inv);
 if(inv){var s=1/(T*T);for(var i=0;i<T*T;i++){re[i]*=s;im[i]*=s}}}
function bandField(rng){var re=new Float64Array(T*T),im=new Float64Array(T*T),i,y,x;for(i=0;i<T*T;i++)re[i]=gauss(rng);fft2(re,im,false);
 var kmin=T/LAM_HI,kmax=T/LAM_LO;for(y=0;y<T;y++)for(x=0;x<T;x++){var fy=y<T/2?y:y-T,fx=x<T/2?x:x-T,k=Math.sqrt(fx*fx+fy*fy);if(k<kmin||k>kmax){re[y*T+x]=0;im[y*T+x]=0}}
 fft2(re,im,true);var s=0;for(i=0;i<T*T;i++)s+=re[i]*re[i];s=Math.sqrt(s/(T*T));var o=new Float32Array(T*T);for(i=0;i<T*T;i++)o[i]=re[i]/s;return o}
// ---------- GF(256) RS(6,4) evaluation code
var EXP=new Array(512),LOG=new Array(256);(function(){var x=1;for(var i=0;i<255;i++){EXP[i]=x;LOG[x]=i;x<<=1;if(x&256)x^=0x11D}for(i=255;i<512;i++)EXP[i]=EXP[i-255]})();
function gm(a,b){return a===0||b===0?0:EXP[LOG[a]+LOG[b]]}function gd(a,b){return a===0?0:EXP[(LOG[a]-LOG[b]+255)%255]}
function lag(xs,ys,x0){var s=0;for(var i=0;i<xs.length;i++){var t=ys[i];for(var j=0;j<xs.length;j++)if(j!==i)t=gm(t,gd(x0^xs[j],xs[i]^xs[j]));s^=t}return s}
var PTS=[];for(var pi=0;pi<GMAX;pi++)PTS.push(EXP[pi]);
function setK(k){K=k;G=k+3}
function rsEncode(d){var k=d.length,out=d.slice(),xs=PTS.slice(0,k);for(var j=k;j<k+3;j++)out.push(lag(xs,d,PTS[j]));return out}
// accepts if all G symbols fit one polynomial, or all but one (single wrong symbol corrected; 2 extra checks remain)
function rsDecode(syms,conf,k){var g=syms.length,i,j,best=null;
 function tryDrop(drop){var idx=[];for(i=0;i<g;i++)if(i!==drop)idx.push(i);var use=idx.slice(0,k),xs=use.map(function(q){return PTS[q]}),ys=use.map(function(q){return syms[q]}),agree=0;
  for(j=0;j<idx.length;j++)if(lag(xs,ys,PTS[idx[j]])===syms[idx[j]])agree++;
  if(agree===idx.length){var d=[];for(var m=0;m<k;m++)d.push(lag(xs,ys,PTS[m]));return d}return null}
 var d0=tryDrop(-1);if(d0)return {ok:true,agree:g,data:d0,fixed:-1};
 var order=[];for(i=0;i<g;i++)order.push(i);order.sort(function(a,b){return conf[a]-conf[b]});
 for(var q=0;q<g;q++){var dd=tryDrop(order[q]);if(dd)return {ok:true,agree:g-1,data:dd,fixed:order[q]}}
 return {ok:false,agree:0,data:null}}
var BANDS=[[7,16],[10,24]];
// ---------- scheme (deterministic from SEED)
var S=null;
function scheme(){if(S)return S;var rng=mulberry32(SEED),R=bandField(rng),B=[];for(var g=0;g<GMAX;g++)B.push(bandField(rng));
 function conjF(p){var re=new Float64Array(T*T),im=new Float64Array(T*T);for(var i=0;i<T*T;i++)re[i]=p[i];fft2(re,im,false);for(i=0;i<T*T;i++)im[i]=-im[i];return {re:re,im:im}}
 S={R:R,B:B,cR:conjF(R),cB:B.map(conjF)};return S}
function xcorr(E,cp){var re=new Float64Array(T*T),im=new Float64Array(T*T),i;for(i=0;i<T*T;i++)re[i]=E[i];fft2(re,im,false);
 for(i=0;i<T*T;i++){var a=re[i],b=im[i];re[i]=a*cp.re[i]-b*cp.im[i];im[i]=a*cp.im[i]+b*cp.re[i]}fft2(re,im,true);var o=new Float32Array(T*T);for(i=0;i<T*T;i++)o[i]=re[i];return o}

function xcorr2(E1,E2,cp){var re=new Float64Array(T*T),im=new Float64Array(T*T),i;for(i=0;i<T*T;i++){re[i]=E1[i];im[i]=E2[i]}fft2(re,im,false);
 var r2=new Float64Array(T*T),i2=new Float64Array(T*T);
 for(var y=0;y<T;y++)for(var x=0;x<T;x++){i=y*T+x;var j=((T-y)%T)*T+((T-x)%T);var ar=.5*(re[i]+re[j]),ai=.5*(im[i]-im[j]),br=.5*(im[i]+im[j]),bi=-.5*(re[i]-re[j]);
  var p1r=ar*cp.re[i]-ai*cp.im[i],p1i=ar*cp.im[i]+ai*cp.re[i],p2r=br*cp.re[i]-bi*cp.im[i],p2i=br*cp.im[i]+bi*cp.re[i];r2[i]=p1r-p2i;i2[i]=p1i+p2r}
 fft2(r2,i2,true);var o1=new Float32Array(T*T),o2=new Float32Array(T*T);for(i=0;i<T*T;i++){o1[i]=r2[i];o2[i]=i2[i]}return [o1,o2]}

function xcorrPairs(E,cps){var re=new Float64Array(T*T),im=new Float64Array(T*T),i,out=[];for(i=0;i<T*T;i++)re[i]=E[i];fft2(re,im,false);
 for(var g=0;g<cps.length;g+=2){var a=cps[g],b=cps[g+1],r2=new Float64Array(T*T),i2=new Float64Array(T*T);
  for(i=0;i<T*T;i++){var p1r=re[i]*a.re[i]-im[i]*a.im[i],p1i=re[i]*a.im[i]+im[i]*a.re[i];if(b){var p2r=re[i]*b.re[i]-im[i]*b.im[i],p2i=re[i]*b.im[i]+im[i]*b.re[i];r2[i]=p1r-p2i;i2[i]=p1i+p2r}else{r2[i]=p1r;i2[i]=p1i}}
  fft2(r2,i2,true);var o1=new Float32Array(T*T);for(i=0;i<T*T;i++)o1[i]=r2[i];out.push(o1);if(b){var o2=new Float32Array(T*T);for(i=0;i<T*T;i++)o2[i]=i2[i];out.push(o2)}}
 return out}
function tile(d4){var s=scheme(),sy=rsEncode(d4),M=new Float32Array(s.R),g,y,x;
 for(g=0;g<sy.length;g++){var dy=SP*(sy[g]>>4),dx=SP*(sy[g]&15);for(y=0;y<T;y++)for(x=0;x<T;x++)M[((y+dy)%T)*T+(x+dx)%T]+=s.B[g][y*T+x]}
 var v=0;for(var i=0;i<T*T;i++)v+=M[i]*M[i];v=Math.sqrt(v/(T*T));for(i=0;i<T*T;i++)M[i]/=v;return M}
// ---------- embed: rgba is W*H*4 (Uint8ClampedArray), modified in place
function boxBlur(a,w,h,rad){var o=new Float32Array(a.length),t=new Float32Array(a.length),x,y,s,k,n=2*rad+1;
 for(y=0;y<h;y++){s=0;for(k=-rad;k<=rad;k++)s+=a[y*w+Math.min(w-1,Math.max(0,k))];for(x=0;x<w;x++){t[y*w+x]=s/n;s+=a[y*w+Math.min(w-1,x+rad+1)]-a[y*w+Math.max(0,x-rad)]}}
 for(x=0;x<w;x++){s=0;for(k=-rad;k<=rad;k++)s+=t[Math.min(h-1,Math.max(0,k))*w+x];for(y=0;y<h;y++){o[y*w+x]=s/n;s+=t[Math.min(h-1,y+rad+1)*w+x]-t[Math.max(0,y-rad)*w+x]}}return o}
function embed(rgba,d4,amp,masked,chroma,out){var M=tile(d4),n=W*H,L=new Float32Array(n),L2=new Float32Array(n),i,y,x;
 for(i=0;i<n;i++){var v=.299*rgba[i*4]+.587*rgba[i*4+1]+.114*rgba[i*4+2];L[i]=v;L2[i]=v*v}
 var m1,m2;if(masked){m1=boxBlur(L,W,H,3);m2=boxBlur(L2,W,H,3)}
 for(y=0;y<H;y++)for(x=0;x<W;x++){i=y*W+x;var m=1;if(masked){var s=Math.sqrt(Math.max(0,m2[i]-m1[i]*m1[i])),t=(s-S1)/(S2-S1);t=t<0?0:t>1?1:t;m=FL+(1-FL)*t}
  var d=amp*m*M[(y%T)*T+(x%T)];if(out)out[i]=d;for(var c=0;c<3;c++){var dd=chroma?(c===2?d:-.129*d):d,o=Math.round(rgba[i*4+c]+dd);rgba[i*4+c]=o<0?0:o>255?255:o}}
 return rgba}
// ---------- reader
function homography(dst,src){ // maps dst points to src points; 4 correspondences, solve 8x8
 var A=[],b=[];for(var i=0;i<4;i++){var x=dst[i][0],y=dst[i][1],u=src[i][0],v=src[i][1];A.push([x,y,1,0,0,0,-u*x,-u*y]);b.push(u);A.push([0,0,0,x,y,1,-v*x,-v*y]);b.push(v)}
 return solve(A,b)}
function solve(A,b){var n=b.length,i,j,k;for(i=0;i<n;i++){var p=i;for(j=i+1;j<n;j++)if(Math.abs(A[j][i])>Math.abs(A[p][i]))p=j;var t=A[i];A[i]=A[p];A[p]=t;var tb=b[i];b[i]=b[p];b[p]=tb;
 for(j=i+1;j<n;j++){var f=A[j][i]/A[i][i];for(k=i;k<n;k++)A[j][k]-=f*A[i][k];b[j]-=f*b[i]}}
 var x=new Array(n);for(i=n-1;i>=0;i--){var s=b[i];for(j=i+1;j<n;j++)s-=A[i][j]*x[j];x[i]=s/A[i][i]}return x}
function toGray(rgba,w,h,chroma){var g=new Float32Array(w*h);if(chroma){for(var j=0;j<w*h;j++)g[j]=rgba[j*4+2]-.5*(rgba[j*4]+rgba[j*4+1]);return g}for(var i=0;i<w*h;i++)g[i]=.299*rgba[i*4]+.587*rgba[i*4+1]+.114*rgba[i*4+2];return g}
function cw(t){var a=-.5;t=Math.abs(t);return t<1?(a+2)*t*t*t-(a+3)*t*t+1:t<2?a*t*t*t-5*a*t*t+8*a*t-4*a:0}
function bil(g,w,h,x,y){if(x<1)x=1;if(y<1)y=1;if(x>w-2.001)x=w-2.001;if(y>h-2.001)y=h-2.001;var x0=x|0,y0=y|0,fx=x-x0,fy=y-y0,wx0=cw(1+fx),wx1=cw(fx),wx2=cw(1-fx),wx3=cw(2-fx),s=0,i=(y0-1)*w+x0-1,r,v;
 for(r=0;r<4;r++,i+=w){v=g[i]*wx0+g[i+1]*wx1+g[i+2]*wx2+g[i+3]*wx3;s+=v*cw(r-1-fy)}return s}
function rectify(g,w,h,corners){var hm=homography([[0,0],[W,0],[W,H],[0,H]],corners),o=new Float32Array(W*H);
 for(var y=0;y<H;y++)for(var x=0;x<W;x++){var d=hm[6]*x+hm[7]*y+1,u=(hm[0]*x+hm[1]*y+hm[2])/d,v=(hm[3]*x+hm[4]*y+hm[5])/d;o[y*W+x]=bil(g,w,h,u,v)}return o}
var KER=(function(){var s=5,r=15,k=new Float32Array(2*r+1),t=0;for(var i=-r;i<=r;i++){k[i+r]=Math.exp(-i*i/(2*s*s));t+=k[i+r]}for(i=0;i<k.length;i++)k[i]/=t;return k})();
function highpass(L){var r=15,o=new Float32Array(W*H),t=new Float32Array(W*H),x,y,k;
 for(y=0;y<H;y++)for(x=0;x<W;x++){var s=0;for(k=-r;k<=r;k++){var xx=x+k;xx=xx<0?-xx:xx>W-1?2*(W-1)-xx:xx;s+=L[y*W+xx]*KER[k+r]}t[y*W+x]=s}
 for(y=0;y<H;y++)for(x=0;x<W;x++){var s2=0;for(k=-r;k<=r;k++){var yy=y+k;yy=yy<0?-yy:yy>H-1?2*(H-1)-yy:yy;s2+=t[yy*W+x]*KER[k+r]}o[y*W+x]=L[y*W+x]-s2}return o}
var HANN=(function(){var h=new Float32Array(T);for(var i=0;i<T;i++)h[i]=.5-.5*Math.cos(2*Math.PI*i/(T-1));return h})();
function refine(Lh,iters){var s=scheme(),th=H/T,tw=W/T,it;
 for(it=0;it<iters;it++){var pts=[],dsp=[],wts=[],i,j,y,x;
  var CC=[];for(var ti2=0;ti2<th*tw;ti2+=2){var Ba=[],Bb=[];for(var half=0;half<2;half++){var tt=ti2+half,B=new Float32Array(T*T);if(tt<th*tw){var ii=(tt/tw)|0,jj=tt%tw;for(y=0;y<T;y++)for(x=0;x<T;x++)B[y*T+x]=Lh[(ii*T+y)*W+jj*T+x]*HANN[y]*HANN[x]}(half?Bb:Ba).push(B)}
   var pr=xcorr2(Ba[0],Bb[0],s.cR);CC.push(pr[0]);CC.push(pr[1])}
  for(i=0;i<th;i++)for(j=0;j<tw;j++){
   var c=CC[i*tw+j],mean=0,sd=0,best=-1e30,bk=0,bl=0;for(y=0;y<T*T;y++)mean+=c[y];mean/=T*T;for(y=0;y<T*T;y++)sd+=(c[y]-mean)*(c[y]-mean);sd=Math.sqrt(sd/(T*T))+1e-6;
   for(var dy=-SEARCH;dy<=SEARCH;dy++)for(var dx=-SEARCH;dx<=SEARCH;dx++){var v=c[((dy+T)%T)*T+(dx+T)%T];if(v>best){best=v;bk=dy;bl=dx}}
   function at(a,b){return c[((a+T)%T)*T+(b+T)%T]}
   var m=at(bk,bl),sy=bk,sx=bl,dd=at(bk-1,bl)-2*m+at(bk+1,bl);if(dd!==0)sy+=.5*(at(bk-1,bl)-at(bk+1,bl))/dd;dd=at(bk,bl-1)-2*m+at(bk,bl+1);if(dd!==0)sx+=.5*(at(bk,bl-1)-at(bk,bl+1))/dd;
   pts.push([j*T+T/2,i*T+T/2]);dsp.push([sx,sy]);wts.push(best/sd)}
  var keep=pts.map(function(){return 1}),A=null,r;
  for(r=0;r<3;r++){var N=[[0,0,0],[0,0,0],[0,0,0]],b0=[0,0,0],b1=[0,0,0];
   pts.forEach(function(p,q){var w=Math.max(0,wts[q])*keep[q],v=[p[0],p[1],1];for(var a=0;a<3;a++){for(var b=0;b<3;b++)N[a][b]+=w*v[a]*v[b];b0[a]+=w*v[a]*dsp[q][0];b1[a]+=w*v[a]*dsp[q][1]}});
   N[0][0]+=1e-6;N[1][1]+=1e-6;N[2][2]+=1e-6;var cx=solve(N.map(function(z){return z.slice()}),b0.slice()),cy=solve(N.map(function(z){return z.slice()}),b1.slice());A=[cx,cy];
   var res=pts.map(function(p,q){var ex=cx[0]*p[0]+cx[1]*p[1]+cx[2]-dsp[q][0],ey=cy[0]*p[0]+cy[1]*p[1]+cy[2]-dsp[q][1];return Math.sqrt(ex*ex+ey*ey)});
   var act=res.filter(function(_,q){return keep[q]}).sort(function(a,b){return a-b}),med=act[act.length>>1];keep=res.map(function(v){return v<Math.max(1.5,2.5*med)?1:0})}
  var o=new Float32Array(W*H);for(y=0;y<H;y++)for(x=0;x<W;x++){var sx2=x+A[0][0]*x+A[0][1]*y+A[0][2],sy2=y+A[1][0]*x+A[1][1]*y+A[1][2];o[y*W+x]=bil(Lh,W,H,sx2,sy2)}Lh=o}
 return Lh}
function fold(Lh,Wt){if(Wt){var th2=H/T,tw2=W/T,E2=new Float32Array(T*T),S2=new Float32Array(T*T),i2,j2,y2,x2;for(i2=0;i2<th2;i2++)for(j2=0;j2<tw2;j2++)for(y2=0;y2<T;y2++)for(x2=0;x2<T;x2++){var q=(i2*T+y2)*W+j2*T+x2,w3=Wt[q];E2[y2*T+x2]+=w3*Lh[q];S2[y2*T+x2]+=w3}
 for(i2=0;i2<T*T;i2++)E2[i2]=E2[i2]/(S2[i2]+1e-9);return E2}
 var th=H/T,tw=W/T,E=new Float32Array(T*T),i,j,y,x;var th=H/T,tw=W/T,E=new Float32Array(T*T),i,j,y,x;for(i=0;i<th;i++)for(j=0;j<tw;j++)for(y=0;y<T;y++)for(x=0;x<T;x++)E[y*T+x]+=Lh[(i*T+y)*W+j*T+x];
 for(i=0;i<T*T;i++)E[i]/=th*tw;return E}
// one frame -> phase-aligned folded tile
var ROB=!(typeof process!=='undefined'&&process.env.ROB==='0');
function weights(Lh,satR){var n=W*H,sq=new Float32Array(n),i;for(i=0;i<n;i++)sq[i]=Lh[i]*Lh[i];var v=boxBlur(sq,W,H,10),sm=boxBlur(satR,W,H,6),smp=[];
 for(i=0;i<n;i+=37)smp.push(v[i]);smp.sort(function(a,b){return a-b});var med=smp[smp.length>>1]+1e-6,wt=new Float32Array(n);
 for(i=0;i<n;i++){wt[i]=sm[i]>.02?0:1/(v[i]+.5*med)}return wt}
var FC={k:null,Lh:null,satR:null};
function frameTile(rgba,w,h,corners,doRefine,chroma,signLock){var key=w+'x'+h+JSON.stringify(corners)+(chroma?'c':''),Lh,satR=null;
 if(FC.k===key&&FC.rgba===rgba){Lh=FC.Lh;satR=FC.satR}else{var g=toGray(rgba,w,h,chroma),L=rectify(g,w,h,corners);Lh=highpass(L);
  if(ROB){var sg=new Float32Array(w*h);for(var q=0;q<w*h;q++)sg[q]=Math.max(rgba[q*4],rgba[q*4+1],rgba[q*4+2])>=250?1:0;satR=rectify(sg,w,h,corners)}
  FC={k:key,rgba:rgba,Lh:Lh,satR:satR}}
 if(doRefine!==false)Lh=refine(Lh,2);
 var wt=ROB?weights(Lh,satR):null;if(wt){for(var z=0;z<W*H;z++)if(wt[z]===0)Lh[z]=0}
 var E=fold(Lh,wt),c=xcorr(E,scheme().cR),bi=0,bv=-1e30;for(var i=0;i<T*T;i++){var cv=signLock?Math.abs(c[i]):c[i];if(cv>bv){bv=cv;bi=i}}var sg=signLock&&c[bi]<0?-1:1;
 var ky=(bi/T)|0,kx=bi%T,Es=new Float32Array(T*T);for(var y=0;y<T;y++)for(var x=0;x<T;x++)Es[y*T+x]=sg*E[((y+ky)%T)*T+(x+kx)%T];return Es}
function readTile(Es){var s=scheme(),allS=[],allC=[];
 var CS=xcorrPairs(Es,s.cB);
 for(var g=0;g<GMAX;g++){var c=CS[g],vals=new Float32Array(GRID*GRID),mean=0,sd=0,a,b;
  for(a=0;a<GRID;a++)for(b=0;b<GRID;b++){var mx=-1e30;for(var dy=-1;dy<=1;dy++)for(var dx=-1;dx<=1;dx++){var v=c[((SP*a+dy+T)%T)*T+(SP*b+dx+T)%T];if(v>mx)mx=v}vals[a*GRID+b]=mx;mean+=mx}
  mean/=GRID*GRID;for(a=0;a<vals.length;a++)sd+=(vals[a]-mean)*(vals[a]-mean);sd=Math.sqrt(sd/vals.length)+1e-9;
  var b1=0,b2=-1;for(a=1;a<vals.length;a++){if(vals[a]>vals[b1]){b2=b1;b1=a}else if(b2<0||vals[a]>vals[b2])b2=a}
  allS.push(b1);allC.push((vals[b1]-vals[b2])/sd)}
 for(var ki=0;ki<KS.length;ki++){var k=KS[ki],r=rsDecode(allS.slice(0,k+3),allC.slice(0,k+3),k);if(r.ok)return {ok:true,agree:r.agree,data:r.data,k:k,fixed:r.fixed,syms:allS,conf:allC}}
 return {ok:false,agree:0,data:[0,0,0,0],syms:allS,conf:allC}}
function decode(rgba,w,h,corners,doRefine,chroma){return readTile(frameTile(rgba,w,h,corners,doRefine,chroma))}
function setBand(i){var b=BANDS[i];LAM_LO=b[0];LAM_HI=b[1];S=null}
var API={setBand:setBand,BANDS:BANDS,KS:KS,homographyPublic:homography,W:W,H:H,T:T,embed:embed,decode:decode,frameTile:frameTile,readTile:readTile,tile:tile,rsEncode:rsEncode};
if(typeof module==='object'&&module.exports)module.exports=API;else root.STEGMARK=API;
})(typeof window!=='undefined'?window:globalThis);
