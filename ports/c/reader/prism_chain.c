/* prism_chain.c - C port of the reader page-side retry chain (fr-new.html lines 165-531).
   Mirrors the live page: plain roiRead -> mix roiRead -> front-stats heuristic -> 27-filter
   retry chain -> __ok second pass.
   Port fidelity notes:
   - Pure-JS filters are ported bit-exactly (double math, Float32Array->float with rounding on
     store, Uint8ClampedArray->u8c(): clamp then round-half-to-even, js_* V8-exact math).
   - Canvas smooth-'high' resizes (zoom/_zoomcrop/zoomauto/zoomw/_unsharp) are NOT bit-portable:
     approximated with Mitchell-Netravali (B=C=1/3) per Chromium Skia kHigh semantics.
   - Canvas NN resizes (zooman, smoothing=false) use Skia NN mapping src=floor((dst+0.5)*scale).
   - Budget gates (performance.now CAPs, per-filter worker budgets, 20s wall cap) are no-ops in C:
     the C worker read has no deadline. Documented divergence.
   - Flags (mix/calmed10/dd/pq/veil/min-radius) drive prism_read.c globals as the page does. */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include "prism_reader.h"
#include "prism_jsmath.h"
#include "prism_chain.h"
#include <time.h>
#include <stdio.h>

extern int prism_flag_mix, prism_flag_calmed, prism_flag_dd, prism_flag_pq, prism_flag_veil;
extern double prism_cfg_min_radius;

/* ---------- CImg ---------- */
CImg* cimg_new(int w, int h){ CImg* c=(CImg*)malloc(sizeof(CImg)); c->w=w; c->h=h; c->borrowed=0;
  c->px=(uint8_t*)calloc((size_t)w*h*4,1); return c; }
CImg* cimg_wrap(const CImg* src){ CImg* c=(CImg*)malloc(sizeof(CImg)); c->w=src->w; c->h=src->h;
  c->px=(uint8_t*)src->px; c->borrowed=1; return c; }
CImg* cimg_clone(const CImg* src){ CImg* c=cimg_new(src->w,src->h);
  memcpy(c->px,src->px,(size_t)src->w*src->h*4); return c; }
void cimg_free(CImg* c){ if(!c)return; if(!c->borrowed)free(c->px); free(c); }

static inline uint8_t u8c(double v){ if(!(v>0))return 0; if(v>255)return 255; return (uint8_t)lrint(v); }
static double wall_s(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+ts.tv_nsec/1e9; }
/* Page budget(): shared per-image wall cap CAP=14000ms spans the v2 transforms; once exceeded
   they return null. Timing-dependent (documented approximation of the phone's wall clock). */
static double budget_t0=-1;
static int budget_ok(void){ if(budget_t0<0)budget_t0=wall_s(); return wall_s()-budget_t0<14.0; }
static inline double jsround(double x){ return floor(x+0.5); }

/* ---------- PrismRoi (fr-new 173-209): bbox, crop, upNN. Bit-exact.
   bbox: downsampled saliency (median per channel over g-grid, L1>90 mask, 3x3 density >=3,
   largest component >=16 cells), bbox + margin 25%, square-ish window, NULL if >40% of frame. */
static int* roi_bbox(const CImg* img){ /* returns malloc'd [4] {sx,sy,w,h} or NULL */
  int W=img->w, H=img->h; const uint8_t* d=img->px;
  int g=(int)fmax(1,floor(fmax(W,H)/200)), gw=(W+g-1)/g, gh=(H+g-1)/g, N=gw*gh;
  uint8_t* P=(uint8_t*)malloc((size_t)N*3);
  int32_t h0[256]={0}, h1[256]={0}, h2[256]={0};
  for(int y=0,k=0;y<gh;y++)for(int x=0;x<gw;x++,k+=3){
    size_t i=(((size_t)y*g)*W+(size_t)x*g)*4;
    uint8_t a=d[i],b=d[i+1],c=d[i+2]; P[k]=a;P[k+1]=b;P[k+2]=c; h0[a]++;h1[b]++;h2[c]++; }
  int half=N>>1, m0=255,m1=255,m2=255, s=0;
  for(int v=0;v<256;v++){s+=h0[v]; if(s>half){m0=v;break;}} s=0;
  for(int v=0;v<256;v++){s+=h1[v]; if(s>half){m1=v;break;}} s=0;
  for(int v=0;v<256;v++){s+=h2[v]; if(s>half){m2=v;break;}}
  uint8_t* outm=(uint8_t*)calloc(N,1);
  for(int k=0;k<N;k++){
    if(abs(P[3*k]-m0)+abs(P[3*k+1]-m1)+abs(P[3*k+2]-m2)>90)outm[k]=1; }
  uint8_t* den=(uint8_t*)calloc(N,1);
  for(int y=0;y<gh;y++)for(int x=0;x<gw;x++){ if(!outm[y*gw+x])continue;
    int n=0;
    for(int dy=-1;dy<=1;dy++){ int yy=y+dy; if(yy<0||yy>=gh)continue;
      for(int dx=-1;dx<=1;dx++){ int xx=x+dx; if(xx>=0&&xx<gw&&outm[yy*gw+xx])n++; } }
    if(n>=3)den[y*gw+x]=1; }
  int32_t* lab=(int32_t*)malloc((size_t)N*4);
  for(int i=0;i<N;i++)lab[i]=-1;
  int32_t* stk=(int32_t*)malloc((size_t)(N+4)*4);
  int* sizes=(int*)malloc((size_t)N*sizeof(int)); int nsizes=0;
  for(int y=0;y<gh;y++)for(int x=0;x<gw;x++){ if(!den[y*gw+x]||lab[y*gw+x]>=0)continue;
    int id=nsizes++, sz=0, sp=0;
    stk[sp++]=y*gw+x; lab[y*gw+x]=id;
    while(sp){ int p=stk[--sp], cx=p%gw, cy=(p-cx)/gw; sz++;
      if(cx+1<gw&&den[p+1]&&lab[p+1]<0){lab[p+1]=id;stk[sp++]=p+1;}
      if(cx-1>=0&&den[p-1]&&lab[p-1]<0){lab[p-1]=id;stk[sp++]=p-1;}
      if(cy+1<gh&&den[p+gw]&&lab[p+gw]<0){lab[p+gw]=id;stk[sp++]=p+gw;}
      if(cy-1>=0&&den[p-gw]&&lab[p-gw]<0){lab[p-gw]=id;stk[sp++]=p-gw;} }
    sizes[id]=sz; }
  int* res=NULL;
  if(nsizes){
    int best=0; for(int i=1;i<nsizes;i++)if(sizes[i]>sizes[best])best=i;
    if(sizes[best]>=16){
      int x0=gw,x1=0,y0=gh,y1=0;
      for(int y=0;y<gh;y++)for(int x=0;x<gw;x++)if(lab[y*gw+x]==best){
        if(x<x0)x0=x; if(x>x1)x1=x; if(y<y0)y0=y; if(y>y1)y1=y; }
      int w=(x1-x0+1)*g, h=(y1-y0+1)*g;
      int mg=(int)jsround(fmax(w,h)*.25);
      double cx=x0*g+w/2.0, cy=y0*g+h/2.0, ss=fmax(w,h)+2*mg;
      int sx=(int)fmax(0,jsround(cx-ss/2)), sy=(int)fmax(0,jsround(cy-ss/2));
      int ex=(int)fmin(W,jsround(cx+ss/2)), ey=(int)fmin(H,jsround(cy+ss/2));
      if(!((double)(ex-sx)*(ey-sy)>0.4*W*H)){
        res=(int*)malloc(4*sizeof(int));
        res[0]=sx; res[1]=sy; res[2]=ex-sx; res[3]=ey-sy; } } }
  free(P); free(outm); free(den); free(lab); free(stk); free(sizes);
  return res;
}
static CImg* roi_crop(const CImg* img, int sx, int sy, int sw, int sh){
  CImg* o=cimg_new(sw,sh);
  for(int y=0;y<sh;y++){ int yy=sy+y; if(yy<0)yy=0; if(yy>=img->h)yy=img->h-1;
    for(int x=0;x<sw;x++){ int xx=sx+x; if(xx<0)xx=0; if(xx>=img->w)xx=img->w-1;
      int q=(yy*img->w+xx)*4, p=(y*sw+x)*4;
      o->px[p]=img->px[q]; o->px[p+1]=img->px[q+1]; o->px[p+2]=img->px[q+2]; o->px[p+3]=img->px[q+3]; } }
  return o;
}
static CImg* upNN(const CImg* img, double s){
  int w=img->w,h=img->h,W2=(int)jsround(w*s),H2=(int)jsround(h*s);
  CImg* o=cimg_new(W2,H2);
  for(int y=0;y<H2;y++){ int sy=(int)(y/s); if(sy>h-1)sy=h-1;
    for(int x=0;x<W2;x++){ int sx=(int)(x/s); if(sx>w-1)sx=w-1;
      int pp=(sy*w+sx)*4, q=(y*W2+x)*4;
      o->px[q]=img->px[pp]; o->px[q+1]=img->px[pp+1]; o->px[q+2]=img->px[pp+2]; o->px[q+3]=255; } }
  return o;
}

/* ---------- canvas resizers (approximation layer) ---------- */
static double mitchell(double x){ const double B=1.0/3, C=1.0/3; x=fabs(x);
  if(x<1) return ((12-9*B-6*C)*x*x*x + (-18+12*B+6*C)*x*x + (6-2*B))/6;
  if(x<2) return ((-B-6*C)*x*x*x + (6*B+30*C)*x*x + (-12*B-48*C)*x + (8*B+24*C))/6;
  return 0; }
/* separable Mitchell upscale, clamped edges, RGB only, alpha=255. Approximates Chromium
   canvas imageSmoothingQuality='high' (Skia kHigh cubic). NOT bit-exact. */
static CImg* canvas_resize_smooth(const CImg* img, int nw, int nh){
  int w=img->w, h=img->h;
  CImg* o=cimg_new(nw,nh);
  double sx=(double)w/nw, sy=(double)h/nh;
  double* t2=(double*)malloc((size_t)nw*h*3*sizeof(double));
  for(int y=0;y<h;y++)for(int x=0;x<nw;x++){
    double cx=(x+0.5)*sx-0.5; double a[3]={0,0,0},ws=0;
    int lo=(int)ceil(cx-2), hi=(int)floor(cx+2);
    for(int j=lo;j<=hi;j++){ double wt=mitchell(cx-j); if(wt==0)continue;
      int jj=j; if(jj<0)jj=0; if(jj>w-1)jj=w-1;
      int p=(y*w+jj)*4;
      a[0]+=img->px[p]*wt; a[1]+=img->px[p+1]*wt; a[2]+=img->px[p+2]*wt; ws+=wt; }
    for(int c=0;c<3;c++)t2[(y*nw+x)*3+c]=ws?a[c]/ws:0; }
  for(int y=0;y<nh;y++)for(int x=0;x<nw;x++){
    double cy=(y+0.5)*sy-0.5; double a[3]={0,0,0},ws=0;
    int lo=(int)ceil(cy-2), hi=(int)floor(cy+2);
    for(int j=lo;j<=hi;j++){ double wt=mitchell(cy-j); if(wt==0)continue;
      int jj=j; if(jj<0)jj=0; if(jj>h-1)jj=h-1;
      for(int c=0;c<3;c++)a[c]+=t2[(jj*nw+x)*3+c]*wt; ws+=wt; }
    int p=(y*nw+x)*4;
    for(int c=0;c<3;c++)o->px[p+c]=u8c(ws?a[c]/ws:0);
    o->px[p+3]=255; }
  free(t2); return o;
}
/* Skia NN (imageSmoothingEnabled=false): src = floor((dst+0.5)*scale). */
static CImg* canvas_resize_nn(const CImg* img, int nw, int nh){
  int w=img->w,h=img->h; CImg* o=cimg_new(nw,nh);
  for(int y=0;y<nh;y++){ int sy=(int)floor((y+0.5)*h/nh); if(sy>h-1)sy=h-1;
    for(int x=0;x<nw;x++){ int sx=(int)floor((x+0.5)*w/nw); if(sx>w-1)sx=w-1;
      int pp=(sy*w+sx)*4, q=(y*nw+x)*4;
      o->px[q]=img->px[pp]; o->px[q+1]=img->px[pp+1]; o->px[q+2]=img->px[pp+2]; o->px[q+3]=255; } }
  return o;
}

/* ---------- core filters (fr-new 211-321) ---------- */
/* crop src rect (x0,y0,s,s) out of img (clamped), resize smooth to SxS. Mirrors drawImage(canvas,
   x0,y0,s,s,0,0,S,S). x0,y0 from Math.round are exact; fractional src rect never occurs here. */
static CImg* zoomcrop(const CImg* img, double frac, double scale){
  int w=img->w,h=img->h;
  int s=(int)jsround(fmin(w,h)*frac);
  int x0=(int)jsround((w-s)/2.0), y0=(int)jsround((h-s)/2.0);
  int S=(int)jsround(s*scale);
  CImg* cr=roi_crop(img,x0,y0,s,s);
  CImg* r=canvas_resize_smooth(cr,S,S); cimg_free(cr); return r;
}
static CImg* f_zoom(const CImg* img){ return zoomcrop(img,0.45,3); }
static CImg* f_zoomw(const CImg* img){ if(!budget_ok())return NULL; return zoomcrop(img,0.6,2.5); }

static CImg* f_lift(const CImg* img){
  int w=img->w,h=img->h,N=w*h; const uint8_t* d=img->px;
  uint32_t hist[256]={0};
  for(int i=0;i<N;i++){int p=i*4; hist[(int)((d[p]*299+d[p+1]*587+d[p+2]*114)/1000)]++;}
  double acc=0; int hi=255; double th=N*0.98;
  for(int v=0;v<256;v++){acc+=hist[v]; if(acc>=th){hi=v;break;}}
  double g=255.0/fmax(30,hi);
  CImg* o=cimg_new(w,h);
  for(int i=0,p=0;i<N;i++,p+=4){
    o->px[p]=u8c(fmin(255,d[p]*g)); o->px[p+1]=u8c(fmin(255,d[p+1]*g));
    o->px[p+2]=u8c(fmin(255,d[p+2]*g)); o->px[p+3]=255; }
  return o;
}
static CImg* f_liftdn(const CImg* img){
  CImg* a=f_lift(img);
  int w=a->w,h=a->h,N=w*h; const uint8_t* d=a->px;
  static const int WT[5]={1,4,6,4,1};
  float* tmp=(float*)malloc((size_t)N*3*sizeof(float));
  for(int y=0;y<h;y++)for(int x=0;x<w;x++){double sr=0,sg=0,sb=0,sw=0;
    for(int dx=-2;dx<=2;dx++){int xx=x+dx; if(xx<0)xx=0; if(xx>w-1)xx=w-1;
      int wt=WT[dx+2], p=(y*w+xx)*4; sr+=d[p]*wt; sg+=d[p+1]*wt; sb+=d[p+2]*wt; sw+=wt;}
    int q=(y*w+x)*3; tmp[q]=(float)(sr/sw); tmp[q+1]=(float)(sg/sw); tmp[q+2]=(float)(sb/sw);}
  CImg* o=cimg_new(w,h);
  for(int y=0;y<h;y++)for(int x=0;x<w;x++){double sr=0,sg=0,sb=0,sw=0;
    for(int dy=-2;dy<=2;dy++){int yy=y+dy; if(yy<0)yy=0; if(yy>h-1)yy=h-1;
      int wt=WT[dy+2], q=(yy*w+x)*3; sr+=tmp[q]*wt; sg+=tmp[q+1]*wt; sb+=tmp[q+2]*wt; sw+=wt;}
    int p=(y*w+x)*4; o->px[p]=u8c(sr/sw); o->px[p+1]=u8c(sg/sw); o->px[p+2]=u8c(sb/sw); o->px[p+3]=255;}
  free(tmp); cimg_free(a); return o;
}
static CImg* unsharp_amt(const CImg* img, double amt){
  int w=img->w,h=img->h; const uint8_t* d=img->px;
  CImg* o=cimg_new(w,h);
  for(int y=0;y<h;y++)for(int x=0;x<w;x++){int p=(y*w+x)*4;
    for(int c=0;c<3;c++){double blur=0; int n=0;
      for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++){int yy=y+dy,xx=x+dx;
        if(yy>=0&&yy<h&&xx>=0&&xx<w){blur+=d[(yy*w+xx)*4+c];n++;}}
      blur/=n; double v=d[p+c]+amt*(d[p+c]-blur);
      o->px[p+c]=u8c(v<0?0:v>255?255:v);}
    o->px[p+3]=255;}
  return o;
}

/* gradient grid analysis shared by zoomauto/zooman; fills gx,gy,sg (best window) */
static void grid_best(const CImg* img, int* bgx, int* bgy, int* bsg){
  int w=img->w,h=img->h; const uint8_t* d=img->px;
  int gw=(int)fmax(32,jsround(w/8.0)), gh=(int)fmax(32,jsround(h/8.0));
  float* G=(float*)malloc((size_t)gw*gh*sizeof(float));
  for(int gy=0;gy<gh;gy++)for(int gx=0;gx<gw;gx++){
    int x=(int)fmin(w-2,jsround((double)gx*w/gw)), y=(int)fmin(h-2,jsround((double)gy*h/gh));
    int p=(y*w+x)*4, p2=(y*w+x+1)*4, p3=((y+1)*w+x)*4;
    double l1=.299*d[p]+.587*d[p+1]+.114*d[p+2];
    double lx=.299*d[p2]+.587*d[p2+1]+.114*d[p2+2];
    double ly=.299*d[p3]+.587*d[p3+1]+.114*d[p3+2];
    G[gy*gw+gx]=(float)(fabs(l1-lx)+fabs(l1-ly)); }
  double bestnorm=-1; int bx=0,by=0,bs=0;
  static const int SO[4]={50,80,120,170};
  for(int si=0;si<4;si++){
    int sg=(int)fmax(3,jsround((double)SO[si]/w*gw));
    for(int gy=0;gy+sg<=gh;gy+=2)for(int gx=0;gx+sg<=gw;gx+=2){
      double s=0; for(int y=gy;y<gy+sg;y++)for(int x=gx;x<gx+sg;x++)s+=G[y*gw+x];
      double norm=s/(sg*sg);
      if(bestnorm<0||norm>bestnorm){bestnorm=norm;bx=gx;by=gy;bs=sg;} } }
  free(G); *bgx=bx; *bgy=by; *bsg=bs;
}
static CImg* f_zoomauto(const CImg* img){
  int w=img->w,h=img->h;
  int gx,gy,sg; grid_best(img,&gx,&gy,&sg);
  int gw=(int)fmax(32,jsround(w/8.0)), gh=(int)fmax(32,jsround(h/8.0));
  double px=(double)gx/gw*w, py=(double)gy/gh*h, ps=(double)sg/gw*w;
  double m=ps*0.8;
  int x0=(int)fmax(0,jsround(px-m)), y0=(int)fmax(0,jsround(py-m));
  int side=(int)fmin(fmin(w-x0,h-y0),jsround(ps+2*m));
  int S=(int)fmin(1200,jsround(side*5));
  CImg* cr=roi_crop(img,x0,y0,side,side);
  CImg* r=canvas_resize_smooth(cr,S,S); cimg_free(cr);
  CImg* u=unsharp_amt(r,1.0); cimg_free(r); return u;
}
static CImg* f_zooman(const CImg* img){
  int w=img->w,h=img->h;
  int gx,gy,sg; grid_best(img,&gx,&gy,&sg);
  int gw=(int)fmax(32,jsround(w/8.0)), gh=(int)fmax(32,jsround(h/8.0));
  double px=(double)gx/gw*w, py=(double)gy/gh*h, ps=(double)sg/gw*w;
  double m=ps*0.8;
  int x0=(int)fmax(0,jsround(px-m)), y0=(int)fmax(0,jsround(py-m));
  int side=(int)fmin(fmin(w-x0,h-y0),jsround(ps+2*m));
  int S=(int)fmin(1400,jsround(side*6));
  CImg* cr=roi_crop(img,x0,y0,side,side);
  CImg* r=canvas_resize_nn(cr,S,S); cimg_free(cr); return r;
}
static CImg* f_crplain(const CImg* img){
  int w=img->w,h=img->h,N=w*h; const uint8_t* d=img->px;
  float* lum=(float*)malloc((size_t)N*4), *amp=(float*)malloc((size_t)N*4);
  for(int i=0,p=0;i<N;i++,p+=4){double r=d[p],g=d[p+1],b=d[p+2];
    lum[i]=(float)((r+g+b)/3); amp[i]=(float)(fmax(r,fmax(g,b))-fmin(r,fmin(g,b)));}
  int R=(int)fmax(4,jsround(fmin(w,h)/12));
  float* tmp=(float*)malloc((size_t)N*4), *bl=(float*)malloc((size_t)N*4);
  for(int y=0;y<h;y++){double s=0;for(int x=0;x<w;x++){
    if(x+R<w)s+=amp[y*w+x+R]; if(x-R-1>=0)s-=amp[y*w+x-R-1];
    bl[y*w+x]=(float)(s/(fmin(w-1,x+R)-fmax(0,x-R-1)));}}
  for(int x=0;x<w;x++){double s=0;for(int y=0;y<h;y++){
    if(y+R<h)s+=bl[(y+R)*w+x]; if(y-R-1>=0)s-=bl[(y-R-1)*w+x];
    tmp[y*w+x]=(float)(s/(fmin(h-1,y+R)-fmax(0,y-R-1)));}}
  CImg* o=cimg_new(w,h);
  for(int i=0,p=0;i<N;i++,p+=4){double k=fmin(6,fmax(1,90/fmax(18,tmp[i])));
    double l=lum[i]; if(l<190)k=1;
    double r=l+(d[p]-l)*k, g=l+(d[p+1]-l)*k, b=l+(d[p+2]-l)*k;
    double m2=fmax(r,fmax(g,b)); if(m2>255){double s=255/m2; r*=s; g*=s; b*=s;}
    o->px[p]=u8c(r); o->px[p+1]=u8c(g); o->px[p+2]=u8c(b); o->px[p+3]=255;}
  free(lum); free(amp); free(tmp); free(bl); return o;
}

/* ---------- v2 helpers: gaussian conv, toF/toImg, unsharpG ---------- */
static float* gk(int* outr, double sig){ int r=(int)fmin(16,ceil(sig*3)); *outr=r;
  float* k=(float*)malloc((2*r+1)*sizeof(float)); double s=0;
  for(int i=-r;i<=r;i++){ double v=js_exp(-(double)i*i/(2*sig*sig)); k[i+r]=(float)v; s+=v; }
  /* JS: s accumulates the double v, NOT the rounded k[] entry */
  for(int i=0;i<2*r+1;i++)k[i]=(float)(k[i]/s); return k; }
static float* cv1(const float* src, int W, int H, const float* k, int r, int horiz){
  float* out=(float*)malloc((size_t)W*H*3*sizeof(float));
  for(int y=0;y<H;y++)for(int x=0;x<W;x++){ size_t b=((size_t)y*W+x)*3; double a0=0,a1=0,a2=0;
    for(int i=-r;i<=r;i++){
      int xx=horiz?(x+i<0?0:x+i>W-1?W-1:x+i):x;
      int yy=horiz?y:(y+i<0?0:y+i>H-1?H-1:y+i);
      double w=k[i+r]; size_t p=((size_t)yy*W+xx)*3;
      a0+=src[p]*w; a1+=src[p+1]*w; a2+=src[p+2]*w; }
    out[b]=(float)a0; out[b+1]=(float)a1; out[b+2]=(float)a2; }
  return out; }
static float* gconv(const float* src, int W, int H, double sig){
  int r; float* k=gk(&r,sig);
  float* t=cv1(src,W,H,k,r,1); float* o=cv1(t,W,H,k,r,0);
  free(k); free(t); return o; }
static float* toF(const CImg* img){ size_t N=(size_t)img->w*img->h;
  float* f=(float*)malloc(N*3*sizeof(float)); const uint8_t* d=img->px;
  for(size_t i=0,j=0;i<N*4;i+=4,j+=3){f[j]=d[i];f[j+1]=d[i+1];f[j+2]=d[i+2];} return f; }
static CImg* toImg(const float* f, int W, int H){
  CImg* o=cimg_new(W,H);
  for(size_t j=0,i=0;j<(size_t)W*H*3;j+=3,i+=4){
    o->px[i]=u8c(f[j]<0?0:f[j]>255?255:f[j]);
    o->px[i+1]=u8c(f[j+1]<0?0:f[j+1]>255?255:f[j+1]);
    o->px[i+2]=u8c(f[j+2]<0?0:f[j+2]>255?255:f[j+2]); o->px[i+3]=255; }
  return o; }
static CImg* unsharpG(const CImg* img, double sig, double amt){
  int W=img->w,H=img->h; float* f=toF(img); float* bl=gconv(f,W,H,sig);
  for(size_t i=0;i<(size_t)W*H*3;i++)f[i]=(float)(f[i]+amt*(f[i]-bl[i]));
  free(bl); CImg* o=toImg(f,W,H); free(f); return o; }
static CImg* f_gs3a2(const CImg* img){ if(!budget_ok())return NULL; return unsharpG(img,3,2); }
static CImg* f_deblkS(const CImg* img){ if(!budget_ok())return NULL; return unsharpG(img,1.2,1.5); }

/* ---------- saliencyCrop: returns crop or NULL (caller falls back to img) ---------- */
static CImg* saliency_crop(const CImg* img, double marginFrac){
  int W=img->w,H=img->h; const uint8_t* d=img->px;
  int g=(int)fmax(1,floor(fmax(W,H)/200)), gw=(W+g-1)/g, gh=(H+g-1)/g;
  int npx=gw*gh;
  uint8_t* px=(uint8_t*)malloc((size_t)npx*3);
  for(int y=0;y<gh;y++)for(int x=0;x<gw;x++){ size_t i=(((size_t)y*g)*W+(size_t)x*g)*4;
    px[(y*gw+x)*3]=d[i]; px[(y*gw+x)*3+1]=d[i+1]; px[(y*gw+x)*3+2]=d[i+2]; }
  int m[3];
  for(int c=0;c<3;c++){ uint8_t* a=(uint8_t*)malloc(npx);
    for(int i=0;i<npx;i++)a[i]=px[i*3+c];
    for(int i=1;i<npx;i++){uint8_t v=a[i];int j=i-1;while(j>=0&&a[j]>v){a[j+1]=a[j];j--;}a[j+1]=v;}
    m[c]=a[npx>>1]; free(a); }
  uint8_t* outm=(uint8_t*)calloc(npx,1);
  for(int y=0;y<gh;y++)for(int x=0;x<gw;x++){ const uint8_t* p=px+(y*gw+x)*3;
    if(abs(p[0]-m[0])+abs(p[1]-m[1])+abs(p[2]-m[2])>90)outm[y*gw+x]=1; }
  uint8_t* den=(uint8_t*)calloc(npx,1);
  for(int y=0;y<gh;y++)for(int x=0;x<gw;x++){ if(!outm[y*gw+x])continue; int n=0;
    for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++){int yy=y+dy,xx=x+dx;
      if(yy>=0&&yy<gh&&xx>=0&&xx<gw&&outm[yy*gw+xx])n++;}
    if(n>=3)den[y*gw+x]=1; }
  int32_t* lab=(int32_t*)malloc((size_t)npx*4);
  for(int i=0;i<npx;i++)lab[i]=-1;
  int* sizes=(int*)malloc((size_t)npx*sizeof(int)); int nsizes=0;
  int* stx=(int*)malloc((size_t)npx*4), *sty=(int*)malloc((size_t)npx*4);
  for(int y=0;y<gh;y++)for(int x=0;x<gw;x++){ if(!den[y*gw+x]||lab[y*gw+x]>=0)continue;
    int id=nsizes++, sz=0, sp=0;
    stx[sp]=x; sty[sp]=y; sp++; lab[y*gw+x]=id;
    while(sp){ sp--; int cx=stx[sp], cy=sty[sp]; sz++;
      static const int D[4][2]={{1,0},{-1,0},{0,1},{0,-1}};
      for(int k=0;k<4;k++){ int xx=cx+D[k][0], yy=cy+D[k][1];
        if(xx>=0&&xx<gw&&yy>=0&&yy<gh&&den[yy*gw+xx]&&lab[yy*gw+xx]<0){
          lab[yy*gw+xx]=id; stx[sp]=xx; sty[sp]=yy; sp++; } } }
    sizes[id]=sz; }
  CImg* res=NULL;
  if(nsizes){
    int best=0; for(int i=1;i<nsizes;i++)if(sizes[i]>sizes[best])best=i;
    if(sizes[best]>=16){
      int x0=gw,x1=0,y0=gh,y1=0;
      for(int y=0;y<gh;y++)for(int x=0;x<gw;x++)if(lab[y*gw+x]==best){
        if(x<x0)x0=x; if(x>x1)x1=x; if(y<y0)y0=y; if(y>y1)y1=y; }
      int w=(x1-x0+1)*g, h=(y1-y0+1)*g;
      int mg=(int)jsround(fmax(w,h)*marginFrac);
      double cx=(x0*g+w/2.0), cy=(y0*g+h/2.0), s=fmax(w,h)+2*mg;
      int sx=(int)fmax(0,jsround(cx-s/2)), sy=(int)fmax(0,jsround(cy-s/2));
      int ex=(int)fmin(W,jsround(cx+s/2)), ey=(int)fmin(H,jsround(cy+s/2));
      if(!((double)(ex-sx)*(ey-sy)>0.6*W*H)){
        int cw=ex-sx, ch=ey-sy; res=cimg_new(cw,ch);
        for(int y=0;y<ch;y++){ size_t si=(((size_t)(sy+y))*W+sx)*4;
          memcpy(res->px+(size_t)y*cw*4, img->px+si, (size_t)cw*4); } } } }
  free(px); free(outm); free(den); free(lab); free(sizes); free(stx); free(sty);
  return res;
}

/* ---------- Lucy-Richardson ---------- */
static CImg* lrG(const CImg* img, double sig, int iters){
  int W=img->w,H=img->h; size_t L=(size_t)W*H*3;
  float* y=toF(img); float* est=(float*)malloc(L*4); memcpy(est,y,L*4);
  int r; float* k=gk(&r,sig);
  for(int it=0;it<iters;it++){
    float* t=cv1(est,W,H,k,r,1); float* c=cv1(t,W,H,k,r,0); free(t);
    float* ratio=(float*)malloc(L*4);
    for(size_t i=0;i<L;i++)ratio[i]=(float)(y[i]/fmax(8,c[i]));
    free(c);
    t=cv1(ratio,W,H,k,r,1); float* cr=cv1(t,W,H,k,r,0); free(t); free(ratio);
    for(size_t i=0;i<L;i++)est[i]=(float)fmax(0,fmin(255,(double)est[i]*cr[i]));
    free(cr); }
  free(k); free(y); CImg* o=toImg(est,W,H); free(est); return o;
}
static CImg* lrLine(const CImg* img, int L, double angDeg, int iters){
  int W=img->w,H=img->h; float* y=toF(img);
  double a=angDeg*M_PI/180, dx=js_cos(a), dy=js_sin(a);
  int offs[64][2]; int noff=0;
  for(int t=-(L-1)/2;t<=(L-1)/2;t++){
    int ox=(int)jsround(dx*t), oy=(int)jsround(dy*t);
    int dup=0; for(int i=0;i<noff;i++)if(offs[i][0]==ox&&offs[i][1]==oy){dup=1;break;}
    if(!dup){offs[noff][0]=ox;offs[noff][1]=oy;noff++;} }
  double kw=1.0/noff;
  size_t len=(size_t)W*H*3;
  float* est=(float*)malloc(len*4); memcpy(est,y,len*4);
  float* obuf=(float*)malloc(len*4);
  for(int it=0;it<iters;it++){
    /* conv(est) */
    for(int yy=0;yy<H;yy++)for(int xx=0;xx<W;xx++){ double a0=0,a1=0,a2=0;
      for(int i=0;i<noff;i++){ int x2=xx+offs[i][0]; if(x2<0)x2=0; if(x2>W-1)x2=W-1;
        int y2=yy+offs[i][1]; if(y2<0)y2=0; if(y2>H-1)y2=H-1;
        size_t p=((size_t)y2*W+x2)*3; a0+=est[p]; a1+=est[p+1]; a2+=est[p+2]; }
      size_t b=((size_t)yy*W+xx)*3;
      obuf[b]=(float)(a0*kw); obuf[b+1]=(float)(a1*kw); obuf[b+2]=(float)(a2*kw); }
    float* ratio=(float*)malloc(len*4);
    for(size_t i=0;i<len;i++)ratio[i]=(float)(y[i]/fmax(8,obuf[i]));
    /* conv(ratio) */
    for(int yy=0;yy<H;yy++)for(int xx=0;xx<W;xx++){ double a0=0,a1=0,a2=0;
      for(int i=0;i<noff;i++){ int x2=xx+offs[i][0]; if(x2<0)x2=0; if(x2>W-1)x2=W-1;
        int y2=yy+offs[i][1]; if(y2<0)y2=0; if(y2>H-1)y2=H-1;
        size_t p=((size_t)y2*W+x2)*3; a0+=ratio[p]; a1+=ratio[p+1]; a2+=ratio[p+2]; }
      size_t b=((size_t)yy*W+xx)*3;
      obuf[b]=(float)(a0*kw); obuf[b+1]=(float)(a1*kw); obuf[b+2]=(float)(a2*kw); }
    for(size_t i=0;i<len;i++)est[i]=(float)fmax(0,fmin(255,(double)est[i]*obuf[i]));
    free(ratio); }
  free(obuf); free(y); CImg* o=toImg(est,W,H); free(est); return o;
}

/* ---------- estMotionAngle: returns angle, sets *ratio ---------- */
static double last_ratio=0;
static int est_motion_angle(const CImg* img){
  int W=img->w,H=img->h; const uint8_t* d=img->px;
  float* g=(float*)malloc((size_t)W*H*sizeof(float));
  for(int i=0;i<W*H;i++)g[i]=(float)(.299*d[i*4]+.587*d[i*4+1]+.114*d[i*4+2]);
  int step=3, dist=3, ne=180/step;
  double* E=(double*)malloc(ne*sizeof(double));
  for(int ti=0;ti<ne;ti++){ int t=ti*step;
    double a=t*M_PI/180, fx=js_cos(a)*dist, fy=js_sin(a)*dist;
    int ix=(int)floor(fx), iy=(int)floor(fy);
    double ax=fx-ix, ay=fy-iy, s=0; long n=0;
    double w00=(1-ax)*(1-ay), w10=ax*(1-ay), w01=(1-ax)*ay, w11=ax*ay;
    int ylo=(0>-iy)?0:-iy, yhi=(H-1<H-1-iy)?H-1:H-1-iy;
    int xlo=(0>-ix)?0:-ix, xhi=(W-1<W-1-ix)?W-1:W-1-ix;
    for(int y=ylo;y<yhi;y++)for(int x=xlo;x<xhi;x++){ int q=(y+iy)*W+x+ix;
      s+=fabs(g[y*W+x]-((double)g[q]*w00+g[q+1]*w10+g[q+W]*w01+g[q+W+1]*w11)); n++; }
    E[ti]=s/fmax(1,n); }
  int h=90/step, best=0; double bv=1e9;
  for(int i=0;i<ne;i++){ double r=E[i]/E[(i+h)%ne]; if(r<bv){bv=r;best=i;} }
  last_ratio=bv; free(g); free(E); return best*step;
}

/* ---------- FFT Wiener deconvolution (all double, Float64Array in JS) ---------- */
static void fft1(double* re, double* im, int n, int inv){
  for(int i=1,j=0;i<n;i++){ int bit=n>>1; for(;j&bit;bit>>=1)j^=bit; j^=bit;
    if(i<j){ double t=re[i];re[i]=re[j];re[j]=t; t=im[i];im[i]=im[j];im[j]=t; } }
  for(int len=2;len<=n;len<<=1){
    double ang=2*M_PI/len*(inv?1:-1), wr=js_cos(ang), wi=js_sin(ang);
    for(int i=0;i<n;i+=len){ double cr=1,ci=0;
      for(int j=0;j<len/2;j++){ int a=i+j,b=a+len/2;
        double xr=re[b]*cr-im[b]*ci, xi=re[b]*ci+im[b]*cr;
        re[b]=re[a]-xr; im[b]=im[a]-xi; re[a]+=xr; im[a]+=xi;
        double t=cr*wr-ci*wi; ci=cr*wi+ci*wr; cr=t; } } }
  if(inv)for(int i=0;i<n;i++){re[i]/=n;im[i]/=n;}
}
static void fft2(double* re, double* im, int N, int inv){
  double* rr=(double*)malloc(N*sizeof(double)), *ri=(double*)malloc(N*sizeof(double));
  for(int y=0;y<N;y++){ memcpy(rr,re+(size_t)y*N,N*8); memcpy(ri,im+(size_t)y*N,N*8);
    fft1(rr,ri,N,inv); memcpy(re+(size_t)y*N,rr,N*8); memcpy(im+(size_t)y*N,ri,N*8); }
  for(int x=0;x<N;x++){ for(int y=0;y<N;y++){rr[y]=re[y*N+x];ri[y]=im[y*N+x];}
    fft1(rr,ri,N,inv); for(int y=0;y<N;y++){re[y*N+x]=rr[y];im[y*N+x]=ri[y];} }
  free(rr); free(ri);
}
static CImg* wiener_line(const CImg* img, int L, double angDeg, double nsr){
  int W=img->w,H=img->h,N=1; while(N<(W>H?W:H))N<<=1;
  double a=angDeg*M_PI/180, dx=js_cos(a), dy=js_sin(a);
  size_t NN=(size_t)N*N;
  double* kr=(double*)calloc(NN,8), *ki=(double*)calloc(NN,8);
  double tot=0;
  for(double t=-(L-1)/2.0;t<=(L-1)/2.0+1e-9;t+=.25){
    double fx=dx*t, fy=dy*t;
    int x0=(int)floor(fx), y0=(int)floor(fy);
    double ax=fx-x0, ay=fy-y0;
    static const int U[4][2]={{0,0},{1,0},{0,1},{1,1}};
    double ws[4]; ws[0]=(1-ax)*(1-ay); ws[1]=ax*(1-ay); ws[2]=(1-ax)*ay; ws[3]=ax*ay;
    for(int u=0;u<4;u++){ int yy=((y0+U[u][1])%N+N)%N, xx=((x0+U[u][0])%N+N)%N;
      kr[(size_t)yy*N+xx]+=ws[u]; tot+=ws[u]; } }
  for(size_t i=0;i<NN;i++)kr[i]/=tot;
  fft2(kr,ki,N,0);
  CImg* out=cimg_new(W,H);
  double* re=(double*)malloc(NN*8), *im=(double*)malloc(NN*8);
  for(int c=0;c<3;c++){
    memset(im,0,NN*8);
    for(int y=0;y<N;y++)for(int x=0;x<N;x++)
      re[(size_t)y*N+x]=img->px[((size_t)(y<H?y:H-1)*W+(x<W?x:W-1))*4+c];
    fft2(re,im,N,0);
    for(size_t i=0;i<NN;i++){ double k2=kr[i]*kr[i]+ki[i]*ki[i]+nsr,
      r=re[i]*kr[i]+im[i]*ki[i], m=im[i]*kr[i]-re[i]*ki[i];
      re[i]=r/k2; im[i]=m/k2; }
    fft2(re,im,N,1);
    for(int y=0;y<H;y++)for(int x=0;x<W;x++){ double v=re[(size_t)y*N+x];
      out->px[((size_t)y*W+x)*4+c]=u8c(v<0?0:v>255?255:v); } }
  for(size_t i=3;i<(size_t)W*H*4;i+=4)out->px[i]=255;
  free(kr); free(ki); free(re); free(im); return out;
}

/* ---------- ml/mlw/mlg wrappers (saliency crop with img fallback) ---------- */
static CImg* f_ml(const CImg* img, double ang){
  if(!budget_ok())return NULL;
  CImg* c=saliency_crop(img,.15); if(!c)c=cimg_wrap(img);
  CImg* o=lrLine(c,19,ang,8); cimg_free(c); return o; }
static CImg* f_mlw(const CImg* img, int L){
  if(!budget_ok())return NULL;
  CImg* c=saliency_crop(img,.15); if(!c)c=cimg_wrap(img);
  int ang=est_motion_angle(c);
  CImg* o=wiener_line(c,L,ang,.003); cimg_free(c); return o; }
static CImg* f_mlg(const CImg* img, int L){
  CImg* c=saliency_crop(img,.15); if(!c)c=cimg_wrap(img);
  int ang=est_motion_angle(c); double rt=last_ratio;
  if(!(rt<0.72)){ cimg_free(c); return NULL; }
  if(!budget_ok()){ cimg_free(c); return NULL; }
  prism_flag_calmed=1; /* sets __calmed10 for the FOLLOWING read attempt */
  CImg* o=wiener_line(c,L,ang,.003); cimg_free(c); return o; }
static CImg* f_lr2(const CImg* img){
  if(!budget_ok())return NULL;
  CImg* c=saliency_crop(img,.15); if(!c)c=cimg_wrap(img);
  CImg* o=lrG(c,2,6); cimg_free(c); return o; }

/* ---------- llBoost ---------- */
static CImg* f_llb(const CImg* img){
  int w=img->w,h=img->h,n=w*h; const uint8_t* d=img->px;
  double sum=0; for(int i=0;i<n;i+=7)sum+=d[i*4]+d[i*4+1]+d[i*4+2];
  if(sum/(ceil(n/7.0)*3)>45)return NULL;
  if(!budget_ok())return NULL;
  int r=(int)ceil(4.5), klen=2*r+1;
  float* k=(float*)malloc(klen*sizeof(float)); double ks=0;
  for(int i=-r;i<=r;i++){ k[i+r]=(float)js_exp(-(double)i*i/(2*1.5*1.5)); ks+=k[i+r]; }
  for(int i=0;i<klen;i++)k[i]=(float)(k[i]/ks);
  float* a=(float*)malloc((size_t)n*3*4), *b=(float*)malloc((size_t)n*3*4);
  for(int i=0;i<n;i++){a[i*3]=d[i*4];a[i*3+1]=d[i*4+1];a[i*3+2]=d[i*4+2];}
  for(int y=0;y<h;y++)for(int x=0;x<w;x++){ double r0=0,g0=0,b0=0;
    for(int j=-r;j<=r;j++){ int xx=x+j; xx=xx<0?0:xx>=w?w-1:xx;
      size_t o=((size_t)y*w+xx)*3; double c=k[j+r];
      r0+=a[o]*c; g0+=a[o+1]*c; b0+=a[o+2]*c; }
    size_t o=((size_t)y*w+x)*3; b[o]=(float)r0; b[o+1]=(float)g0; b[o+2]=(float)b0; }
  for(int y=0;y<h;y++)for(int x=0;x<w;x++){ double r0=0,g0=0,b0=0;
    for(int j=-r;j<=r;j++){ int yy=y+j; yy=yy<0?0:yy>=h?h-1:yy;
      size_t o=((size_t)yy*w+x)*3; double c=k[j+r];
      r0+=b[o]*c; g0+=b[o+1]*c; b0+=b[o+2]*c; }
    size_t o=((size_t)y*w+x)*3; a[o]=(float)r0; a[o+1]=(float)g0; a[o+2]=(float)b0; }
  uint32_t hist[256]={0};
  for(size_t i=0;i<(size_t)n*3;i+=3)for(int c=0;c<3;c++){
    int v=(int)jsround(a[i+c]); if(v<0)v=0; if(v>255)v=255; hist[v]++; }
  double acc=0; int lo=0,hi=255; double tot=(double)n*3, pl=tot*.02;
  for(int v=0;v<256;v++){acc+=hist[v]; if(acc>=pl){lo=v;break;}}
  acc=0; for(int v=255;v>=0;v--){acc+=hist[v]; if(acc>=pl){hi=v;break;}}
  if(hi-lo<4){ free(k);free(a);free(b); return NULL; }
  uint8_t lut[256];
  for(int v=0;v<256;v++){ double t=(double)(v-lo)/(hi-lo); t=t<0?0:t>1?1:t;
    lut[v]=u8c(js_pow(t,.6)*255); }
  CImg* out=cimg_new(w,h);
  for(int i=0;i<n;i++){
    int i0=(int)jsround(a[i*3]), i1=(int)jsround(a[i*3+1]), i2=(int)jsround(a[i*3+2]);
    out->px[i*4]=lut[i0<0?0:i0>255?255:i0];
    out->px[i*4+1]=lut[i1<0?0:i1>255?255:i1];
    out->px[i*4+2]=lut[i2<0?0:i2>255?255:i2];
    out->px[i*4+3]=255; }
  free(k); free(a); free(b); return out;
}

/* ---------- glNorm ---------- */
static CImg* f_gln(const CImg* img){ if(!budget_ok())return NULL;
  int w=img->w,h=img->h; const uint8_t* d=img->px;
  int hw=w>>1, hh=h>>1, n=hw*hh, K=10;
  float* ch[3]; for(int c=0;c<3;c++){ ch[c]=(float*)malloc((size_t)n*4);
    for(int y=0;y<hh;y++)for(int x=0;x<hw;x++){ size_t o=((size_t)(2*y)*w+2*x)*4+c;
      ch[c][y*hw+x]=(float)((d[o]+d[o+4]+d[o+w*4]+d[o+w*4+4])/4.0); } }
  /* separable min/max with window K, then gaussian blur sigma 7 (edge-renormalized) */
  float* lo[3]; float* hi[3];
  for(int pass=0;pass<2;pass++)for(int c=0;c<3;c++){
    float* a=ch[c];
    float* t=(float*)malloc((size_t)n*4), *r=(float*)malloc((size_t)n*4);
    for(int y=0;y<hh;y++)for(int x=0;x<hw;x++){ double v=pass?-1e9:1e9;
      int j0=x-K<0?0:x-K, j1=x+K>hw-1?hw-1:x+K;
      for(int j=j0;j<=j1;j++){ double b=a[y*hw+j]; v=pass?(v>b?v:b):(v<b?v:b); }
      t[y*hw+x]=(float)v; }
    for(int y=0;y<hh;y++)for(int x=0;x<hw;x++){ double v=pass?-1e9:1e9;
      int j0=y-K<0?0:y-K, j1=y+K>hh-1?hh-1:y+K;
      for(int j=j0;j<=j1;j++){ double b=t[j*hw+x]; v=pass?(v>b?v:b):(v<b?v:b); }
      r[y*hw+x]=(float)v; }
    free(t);
    /* blur sigma 7, edge-renormalized */
    double sg=7; int R=(int)ceil(sg*2);
    float* kb=(float*)malloc((2*R+1)*4);
    for(int i=-R;i<=R;i++)kb[i+R]=(float)js_exp(-(double)i*i/(2*sg*sg));
    /* JS glNorm blur: kernel NOT normalized; per-pixel edge-renormalization by wt instead */
    float* t2=(float*)malloc((size_t)n*4), *r2=(float*)malloc((size_t)n*4);
    for(int y=0;y<hh;y++)for(int x=0;x<hw;x++){ double v=0,wt=0;
      for(int j=-R;j<=R;j++){ int xx=x+j; if(xx<0||xx>=hw)continue;
        v+=(double)r[y*hw+xx]*kb[j+R]; wt+=kb[j+R]; }
      t2[y*hw+x]=(float)(v/wt); }
    for(int y=0;y<hh;y++)for(int x=0;x<hw;x++){ double v=0,wt=0;
      for(int j=-R;j<=R;j++){ int yy=y+j; if(yy<0||yy>=hh)continue;
        v+=(double)t2[yy*hw+x]*kb[j+R]; wt+=kb[j+R]; }
      r2[y*hw+x]=(float)(v/wt); }
    free(t2); free(kb); free(r);
    if(pass)hi[c]=r2; else lo[c]=r2; }
  CImg* out=cimg_new(w,h);
  for(int y=0;y<h;y++){
    double fy=fmin(hh-1.001,fmax(0,(y-.5)/2)); int y0=(int)fy; double ty=fy-y0;
    for(int x=0;x<w;x++){
      double fx=fmin(hw-1.001,fmax(0,(x-.5)/2)); int x0=(int)fx; double tx=fx-x0;
      size_t i=(size_t)y0*hw+x0, o=((size_t)y*w+x)*4;
      for(int c=0;c<3;c++){ const float* L=lo[c]; const float* H=hi[c];
        double l=((double)L[i]*(1-tx)+L[i+1]*tx)*(1-ty)+((double)L[i+hw]*(1-tx)+L[i+hw+1]*tx)*ty;
        double hg=((double)H[i]*(1-tx)+H[i+1]*tx)*(1-ty)+((double)H[i+hw]*(1-tx)+H[i+hw+1]*tx)*ty;
        out->px[o+c]=u8c((d[o+c]-l)/fmax(hg-l,25)*255); }
      out->px[o+3]=255; } }
  for(int c=0;c<3;c++){free(ch[c]);free(lo[c]);free(hi[c]);}
  return out;
}

/* ---------- glmk: glare inversion (block-min floor) ---------- */
static CImg* glmk(const CImg* img, int blk, int sm, int gam){
  int w=img->w,h=img->h,N=w*h; const uint8_t* d=img->px;
  float* mn=(float*)malloc((size_t)N*4);
  for(int i=0,p=0;i<N;i++,p+=4)mn[i]=(float)fmin(d[p],fmin(d[p+1],d[p+2]));
  int gw=(w+blk-1)/blk, gh=(h+blk-1)/blk;
  float* bm=(float*)malloc((size_t)gw*gh*4);
  for(int i=0;i<gw*gh;i++)bm[i]=255;
  for(int y=0;y<h;y++)for(int x=0;x<w;x++){ int k=(y/blk)*gw+(x/blk);
    if(mn[y*w+x]<bm[k])bm[k]=mn[y*w+x]; }
  float* g=bm;
  for(int it=0;it<2;it++){
    float* t=(float*)malloc((size_t)gw*gh*4);
    for(int y=0;y<gh;y++)for(int x=0;x<gw;x++){ double s=0; int c=0;
      for(int dy=-sm;dy<=sm;dy++)for(int dx=-sm;dx<=sm;dx++){ int yy=y+dy,xx=x+dx;
        if(yy>=0&&yy<gh&&xx>=0&&xx<gw){s+=g[yy*gw+xx];c++;} }
      t[y*gw+x]=(float)(s/c); }
    if(it)g= t; else g=t; if(it==1)free(bm); }
  CImg* o=cimg_new(w,h);
  for(int y=0;y<h;y++){
    double fy=fmin(gh-1,fmax(0,(double)y/blk-.5));
    int y0=(int)floor(fy), y1=(int)fmin(gh-1,y0+1); double ty=fy-y0;
    for(int x=0;x<w;x++){
      double fx=fmin(gw-1,fmax(0,(double)x/blk-.5));
      int x0=(int)floor(fx), x1=(int)fmin(gw-1,x0+1); double tx=fx-x0;
      double B=((double)g[y0*gw+x0]*(1-tx)+g[y0*gw+x1]*tx)*(1-ty)
              +((double)g[y1*gw+x0]*(1-tx)+g[y1*gw+x1]*tx)*ty;
      double Bc=fmax(0,B-gam), sc=255/fmax(40,255-Bc);
      size_t p=((size_t)y*w+x)*4;
      o->px[p]=u8c((d[p]-Bc)*sc); o->px[p+1]=u8c((d[p+1]-Bc)*sc);
      o->px[p+2]=u8c((d[p+2]-Bc)*sc); o->px[p+3]=255; } }
  free(g); free(mn); return o;
}
static CImg* f_gl3(const CImg* img){ return glmk(img,16,2,10); }
static CImg* f_gl5(const CImg* img){ return glmk(img,20,2,10); }
static CImg* f_gl6(const CImg* img){ return glmk(img,12,3,10); }
static CImg* f_gl7(const CImg* img){ return glmk(img,8,1,20); }

/* ---------- flag-only filters ---------- */
static CImg* f_cenon(const CImg* img){ prism_flag_dd=1; prism_flag_pq=1; return cimg_wrap(img); }
static CImg* f_calmedon(const CImg* img){ prism_flag_calmed=1; return cimg_wrap(img); }
static CImg* f_veil(const CImg* img){ prism_flag_veil=1; prism_flag_pq=1; return cimg_wrap(img); }

/* ---------- filter dispatch by chain name ---------- */
static CImg* apply_filter(const char* nm, const CImg* img){
  if(!strcmp(nm,"cenon"))return f_cenon(img);
  if(!strcmp(nm,"llb"))return f_llb(img);
  if(!strcmp(nm,"zoom"))return f_zoom(img);
  if(!strcmp(nm,"mlg19"))return f_mlg(img,19);
  if(!strcmp(nm,"mlg31"))return f_mlg(img,31);
  if(!strcmp(nm,"mlg31probe"))return f_mlg(img,31); /* e0ec151: alias, runs ahead of the chain */
  if(!strcmp(nm,"gl5"))return f_gl5(img);
  if(!strcmp(nm,"gl3"))return f_gl3(img);
  if(!strcmp(nm,"liftdn"))return f_liftdn(img);
  if(!strcmp(nm,"crplain"))return f_crplain(img);
  if(!strcmp(nm,"zoomauto"))return f_zoomauto(img);
  if(!strcmp(nm,"zooman"))return f_zooman(img);
  if(!strcmp(nm,"gl6"))return f_gl6(img);
  if(!strcmp(nm,"gl7"))return f_gl7(img);
  if(!strcmp(nm,"gln"))return f_gln(img);
  if(!strcmp(nm,"calmedon"))return f_calmedon(img);
  if(!strcmp(nm,"gs3a2"))return f_gs3a2(img);
  if(!strcmp(nm,"deblkS"))return f_deblkS(img);
  if(!strcmp(nm,"zoomw"))return f_zoomw(img);
  if(!strcmp(nm,"mlw19"))return f_mlw(img,19);
  if(!strcmp(nm,"mlw31"))return f_mlw(img,31);
  if(!strcmp(nm,"lr2"))return f_lr2(img);
  if(!strcmp(nm,"veil"))return f_veil(img);
  if(!strcmp(nm,"ml112"))return f_ml(img,112);
  if(!strcmp(nm,"ml45"))return f_ml(img,45);
  if(!strcmp(nm,"ml0"))return f_ml(img,0);
  if(!strcmp(nm,"ml90"))return f_ml(img,90);
  if(!strcmp(nm,"ml135"))return f_ml(img,135);
  return NULL;
}

/* ---------- worker read wrapper ---------- */
static int wrk(const CImg* img, PrismRead* out){
  prism_cfg_min_radius = prism_flag_mix ? 0.55 : 4; /* worker onmessage: CFG.minRadius = mix?0.55:4 */
  return prism_fast_read(img->px, img->w, img->h, out);
}
/* roiRead (e0ec151 207): initialBox + __directInitial small-code fallback.
   0 on success, 1 on "stopped" (overall cap), -1 on ordinary failure. */
static int roi_read2(const CImg* image, PrismRead* out, const int* ibox, int direct_initial){
  int* b = NULL;
  if(ibox){ b=malloc(4*sizeof(int)); memcpy(b,ibox,4*sizeof(int)); }
  else b=roi_bbox(image);
  if(b){
    int sx=b[0],sy=b[1],bw=b[2],bh=b[3];
    if(prism_flag_mix){ int dx=sx%2,dy=sy%2; sx-=dx; sy-=dy; bw+=dx; bh+=dy; }
    CImg* c=roi_crop(image,sx,sy,bw,bh);
    int m=c->w>c->h?c->w:c->h;
    if(m<400 && !prism_flag_mix){ CImg* u=upNN(c,fmin(6,400.0/m)); cimg_free(c); c=u; }
    int rc=wrk(c,out);
    cimg_free(c);
    if(rc==0){ free(b); return 0; }
    /* catch: stopped rethrows; else small-code directInitial fallback */
    if(prism_cap_stopped){ free(b); return 1; }
    if(direct_initial && !prism_flag_mix && prism_fb_ms==450 && (bw>bh?bw:bh)<260){
      double sv=prism_fb_ms;
      prism_flag_mix=1; prism_flag_direct=1; prism_fb_ms=6000;
      rc=wrk(image,out);
      prism_flag_mix=0; prism_flag_direct=0; prism_fb_ms=sv;
      if(rc==0){ free(b); return 0; }
      if(prism_cap_stopped){ free(b); return 1; } /* /stopped|already/ rethrows */
    }
    free(b);
    /* any other failure falls through to the full image */
  }
  return wrk(image,out)?(prism_cap_stopped?1:-1):0;
}
static int roi_read(const CImg* image, PrismRead* out){ return roi_read2(image,out,NULL,0); }

/* ---------- front-stats heuristic (fr-new 523, unchanged in e0ec151) ---------- */
static void front_stats(const CImg* img, const char* front[3], int* nfront, double* out_aniso, double* out_grad){
  int W=img->w,H=img->h; const uint8_t* D=img->px;
  uint32_t hh[256]={0}, hn[1100]={0};
  double sm=0,gxs=0,gys=0,sts=0;
  int32_t* rowL=(int32_t*)calloc((size_t)W*3,4);
  for(int y=0;y<H;y++)for(int x=0;x<W;x++){
    size_t p=((size_t)y*W+x)*4; int s=D[p]+D[p+1]+D[p+2];
    rowL[(y%3)*W+x]=s; hh[(int)jsround(s/3.0)]++;
    sts+=fmax(D[p],fmax(D[p+1],D[p+2]))-fmin(D[p],fmin(D[p+1],D[p+2])); sm+=s;
    if(x>0)gxs+=abs(s-rowL[(y%3)*W+x-1]);
    if(y>0)gys+=abs(s-rowL[((y+2)%3)*W+x]);
    if(y>1&&x>0&&x<W-1){
      int c=rowL[((y+2)%3)*W+x];
      int l=abs(4*c-rowL[((y+2)%3)*W+x-1]-rowL[((y+2)%3)*W+x+1]
                -rowL[((y+1)%3)*W+x]-rowL[(y%3)*W+x]);
      hn[l<1099?l:1099]++; } }
  free(rowL);
  double N=(double)W*H, mean=sm/N/3, gx=gxs/((W-1)*H)/3, gy=gys/(W*(H-1))/3;
  double grad=(gx+gy)/2, aniso=fmax(gx,gy)/(fmin(gx,gy)+1e-6);
  if(out_aniso)*out_aniso=aniso; if(out_grad)*out_grad=grad;
  long c=0; int p98=255;
  for(int i=0;i<256;i++){c+=hh[i]; if(c>=.98*N){p98=i;break;}}
  double nz=0; c=0; long tot=0;
  for(int i=0;i<1100;i++)tot+=hn[i];
  for(int i=0;i<1100;i++){c+=hn[i]; if(c>=tot/2.0){nz=i/3.0;break;}}
  *nfront=0;
  if(mean<30&&p98<45){ if(nz<15.2){front[0]="llb";front[1]="liftdn";}
    else{front[0]="liftdn";front[1]="llb";} *nfront=2; }
  else if(nz>15){ front[0]="liftdn"; *nfront=1; }
  else if(sts/N>=44&&p98>=228&&p98<=240&&nz>=3&&nz<=3.6){
    front[0]="calmedon";front[1]="gs3a2";front[2]="lr2"; *nfront=3; }
  else if(grad<1.6&&nz<3.5){
    if(aniso>=1.4){front[0]="mlg19";front[1]="mlg31";front[2]="gs3a2";}
    else{front[0]="calmedon";front[1]="gs3a2";front[2]="mlg31";}
    *nfront=3; }
}

/* ---------- chain driver: AsyncPrismReader.read (e0ec151 511 + 519-520 wrappers) ---------- */
static void flags_reset(void){
  prism_flag_calmed=0; prism_flag_dd=0; prism_flag_pq=0; prism_flag_veil=0; prism_flag_mix=0;
  prism_flag_direct=0;
}
int prism_chain_read(const uint8_t* rgba, int w, int h, PrismRead* out){
  static const char* chain0[27]={"cenon","llb","zoom","mlg19","mlg31","gl5","gl3","liftdn",
    "crplain","zoomauto","zooman","gl6","gl7","gln","calmedon","gs3a2","deblkS","zoomw",
    "mlw19","mlw31","lr2","veil","ml112","ml45","ml0","ml90","ml135"};
  CImg* img=cimg_new(w,h); memcpy(img->px,rgba,(size_t)w*h*4);
  flags_reset(); budget_t0=-1; prism_cap_stopped=0;
  prism_page_cap_s=wall_s()+6.0; /* __overallCap147 wrapper */
  int r=-1;
  /* attempt 1: fb=450, __directInitial, precomputed __initialBox/__small */
  int* ibox=roi_bbox(img);
  const int small = ibox && (ibox[2]>ibox[3]?ibox[2]:ibox[3])<260;
  prism_fb_ms=450;
  r=roi_read2(img,out,ibox,1);
  prism_fb_ms=0;
  if(ibox){ free(ibox); ibox=NULL; }
  if(r==0) goto done;
  if(prism_cap_stopped) goto done; /* stopped rethrows */
  r=-1;
  /* glare fast pre-chain (skipped for small codes) */
  {
    const char* fast[5]; int nfast=0;
    int* b2=roi_bbox(img);
    const int skipg = b2 && (b2[2]>b2[3]?b2[2]:b2[3])<260;
    if(b2)free(b2);
    if(!skipg){
      const uint8_t* D=img->px; double sum=0; long n=0,dark=0,clip=0,texture=0;
      uint32_t hh[256]={0};
      for(size_t k=0;k<(size_t)w*h*4;k+=64){
        double v=(D[k]+D[k+1]+D[k+2])/3.0; hh[(int)jsround(v)]++; sum+=v; n++;
        if(v<15)dark++; if(v>254)clip++;
        if(k>=4){ double pv=(D[k-4]+D[k-3]+D[k-2])/3.0; if(fabs(v-pv)>=1.5)texture++; }
      }
      int p98=255; long q=0;
      for(int j=0;j<256;j++){ q+=hh[j]; if(q>=.98*n){ p98=j; break; } }
      if(p98>=245 && (double)dark/n<.0001 && (double)clip/n>.03 && (double)texture/n>.5){
        fast[0]="gl7"; fast[1]="cenon"; fast[2]="gln"; fast[3]="veil"; fast[4]="veilcalm";
        nfast=5;
      }
    }
    for(int i=0;i<nfast;i++){
      const char* nm=fast[i]; CImg* tmp=NULL;
      if(!strcmp(nm,"veilcalm")){ prism_flag_calmed=1; tmp=apply_filter("veil",img); }
      else tmp=apply_filter(nm,img);
      if(tmp){
        prism_fb_ms = !strncmp(nm,"veil",4) ? 1000 : !strcmp(nm,"gln") ? 450 : 300;
        r=roi_read2(tmp,out,NULL,0);
        prism_fb_ms=0;
        cimg_free(tmp);
      }
      prism_flag_calmed=0; prism_flag_dd=0; prism_flag_pq=0; prism_flag_veil=0;
      if(r==0) goto done;
      if(prism_cap_stopped) goto done;
    }
  }
  /* small-code pre-chain: dark liftdn attempt, then direct mix attempt */
  if(small){
    const uint8_t* D=img->px; double sm=0,hi=0; long nn=0;
    for(size_t k=0;k<(size_t)w*h*4;k+=64){
      double v=(D[k]+D[k+1]+D[k+2])/3.0; sm+=v; if(v>hi)hi=v; nn++;
    }
    if(sm/nn<90 && hi<180){
      CImg* tmp=apply_filter("liftdn",img);
      if(tmp){
        prism_fb_ms=450; r=roi_read2(tmp,out,NULL,0); prism_fb_ms=0;
        cimg_free(tmp);
        if(r==0) goto done;
        if(prism_cap_stopped) goto done;
      }
    }
    prism_flag_mix=1; prism_fb_ms=6000;
    r=roi_read2(img,out,NULL,0);
    prism_flag_mix=0; prism_fb_ms=0;
    if(r==0) goto done;
    if(prism_cap_stopped) goto done;
  }
  /* front-stats heuristic + calmedon pre-chains (e0ec151 519) */
  {
    const char* front[3]; int nfront=0; double aniso=0, grad=0;
    front_stats(img,front,&nfront,&aniso,&grad);
    char fs[96]="";
    for(int i=0;i<nfront;i++){ if(i)strncat(fs,",",sizeof(fs)-strlen(fs)-1);
      strncat(fs,front[i],sizeof(fs)-strlen(fs)-1); }
    if(!strcmp(fs,"calmedon,gs3a2,lr2")){
      const int pc=prism_flag_calmed; prism_flag_calmed=1;
      const char* pre[2]={"gs3a2","lr2"};
      for(int i=0;i<2;i++){
        CImg* im=apply_filter(pre[i],img);
        if(!im)continue;
        prism_fb_ms=450; r=roi_read2(im,out,NULL,0); prism_fb_ms=0;
        cimg_free(im);
        if(r==0){ prism_flag_calmed=pc; goto done; }
        if(prism_cap_stopped){ prism_flag_calmed=pc; goto done; }
      }
      prism_flag_calmed=pc; prism_fb_ms=0;
    }
    if(!strcmp(fs,"calmedon,gs3a2,mlg31") && aniso<1.07){
      const int pc=prism_flag_calmed; prism_flag_calmed=1;
      CImg* im=apply_filter("gs3a2",img);
      if(im){
        prism_fb_ms=450; r=roi_read2(im,out,NULL,0); prism_fb_ms=0;
        cimg_free(im);
        if(r==0){ prism_flag_calmed=pc; goto done; }
        if(prism_cap_stopped){ prism_flag_calmed=pc; goto done; }
      }
      prism_flag_calmed=pc; prism_fb_ms=0;
    }
    if(!strcmp(fs,"calmedon,gs3a2,mlg31") && aniso>=1.2 && grad>=1.35){
      const int pc=prism_flag_calmed; prism_flag_calmed=1;
      CImg* im=apply_filter("mlw19",img);
      if(im){
        prism_fb_ms=450; r=roi_read2(im,out,NULL,0); prism_fb_ms=0;
        cimg_free(im);
        if(r==0){ prism_flag_calmed=pc; goto done; }
        if(prism_cap_stopped){ prism_flag_calmed=pc; goto done; }
      }
      prism_flag_calmed=pc; prism_fb_ms=0;
    }
    const int probe = !strcmp(fs,"calmedon,gs3a2,mlg31");
    const char* chain[31]; int nc=0;
    if(probe)chain[nc++]="mlg31probe";
    for(int i=0;i<nfront;i++)chain[nc++]=front[i];
    for(int i=0;i<27;i++){ int dupe=0;
      for(int j=0;j<nfront;j++)if(!strcmp(chain0[i],front[j]))dupe=1;
      if(!dupe)chain[nc++]=chain0[i]; }
    const char* oklist[31]; int nok=0;
    const double chain_t0=wall_s(); /* page __t0: 20s wall cap spans both passes */
    prism_fb_ms=450; /* chain start: __fastBudget=450 */
    for(int i=0;i<nc;i++){
      if(wall_s()>prism_page_cap_s) goto done; /* page throws stopped */
      if(wall_s()-chain_t0>20.0)break;
      const char* nm=chain[i];
      CImg* im2=apply_filter(nm,img);
      if(!im2)continue;
      if(strcmp(nm,"cenon")&&strcmp(nm,"veil"))oklist[nok++]=nm;
      r=roi_read(im2,out);
      if(r==0){ cimg_free(im2); goto done; }
      cimg_free(im2);
      if(prism_cap_stopped) goto done;
      if(!strcmp(nm,"cenon")){ prism_flag_dd=0; prism_flag_pq=0; }
      if(!strcmp(nm,"veil")){ prism_flag_veil=0; prism_flag_pq=0; }
    }
    prism_flag_calmed=0; /* page resets __calmed10 before the second pass */
    budget_t0=-1; /* page __budgetReset() between passes */
    for(int i=0;i<nok;i++){
      if(wall_s()>prism_page_cap_s) goto done;
      if(wall_s()-chain_t0>20.0)break;
      CImg* im3=apply_filter(oklist[i],img);
      if(!im3)continue;
      r=roi_read(im3,out);
      if(r==0){ cimg_free(im3); goto done; }
      cimg_free(im3);
      if(prism_cap_stopped) goto done;
    }
  }
  /* final direct mix attempt for non-small codes (e0ec151: moved after the chain) */
  if(!small){
    prism_flag_mix=1; prism_fb_ms=6000;
    r=roi_read2(img,out,NULL,0);
    prism_flag_mix=0; prism_fb_ms=0;
  }
done:
  flags_reset();
  prism_page_cap_s=0;
  cimg_free(img);
  return r==0?0:-1;
}

/* ---- test hooks (not part of the shipped API) ---- */
CImg* prism_chain_apply(const char* nm, const CImg* img){ return apply_filter(nm, img); }
