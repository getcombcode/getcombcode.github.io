// Comb Code retry-chain saliency, motion analysis and deconvolution.
using System;
using System.Collections.Generic;
namespace Prism.Reader
{
    internal static partial class Chain
    {
        private static int[] SaliencyBox(ChainImage a,double margin,double maxArea)
        {
            int w=a.W,h=a.H,g=Math.Max(1,(int)Math.Floor(Math.Max(w,h)/200.0)),gw=(w+g-1)/g,gh=(h+g-1)/g,n=gw*gh;
            var px=new byte[n*3];var hist=new int[3,256];var med=new int[3];
            for(int y=0;y<gh;y++)for(int x=0;x<gw;x++)for(int c=0;c<3;c++){byte v=a.Px[(y*g*w+x*g)*4+c];px[(y*gw+x)*3+c]=v;hist[c,v]++;}
            for(int c=0;c<3;c++){int s=0;med[c]=255;for(int v=0;v<256;v++){s+=hist[c,v];if(s>(n>>1)){med[c]=v;break;}}}
            var mask=new bool[n];var den=new bool[n];var lab=new int[n];Array.Fill(lab,-1);var sizes=new List<int>();var stk=new int[n];
            for(int i=0;i<n;i++)mask[i]=Math.Abs(px[i*3]-med[0])+Math.Abs(px[i*3+1]-med[1])+Math.Abs(px[i*3+2]-med[2])>90;
            for(int y=0;y<gh;y++)for(int x=0;x<gw;x++)if(mask[y*gw+x])
            {int count=0;for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++){int yy=y+dy,xx=x+dx;if(yy>=0&&yy<gh&&xx>=0&&xx<gw&&mask[yy*gw+xx])count++;}den[y*gw+x]=count>=3;}
            for(int y=0;y<gh;y++)for(int x=0;x<gw;x++)
            {
                int p=y*gw+x;if(!den[p]||lab[p]>=0)continue;int id=sizes.Count,sz=0,sp=0;stk[sp++]=p;lab[p]=id;
                while(sp>0){int q=stk[--sp],cx=q%gw,cy=q/gw;sz++;
                  int[] nb={cx+1<gw?q+1:-1,cx>0?q-1:-1,cy+1<gh?q+gw:-1,cy>0?q-gw:-1};
                  foreach(int v in nb)if(v>=0&&den[v]&&lab[v]<0){lab[v]=id;stk[sp++]=v;}}
                sizes.Add(sz);
            }
            if(sizes.Count==0)return null;int best=0;for(int i=1;i<sizes.Count;i++)if(sizes[i]>sizes[best])best=i;if(sizes[best]<16)return null;
            int x0=gw,x1=0,y0=gh,y1=0;
            for(int y=0;y<gh;y++)for(int x=0;x<gw;x++)if(lab[y*gw+x]==best){x0=Math.Min(x0,x);x1=Math.Max(x1,x);y0=Math.Min(y0,y);y1=Math.Max(y1,y);}
            int bw=(x1-x0+1)*g,bh=(y1-y0+1)*g,mg=Round(Math.Max(bw,bh)*margin);double cx2=x0*g+bw/2.0,cy2=y0*g+bh/2.0,s2=Math.Max(bw,bh)+2*mg;
            int sx=Math.Max(0,Round(cx2-s2/2)),sy=Math.Max(0,Round(cy2-s2/2)),ex=Math.Min(w,Round(cx2+s2/2)),ey=Math.Min(h,Round(cy2+s2/2));
            if((double)(ex-sx)*(ey-sy)>maxArea*w*h)return null;return new[]{sx,sy,ex-sx,ey-sy};
        }
        private static ChainImage SaliencyCrop(ChainImage a)
        {var b=SaliencyBox(a,.15,.6);return b==null?a:Crop(a,b[0],b[1],b[2],b[3]);}
        private static double lastRatio;
        private static int MotionAngle(ChainImage a)
        {
            int w=a.W,h=a.H;var d=a.Px;var g=new float[w*h];var e=new double[60];
            for(int i=0;i<g.Length;i++)g[i]=(float)(.299*d[i*4]+.587*d[i*4+1]+.114*d[i*4+2]);
            for(int ti=0;ti<60;ti++)
            {double ang=ti*3*Math.PI/180,fx=JsMath.Cos(ang)*3,fy=JsMath.Sin(ang)*3;int ix=(int)Math.Floor(fx),iy=(int)Math.Floor(fy);double ax=fx-ix,ay=fy-iy,s=0;long n=0;
             double w00=(1-ax)*(1-ay),w10=ax*(1-ay),w01=(1-ax)*ay,w11=ax*ay;
             for(int y=Math.Max(0,-iy);y<Math.Min(h-1,h-1-iy);y++)for(int x=Math.Max(0,-ix);x<Math.Min(w-1,w-1-ix);x++)
             {int q=(y+iy)*w+x+ix;s+=Math.Abs(g[y*w+x]-((double)g[q]*w00+g[q+1]*w10+g[q+w]*w01+g[q+w+1]*w11));n++;}e[ti]=s/Math.Max(1,n);}
            int best=0;double bv=1e9;for(int i=0;i<60;i++){double r=e[i]/e[(i+30)%60];if(r<bv){bv=r;best=i;}}lastRatio=bv;return best*3;
        }
        private static void Fft1(double[] re,double[] im,int n,bool inv)
        {
            for(int i=1,j=0;i<n;i++){int bit=n>>1;for(;(j&bit)!=0;bit>>=1)j^=bit;j^=bit;if(i<j){(re[i],re[j])=(re[j],re[i]);(im[i],im[j])=(im[j],im[i]);}}
            for(int len=2;len<=n;len<<=1){double ang=2*Math.PI/len*(inv?1:-1),wr=JsMath.Cos(ang),wi=JsMath.Sin(ang);
              for(int i=0;i<n;i+=len){double cr=1,ci=0;for(int j=0;j<len/2;j++){int a=i+j,b=a+len/2;double xr=re[b]*cr-im[b]*ci,xi=re[b]*ci+im[b]*cr;
                re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi;double t=cr*wr-ci*wi;ci=cr*wi+ci*wr;cr=t;}}}
            if(inv)for(int i=0;i<n;i++){re[i]/=n;im[i]/=n;}
        }
        private static void Fft2(double[] re,double[] im,int n,bool inv)
        {
            var rr=new double[n];var ri=new double[n];
            for(int y=0;y<n;y++){Array.Copy(re,y*n,rr,0,n);Array.Copy(im,y*n,ri,0,n);Fft1(rr,ri,n,inv);Array.Copy(rr,0,re,y*n,n);Array.Copy(ri,0,im,y*n,n);}
            for(int x=0;x<n;x++){for(int y=0;y<n;y++){rr[y]=re[y*n+x];ri[y]=im[y*n+x];}Fft1(rr,ri,n,inv);for(int y=0;y<n;y++){re[y*n+x]=rr[y];im[y*n+x]=ri[y];}}
        }
        private static ChainImage WienerLine(ChainImage a,int length,double angle,double nsr)
        {
            int w=a.W,h=a.H,n=1;while(n<Math.Max(w,h))n<<=1;int nn=checked(n*n);double ang=angle*Math.PI/180,dx=JsMath.Cos(ang),dy=JsMath.Sin(ang),tot=0;
            var kr=new double[nn];var ki=new double[nn];int[,] u={{0,0},{1,0},{0,1},{1,1}};
            for(double t=-(length-1)/2.0;t<=(length-1)/2.0+1e-9;t+=.25)
            {double fx=dx*t,fy=dy*t;int x0=(int)Math.Floor(fx),y0=(int)Math.Floor(fy);double ax=fx-x0,ay=fy-y0;double[] ws={(1-ax)*(1-ay),ax*(1-ay),(1-ax)*ay,ax*ay};
             for(int j=0;j<4;j++){int yy=((y0+u[j,1])%n+n)%n,xx=((x0+u[j,0])%n+n)%n;kr[yy*n+xx]+=ws[j];tot+=ws[j];}}
            for(int i=0;i<nn;i++)kr[i]/=tot;Fft2(kr,ki,n,false);var o=new ChainImage(w,h);var re=new double[nn];var im=new double[nn];
            for(int c=0;c<3;c++){Array.Clear(im);for(int y=0;y<n;y++)for(int x=0;x<n;x++)re[y*n+x]=a.Px[(Math.Min(y,h-1)*w+Math.Min(x,w-1))*4+c];Fft2(re,im,n,false);
             for(int i=0;i<nn;i++){double k2=kr[i]*kr[i]+ki[i]*ki[i]+nsr,r=re[i]*kr[i]+im[i]*ki[i],m=im[i]*kr[i]-re[i]*ki[i];re[i]=r/k2;im[i]=m/k2;}
             Fft2(re,im,n,true);for(int y=0;y<h;y++)for(int x=0;x<w;x++)o.Px[(y*w+x)*4+c]=U8(Math.Clamp(re[y*n+x],0,255));}
            for(int i=3;i<o.Px.Length;i+=4)o.Px[i]=255;return o;
        }
        private static float[] LineConv(float[] src,int w,int h,List<(int,int)> offs)
        {
            var o=new float[src.Length];double kw=1.0/offs.Count;
            for(int y=0;y<h;y++)for(int x=0;x<w;x++){double s0=0,s1=0,s2=0;foreach(var (dx,dy) in offs)
              {int p=(Math.Clamp(y+dy,0,h-1)*w+Math.Clamp(x+dx,0,w-1))*3;s0+=src[p];s1+=src[p+1];s2+=src[p+2];}
              int b=(y*w+x)*3;o[b]=(float)(s0*kw);o[b+1]=(float)(s1*kw);o[b+2]=(float)(s2*kw);}return o;
        }
        private static ChainImage LrLine(ChainImage a,int length,double angle,int iters)
        {
            double ang=angle*Math.PI/180,dx=JsMath.Cos(ang),dy=JsMath.Sin(ang);var offs=new List<(int,int)>();
            for(int t=-(length-1)/2;t<=(length-1)/2;t++){var v=(Round(dx*t),Round(dy*t));if(!offs.Contains(v))offs.Add(v);}
            var y=ToF(a);var est=(float[])y.Clone();
            for(int it=0;it<iters;it++){var c=LineConv(est,a.W,a.H,offs);var ratio=new float[y.Length];for(int i=0;i<y.Length;i++)ratio[i]=(float)(y[i]/Math.Max(8.0,c[i]));
              var cr=LineConv(ratio,a.W,a.H,offs);for(int i=0;i<y.Length;i++)est[i]=(float)Math.Clamp((double)est[i]*cr[i],0,255);}
            return ToImg(est,a.W,a.H);
        }
        private static ChainImage Ml(ChainImage a,double ang)
        {if(!BudgetOk())return null;return LrLine(SaliencyCrop(a),19,ang,8);}
        private static ChainImage Mlw(ChainImage a,int length,bool gated)
        {
            if(!gated&&!BudgetOk())return null;var c=SaliencyCrop(a);int ang=MotionAngle(c);
            if(gated){if(!(lastRatio<.72)||!BudgetOk())return null;Flags.Calmed=1;}
            return WienerLine(c,length,ang,.003);
        }
    }
}
