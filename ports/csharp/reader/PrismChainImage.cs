// Comb Code page-side image transforms. C# translation of prism_chain.c.
// Smooth canvas resizing uses the C port's Mitchell approximation, not browser-pixel parity.
using System;
using System.Collections.Generic;
namespace Prism.Reader
{
    internal sealed class ChainImage
    {
        public int W, H;
        public byte[] Px;
        public ChainImage(int w, int h) { W=w; H=h; Px=new byte[checked(w*h*4)]; }
        public ChainImage(int w, int h, byte[] px) { W=w; H=h; Px=px; }
    }
    internal static partial class Chain
    {
        private static int Round(double x) => (int)Math.Floor(x+0.5);
        private static byte U8(double x) => !(x>0)?(byte)0:x>255?(byte)255:(byte)Math.Round(x,MidpointRounding.ToEven);
        private static double budgetT0=-1;
        private static bool BudgetOk() { if(budgetT0<0)budgetT0=Budget.Now(); return Budget.Now()-budgetT0<14; }
        private static ChainImage Crop(ChainImage a,int sx,int sy,int w,int h)
        {
            var o=new ChainImage(w,h);
            for(int y=0;y<h;y++)for(int x=0;x<w;x++)
            { int yy=Math.Clamp(sy+y,0,a.H-1),xx=Math.Clamp(sx+x,0,a.W-1);
              Array.Copy(a.Px,(yy*a.W+xx)*4,o.Px,(y*w+x)*4,4); }
            return o;
        }
        private static ChainImage UpNN(ChainImage a,double s)
        {
            int w=Round(a.W*s),h=Round(a.H*s);var o=new ChainImage(w,h);
            for(int y=0;y<h;y++)for(int x=0;x<w;x++)
            { int p=(Math.Min((int)(y/s),a.H-1)*a.W+Math.Min((int)(x/s),a.W-1))*4,q=(y*w+x)*4;
              Array.Copy(a.Px,p,o.Px,q,3);o.Px[q+3]=255; }
            return o;
        }
        private static double Mitchell(double x)
        {
            const double B=1.0/3,C=1.0/3;x=Math.Abs(x);
            if(x<1)return ((12-9*B-6*C)*x*x*x+(-18+12*B+6*C)*x*x+(6-2*B))/6;
            if(x<2)return ((-B-6*C)*x*x*x+(6*B+30*C)*x*x+(-12*B-48*C)*x+(8*B+24*C))/6;
            return 0;
        }
        private static ChainImage Resize(ChainImage a,int nw,int nh,bool smooth=true)
        {
            int w=a.W,h=a.H;var o=new ChainImage(nw,nh);
            if(!smooth)
            {
                for(int y=0;y<nh;y++)for(int x=0;x<nw;x++)
                { int sy=Math.Min(h-1,(int)Math.Floor((y+0.5)*h/nh)),sx=Math.Min(w-1,(int)Math.Floor((x+0.5)*w/nw));
                  int p=(sy*w+sx)*4,q=(y*nw+x)*4;Array.Copy(a.Px,p,o.Px,q,3);o.Px[q+3]=255; }
                return o;
            }
            var t=new double[nw*h*3];double xs=(double)w/nw,ys=(double)h/nh;
            for(int y=0;y<h;y++)for(int x=0;x<nw;x++)
            {
                double cx=(x+0.5)*xs-0.5,ws=0;double[] sum=new double[3];
                for(int j=(int)Math.Ceiling(cx-2);j<=(int)Math.Floor(cx+2);j++)
                { double wt=Mitchell(cx-j);if(wt==0)continue;int p=(y*w+Math.Clamp(j,0,w-1))*4;
                  for(int c=0;c<3;c++)sum[c]+=a.Px[p+c]*wt;ws+=wt; }
                for(int c=0;c<3;c++)t[(y*nw+x)*3+c]=ws!=0?sum[c]/ws:0;
            }
            for(int y=0;y<nh;y++)for(int x=0;x<nw;x++)
            {
                double cy=(y+0.5)*ys-0.5,ws=0;double[] sum=new double[3];
                for(int j=(int)Math.Ceiling(cy-2);j<=(int)Math.Floor(cy+2);j++)
                { double wt=Mitchell(cy-j);if(wt==0)continue;int p=(Math.Clamp(j,0,h-1)*nw+x)*3;
                  for(int c=0;c<3;c++)sum[c]+=t[p+c]*wt;ws+=wt; }
                int q=(y*nw+x)*4;for(int c=0;c<3;c++)o.Px[q+c]=U8(ws!=0?sum[c]/ws:0);o.Px[q+3]=255;
            }
            return o;
        }
        private static ChainImage ZoomCrop(ChainImage a,double frac,double scale)
        { int s=Round(Math.Min(a.W,a.H)*frac),x=Round((a.W-s)/2.0),y=Round((a.H-s)/2.0),n=Round(s*scale);return Resize(Crop(a,x,y,s,s),n,n); }
        private static ChainImage Lift(ChainImage a)
        {
            int n=a.W*a.H;var hist=new int[256];var d=a.Px;
            for(int i=0;i<n;i++){int p=i*4;hist[(d[p]*299+d[p+1]*587+d[p+2]*114)/1000]++;}
            double acc=0,th=n*0.98;int hi=255;
            for(int v=0;v<256;v++){acc+=hist[v];if(acc>=th){hi=v;break;}}
            double g=255.0/Math.Max(30,hi);var o=new ChainImage(a.W,a.H);
            for(int p=0;p<d.Length;p+=4){for(int c=0;c<3;c++)o.Px[p+c]=U8(Math.Min(255,d[p+c]*g));o.Px[p+3]=255;}
            return o;
        }
        private static ChainImage LiftDn(ChainImage a)
        {
            a=Lift(a);int w=a.W,h=a.H;var d=a.Px;int[] wt={1,4,6,4,1};var tmp=new float[w*h*3];var o=new ChainImage(w,h);
            for(int y=0;y<h;y++)for(int x=0;x<w;x++)
            { double[] s=new double[3];double sw=0;for(int dx=-2;dx<=2;dx++){int p=(y*w+Math.Clamp(x+dx,0,w-1))*4,k=wt[dx+2];for(int c=0;c<3;c++)s[c]+=d[p+c]*k;sw+=k;}
              for(int c=0;c<3;c++)tmp[(y*w+x)*3+c]=(float)(s[c]/sw); }
            for(int y=0;y<h;y++)for(int x=0;x<w;x++)
            { double[] s=new double[3];double sw=0;for(int dy=-2;dy<=2;dy++){int p=(Math.Clamp(y+dy,0,h-1)*w+x)*3,k=wt[dy+2];for(int c=0;c<3;c++)s[c]+=tmp[p+c]*k;sw+=k;}
              int q=(y*w+x)*4;for(int c=0;c<3;c++)o.Px[q+c]=U8(s[c]/sw);o.Px[q+3]=255; }
            return o;
        }
        private static ChainImage Unsharp(ChainImage a,double amt)
        {
            int w=a.W,h=a.H;var d=a.Px;var o=new ChainImage(w,h);
            for(int y=0;y<h;y++)for(int x=0;x<w;x++)
            { int p=(y*w+x)*4;for(int c=0;c<3;c++){double s=0;int n=0;for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++)
              {int yy=y+dy,xx=x+dx;if(yy>=0&&yy<h&&xx>=0&&xx<w){s+=d[(yy*w+xx)*4+c];n++;}}
              s/=n;o.Px[p+c]=U8(Math.Clamp(d[p+c]+amt*(d[p+c]-s),0,255));}o.Px[p+3]=255; }
            return o;
        }
        private static (int,int,int) GridBest(ChainImage a)
        {
            int w=a.W,h=a.H,gw=Math.Max(32,Round(w/8.0)),gh=Math.Max(32,Round(h/8.0));var g=new float[gw*gh];var d=a.Px;
            for(int y=0;y<gh;y++)for(int x=0;x<gw;x++)
            {int xx=Math.Min(w-2,Round((double)x*w/gw)),yy=Math.Min(h-2,Round((double)y*h/gh)),p=(yy*w+xx)*4,p2=p+4,p3=p+4*w;
             double l=.299*d[p]+.587*d[p+1]+.114*d[p+2],lx=.299*d[p2]+.587*d[p2+1]+.114*d[p2+2],ly=.299*d[p3]+.587*d[p3+1]+.114*d[p3+2];g[y*gw+x]=(float)(Math.Abs(l-lx)+Math.Abs(l-ly));}
            double best=-1;int bx=0,by=0,bs=0;
            foreach(int side in new[]{50,80,120,170})
            {int sg=Math.Max(3,Round((double)side/w*gw));for(int y=0;y+sg<=gh;y+=2)for(int x=0;x+sg<=gw;x+=2)
             {double s=0;for(int yy=y;yy<y+sg;yy++)for(int xx=x;xx<x+sg;xx++)s+=g[yy*gw+xx];double norm=s/(sg*sg);if(best<0||norm>best){best=norm;bx=x;by=y;bs=sg;}}}
            return (bx,by,bs);
        }
        private static ChainImage ZoomAuto(ChainImage a,bool nn)
        {
            int w=a.W,h=a.H,gw=Math.Max(32,Round(w/8.0)),gh=Math.Max(32,Round(h/8.0));var (gx,gy,sg)=GridBest(a);
            double px=(double)gx/gw*w,py=(double)gy/gh*h,ps=(double)sg/gw*w,m=ps*0.8;
            int x0=Math.Max(0,Round(px-m)),y0=Math.Max(0,Round(py-m)),side=Math.Min(Math.Min(w-x0,h-y0),Round(ps+2*m));
            int n=Math.Min(nn?1400:1200,Round(side*(nn?6:5)));var r=Resize(Crop(a,x0,y0,side,side),n,n,!nn);return nn?r:Unsharp(r,1);
        }
        private static ChainImage CrPlain(ChainImage a)
        {
            int w=a.W,h=a.H,n=w*h;var d=a.Px;var lum=new float[n];var amp=new float[n];var tmp=new float[n];var bl=new float[n];
            for(int i=0,p=0;i<n;i++,p+=4){double r=d[p],g=d[p+1],b=d[p+2];lum[i]=(float)((r+g+b)/3);amp[i]=(float)(Math.Max(r,Math.Max(g,b))-Math.Min(r,Math.Min(g,b)));}
            int rad=Math.Max(4,Round(Math.Min(w,h)/12.0));
            for(int y=0;y<h;y++){double s=0;for(int x=0;x<w;x++){if(x+rad<w)s+=amp[y*w+x+rad];if(x-rad-1>=0)s-=amp[y*w+x-rad-1];bl[y*w+x]=(float)(s/(Math.Min(w-1,x+rad)-Math.Max(0,x-rad-1)));}}
            for(int x=0;x<w;x++){double s=0;for(int y=0;y<h;y++){if(y+rad<h)s+=bl[(y+rad)*w+x];if(y-rad-1>=0)s-=bl[(y-rad-1)*w+x];tmp[y*w+x]=(float)(s/(Math.Min(h-1,y+rad)-Math.Max(0,y-rad-1)));}}
            var o=new ChainImage(w,h);
            for(int i=0,p=0;i<n;i++,p+=4){double k=Math.Min(6,Math.Max(1,90/Math.Max(18.0,tmp[i]))),l=lum[i];if(l<190)k=1;
             double r=l+(d[p]-l)*k,g=l+(d[p+1]-l)*k,b=l+(d[p+2]-l)*k,m=Math.Max(r,Math.Max(g,b));if(m>255){double s=255/m;r*=s;g*=s;b*=s;}
             o.Px[p]=U8(r);o.Px[p+1]=U8(g);o.Px[p+2]=U8(b);o.Px[p+3]=255;}
            return o;
        }
        private static float[] Gk(double sig,out int r)
        {
            r=Math.Min(16,(int)Math.Ceiling(sig*3));var k=new float[2*r+1];double s=0;
            for(int i=-r;i<=r;i++){double v=JsMath.Exp(-(double)i*i/(2*sig*sig));k[i+r]=(float)v;s+=v;}
            for(int i=0;i<k.Length;i++)k[i]=(float)(k[i]/s);return k;
        }
        private static float[] Cv1(float[] src,int w,int h,float[] k,int r,bool horiz)
        {
            var o=new float[w*h*3];
            for(int y=0;y<h;y++)for(int x=0;x<w;x++)
            {double s0=0,s1=0,s2=0;for(int i=-r;i<=r;i++){int xx=horiz?Math.Clamp(x+i,0,w-1):x,yy=horiz?y:Math.Clamp(y+i,0,h-1),p=(yy*w+xx)*3;double wt=k[i+r];s0+=src[p]*wt;s1+=src[p+1]*wt;s2+=src[p+2]*wt;}
             int b=(y*w+x)*3;o[b]=(float)s0;o[b+1]=(float)s1;o[b+2]=(float)s2;}
            return o;
        }
        private static float[] GConv(float[] src,int w,int h,double sig)
        {var k=Gk(sig,out int r);return Cv1(Cv1(src,w,h,k,r,true),w,h,k,r,false);}
        private static float[] ToF(ChainImage a)
        {var f=new float[a.W*a.H*3];for(int i=0,j=0;i<a.Px.Length;i+=4,j+=3)for(int c=0;c<3;c++)f[j+c]=a.Px[i+c];return f;}
        private static ChainImage ToImg(float[] f,int w,int h)
        {var o=new ChainImage(w,h);for(int i=0,j=0;j<f.Length;i+=4,j+=3){for(int c=0;c<3;c++)o.Px[i+c]=U8(Math.Clamp((double)f[j+c],0,255));o.Px[i+3]=255;}return o;}
        private static ChainImage UnsharpG(ChainImage a,double sig,double amt)
        {var f=ToF(a);var bl=GConv(f,a.W,a.H,sig);for(int i=0;i<f.Length;i++)f[i]=(float)(f[i]+amt*(f[i]-bl[i]));return ToImg(f,a.W,a.H);}
        private static ChainImage LrG(ChainImage a,double sig,int iters)
        {
            int w=a.W,h=a.H;var y=ToF(a);var est=(float[])y.Clone();var k=Gk(sig,out int r);
            for(int it=0;it<iters;it++){var c=Cv1(Cv1(est,w,h,k,r,true),w,h,k,r,false);var ratio=new float[y.Length];
              for(int i=0;i<y.Length;i++)ratio[i]=(float)(y[i]/Math.Max(8.0,c[i]));var cr=Cv1(Cv1(ratio,w,h,k,r,true),w,h,k,r,false);
              for(int i=0;i<y.Length;i++)est[i]=(float)Math.Clamp((double)est[i]*cr[i],0,255);}
            return ToImg(est,w,h);
        }
    }
}
