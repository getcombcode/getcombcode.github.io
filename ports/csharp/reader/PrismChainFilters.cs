// Comb Code retry-chain low-light and glare transforms.
using System;
namespace Prism.Reader
{
    internal static partial class Chain
    {
        private static ChainImage Llb(ChainImage a)
        {
            int w=a.W,h=a.H,n=w*h;var d=a.Px;double sum=0;
            for(int i=0;i<n;i+=7)sum+=d[i*4]+d[i*4+1]+d[i*4+2];if(sum/(Math.Ceiling(n/7.0)*3)>45||!BudgetOk())return null;
            int r=5;var k=new float[11];double ks=0;
            for(int i=-r;i<=r;i++){k[i+r]=(float)JsMath.Exp(-(double)i*i/(2*1.5*1.5));ks+=k[i+r];}
            for(int i=0;i<k.Length;i++)k[i]=(float)(k[i]/ks);
            var f=Cv1(Cv1(ToF(a),w,h,k,r,true),w,h,k,r,false);var hist=new int[256];
            for(int i=0;i<f.Length;i++)hist[Math.Clamp(Round(f[i]),0,255)]++;
            double acc=0,pl=n*3.0*.02;int lo=0,hi=255;
            for(int v=0;v<256;v++){acc+=hist[v];if(acc>=pl){lo=v;break;}}
            acc=0;for(int v=255;v>=0;v--){acc+=hist[v];if(acc>=pl){hi=v;break;}}
            if(hi-lo<4)return null;var lut=new byte[256];for(int v=0;v<256;v++)lut[v]=U8(JsMath.Pow(Math.Clamp((double)(v-lo)/(hi-lo),0,1),.6)*255);
            var o=new ChainImage(w,h);for(int i=0;i<n;i++){for(int c=0;c<3;c++)o.Px[i*4+c]=lut[Math.Clamp(Round(f[i*3+c]),0,255)];o.Px[i*4+3]=255;}return o;
        }
        private static float[] LocalMinMax(float[] a,int w,int h,int radius,bool max)
        {
            var t=new float[a.Length];var o=new float[a.Length];
            for(int y=0;y<h;y++)for(int x=0;x<w;x++){double v=max?-1e9:1e9;for(int j=Math.Max(0,x-radius);j<=Math.Min(w-1,x+radius);j++){double b=a[y*w+j];v=max?(v>b?v:b):(v<b?v:b);}t[y*w+x]=(float)v;}
            for(int y=0;y<h;y++)for(int x=0;x<w;x++){double v=max?-1e9:1e9;for(int j=Math.Max(0,y-radius);j<=Math.Min(h-1,y+radius);j++){double b=t[j*w+x];v=max?(v>b?v:b):(v<b?v:b);}o[y*w+x]=(float)v;}return o;
        }
        private static float[] EdgeBlur(float[] a,int w,int h)
        {
            const double sig=7;const int r=14;var k=new float[2*r+1];for(int i=-r;i<=r;i++)k[i+r]=(float)JsMath.Exp(-(double)i*i/(2*sig*sig));
            var t=new float[a.Length];var o=new float[a.Length];
            for(int y=0;y<h;y++)for(int x=0;x<w;x++){double v=0,wt=0;for(int j=-r;j<=r;j++){int xx=x+j;if(xx<0||xx>=w)continue;v+=(double)a[y*w+xx]*k[j+r];wt+=k[j+r];}t[y*w+x]=(float)(v/wt);}
            for(int y=0;y<h;y++)for(int x=0;x<w;x++){double v=0,wt=0;for(int j=-r;j<=r;j++){int yy=y+j;if(yy<0||yy>=h)continue;v+=(double)t[yy*w+x]*k[j+r];wt+=k[j+r];}o[y*w+x]=(float)(v/wt);}return o;
        }
        private static ChainImage Gln(ChainImage a)
        {
            if(!BudgetOk())return null;int w=a.W,h=a.H,hw=w>>1,hh=h>>1,n=hw*hh;var d=a.Px;var lo=new float[3][];var hi=new float[3][];
            for(int c=0;c<3;c++)
            {var ch=new float[n];for(int y=0;y<hh;y++)for(int x=0;x<hw;x++){int p=(2*y*w+2*x)*4+c;ch[y*hw+x]=(float)((d[p]+d[p+4]+d[p+w*4]+d[p+w*4+4])/4.0);}
             lo[c]=EdgeBlur(LocalMinMax(ch,hw,hh,10,false),hw,hh);hi[c]=EdgeBlur(LocalMinMax(ch,hw,hh,10,true),hw,hh);}
            var o=new ChainImage(w,h);
            for(int y=0;y<h;y++){double fy=Math.Min(hh-1.001,Math.Max(0,(y-.5)/2));int y0=(int)fy;double ty=fy-y0;
             for(int x=0;x<w;x++){double fx=Math.Min(hw-1.001,Math.Max(0,(x-.5)/2));int x0=(int)fx;double tx=fx-x0;int i=y0*hw+x0,p=(y*w+x)*4;
              for(int c=0;c<3;c++){var l=lo[c];var ht=hi[c];double lv=((double)l[i]*(1-tx)+l[i+1]*tx)*(1-ty)+((double)l[i+hw]*(1-tx)+l[i+hw+1]*tx)*ty;
               double hv=((double)ht[i]*(1-tx)+ht[i+1]*tx)*(1-ty)+((double)ht[i+hw]*(1-tx)+ht[i+hw+1]*tx)*ty;o.Px[p+c]=U8((d[p+c]-lv)/Math.Max(hv-lv,25)*255);}o.Px[p+3]=255;}}
            return o;
        }
        private static ChainImage Glmk(ChainImage a,int blk,int sm,int gam)
        {
            int w=a.W,h=a.H,gw=(w+blk-1)/blk,gh=(h+blk-1)/blk;var d=a.Px;var g=new float[gw*gh];Array.Fill(g,255);
            for(int y=0;y<h;y++)for(int x=0;x<w;x++){int p=(y*w+x)*4,k=(y/blk)*gw+x/blk;float v=Math.Min(d[p],Math.Min(d[p+1],d[p+2]));if(v<g[k])g[k]=v;}
            for(int it=0;it<2;it++){var t=new float[g.Length];for(int y=0;y<gh;y++)for(int x=0;x<gw;x++){double s=0;int n=0;for(int dy=-sm;dy<=sm;dy++)for(int dx=-sm;dx<=sm;dx++){int yy=y+dy,xx=x+dx;if(yy>=0&&yy<gh&&xx>=0&&xx<gw){s+=g[yy*gw+xx];n++;}}t[y*gw+x]=(float)(s/n);}g=t;}
            var o=new ChainImage(w,h);
            for(int y=0;y<h;y++){double fy=Math.Min(gh-1,Math.Max(0,(double)y/blk-.5));int y0=(int)Math.Floor(fy),y1=Math.Min(gh-1,y0+1);double ty=fy-y0;
             for(int x=0;x<w;x++){double fx=Math.Min(gw-1,Math.Max(0,(double)x/blk-.5));int x0=(int)Math.Floor(fx),x1=Math.Min(gw-1,x0+1);double tx=fx-x0;
              double b=((double)g[y0*gw+x0]*(1-tx)+g[y0*gw+x1]*tx)*(1-ty)+((double)g[y1*gw+x0]*(1-tx)+g[y1*gw+x1]*tx)*ty,bc=Math.Max(0,b-gam),sc=255/Math.Max(40,255-bc);int p=(y*w+x)*4;
              for(int c=0;c<3;c++)o.Px[p+c]=U8((d[p+c]-bc)*sc);o.Px[p+3]=255;}}
            return o;
        }
        public static ChainImage Apply(string nm,ChainImage a)
        {
            switch(nm)
            {
                case "cenon":Flags.Dd=1;Flags.Pq=1;return a;
                case "calmedon":Flags.Calmed=1;return a;
                case "veil":Flags.Veil=1;Flags.Pq=1;return a;
                case "llb":return Llb(a);
                case "zoom":return ZoomCrop(a,.45,3);
                case "zoomw":return BudgetOk()?ZoomCrop(a,.6,2.5):null;
                case "mlg19":return Mlw(a,19,true);
                case "mlg31":case "mlg31probe":return Mlw(a,31,true);
                case "mlw19":return Mlw(a,19,false);
                case "mlw31":return Mlw(a,31,false);
                case "gl3":return Glmk(a,16,2,10);
                case "gl5":return Glmk(a,20,2,10);
                case "gl6":return Glmk(a,12,3,10);
                case "gl7":return Glmk(a,8,1,20);
                case "gln":return Gln(a);
                case "liftdn":return LiftDn(a);
                case "crplain":return CrPlain(a);
                case "zoomauto":return ZoomAuto(a,false);
                case "zooman":return ZoomAuto(a,true);
                case "gs3a2":return BudgetOk()?UnsharpG(a,3,2):null;
                case "deblkS":return BudgetOk()?UnsharpG(a,1.2,1.5):null;
                case "lr2":return BudgetOk()?LrG(SaliencyCrop(a),2,6):null;
                case "ml112":return Ml(a,112);
                case "ml45":return Ml(a,45);
                case "ml0":return Ml(a,0);
                case "ml90":return Ml(a,90);
                case "ml135":return Ml(a,135);
                default:return null;
            }
        }
    }
}
