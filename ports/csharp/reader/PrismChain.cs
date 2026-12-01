// Comb Code page-side retry ordering, ROI and shared six-second deadline.
using System;
using System.Collections.Generic;
namespace Prism.Reader
{
    internal static partial class Chain
    {
        private static int Worker(ChainImage a,PrismRead r)
        {Flags.CfgMinRadius=Flags.Mix!=0?.55:4;return DistFit.FastRead(a.Px,a.W,a.H,r);}
        private static int RoiRead(ChainImage a,PrismRead r,int[] ibox=null,bool direct=false)
        {
            int[] b=ibox??SaliencyBox(a,.25,.4);
            if(b!=null)
            {
                int sx=b[0],sy=b[1],bw=b[2],bh=b[3];
                if(Flags.Mix!=0){int dx=sx%2,dy=sy%2;sx-=dx;sy-=dy;bw+=dx;bh+=dy;}
                var c=Crop(a,sx,sy,bw,bh);int m=Math.Max(c.W,c.H);
                if(m<400&&Flags.Mix==0)c=UpNN(c,Math.Min(6,400.0/m));
                int rc=Worker(c,r);if(rc==0)return 0;if(Flags.CapStopped!=0)return 1;
                if(direct&&Flags.Mix==0&&Flags.FbMs==450&&Math.Max(bw,bh)<260)
                {
                    double sv=Flags.FbMs;Flags.Mix=1;Flags.Direct=1;Flags.FbMs=6000;rc=Worker(a,r);
                    Flags.Mix=0;Flags.Direct=0;Flags.FbMs=sv;if(rc==0)return 0;if(Flags.CapStopped!=0)return 1;
                }
            }
            return Worker(a,r)==0?0:Flags.CapStopped!=0?1:-1;
        }
        private static string[] FrontStats(ChainImage a,out double aniso,out double grad)
        {
            int w=a.W,h=a.H;var d=a.Px;var hh=new int[256];var hn=new int[1100];var row=new int[w*3];double sm=0,gxs=0,gys=0,sts=0;
            for(int y=0;y<h;y++)for(int x=0;x<w;x++)
            {
                int p=(y*w+x)*4,s=d[p]+d[p+1]+d[p+2];row[(y%3)*w+x]=s;hh[Round(s/3.0)]++;
                sts+=Math.Max(d[p],Math.Max(d[p+1],d[p+2]))-Math.Min(d[p],Math.Min(d[p+1],d[p+2]));sm+=s;
                if(x>0)gxs+=Math.Abs(s-row[(y%3)*w+x-1]);if(y>0)gys+=Math.Abs(s-row[((y+2)%3)*w+x]);
                if(y>1&&x>0&&x<w-1){int c=row[((y+2)%3)*w+x],l=Math.Abs(4*c-row[((y+2)%3)*w+x-1]-row[((y+2)%3)*w+x+1]-row[((y+1)%3)*w+x]-row[(y%3)*w+x]);hn[Math.Min(l,1099)]++;}
            }
            double n=(double)w*h,mean=sm/n/3,gx=gxs/((w-1)*h)/3,gy=gys/(w*(h-1))/3;grad=(gx+gy)/2;aniso=Math.Max(gx,gy)/(Math.Min(gx,gy)+1e-6);
            long count=0;int p98=255;for(int i=0;i<256;i++){count+=hh[i];if(count>=.98*n){p98=i;break;}}
            long tot=0;foreach(int v in hn)tot+=v;double nz=0;count=0;for(int i=0;i<1100;i++){count+=hn[i];if(count>=tot/2.0){nz=i/3.0;break;}}
            if(mean<30&&p98<45)return nz<15.2?new[]{"llb","liftdn"}:new[]{"liftdn","llb"};
            if(nz>15)return new[]{"liftdn"};
            if(sts/n>=44&&p98>=228&&p98<=240&&nz>=3&&nz<=3.6)return new[]{"calmedon","gs3a2","lr2"};
            if(grad<1.6&&nz<3.5)return aniso>=1.4?new[]{"mlg19","mlg31","gs3a2"}:new[]{"calmedon","gs3a2","mlg31"};
            return Array.Empty<string>();
        }
        private static void ResetFlags()
        {Flags.Calmed=0;Flags.Dd=0;Flags.Pq=0;Flags.Veil=0;Flags.Mix=0;Flags.Direct=0;}
        private static int Attempt(ChainImage a,PrismRead r,double fb)
        {Flags.FbMs=fb;int rc=RoiRead(a,r);Flags.FbMs=0;return rc;}
        private static bool Finished(int rc)=>rc==0||Flags.CapStopped!=0;
        private static string[] GlareFast(ChainImage a)
        {
            var b=SaliencyBox(a,.25,.4);if(b!=null&&Math.Max(b[2],b[3])<260)return Array.Empty<string>();
            var d=a.Px;var hist=new int[256];long n=0,dark=0,clip=0,texture=0;
            for(int k=0;k<d.Length;k+=64){double v=(d[k]+d[k+1]+d[k+2])/3.0;hist[Round(v)]++;n++;if(v<15)dark++;if(v>254)clip++;if(k>=4){double pv=(d[k-4]+d[k-3]+d[k-2])/3.0;if(Math.Abs(v-pv)>=1.5)texture++;}}
            int p98=255;long count=0;for(int j=0;j<256;j++){count+=hist[j];if(count>=.98*n){p98=j;break;}}
            return p98>=245&&(double)dark/n<.0001&&(double)clip/n>.03&&(double)texture/n>.5?new[]{"gl7","cenon","gln","veil","veilcalm"}:Array.Empty<string>();
        }
        public static int Read(byte[] rgba,int w,int h,PrismRead r)
        {
            ResetFlags();budgetT0=-1;Flags.CapStopped=0;Flags.PageCapS=Budget.Now()+6;
            try{return ReadInner(new ChainImage(w,h,rgba),r);}
            finally{ResetFlags();Flags.PageCapS=0;Flags.FbMs=0;}
        }
        private static int ReadInner(ChainImage a,PrismRead r)
        {
            var ibox=SaliencyBox(a,.25,.4);bool small=ibox!=null&&Math.Max(ibox[2],ibox[3])<260;
            Flags.FbMs=450;int rc=RoiRead(a,r,ibox,true);Flags.FbMs=0;if(Finished(rc))return rc==0?0:-1;rc=-1;
            foreach(string nm in GlareFast(a))
            {
                ChainImage t;if(nm=="veilcalm"){Flags.Calmed=1;t=Apply("veil",a);}else t=Apply(nm,a);
                if(t!=null)rc=Attempt(t,r,nm.StartsWith("veil",StringComparison.Ordinal)?1000:nm=="gln"?450:300);
                Flags.Calmed=0;Flags.Dd=0;Flags.Pq=0;Flags.Veil=0;if(Finished(rc))return rc==0?0:-1;
            }
            if(small)
            {
                double sm=0,hi=0;int n=0;for(int k=0;k<a.Px.Length;k+=64){double v=(a.Px[k]+a.Px[k+1]+a.Px[k+2])/3.0;sm+=v;hi=Math.Max(hi,v);n++;}
                if(sm/n<90&&hi<180){var t=Apply("liftdn",a);if(t!=null){rc=Attempt(t,r,450);if(Finished(rc))return rc==0?0:-1;}}
                Flags.Mix=1;rc=Attempt(a,r,6000);Flags.Mix=0;if(Finished(rc))return rc==0?0:-1;
            }
            var front=FrontStats(a,out double aniso,out double grad);string fs=string.Join(",",front);
            string[] pre=fs=="calmedon,gs3a2,lr2"?new[]{"gs3a2","lr2"}:fs=="calmedon,gs3a2,mlg31"&&aniso<1.07?new[]{"gs3a2"}:fs=="calmedon,gs3a2,mlg31"&&aniso>=1.2&&grad>=1.35?new[]{"mlw19"}:Array.Empty<string>();
            int pc=Flags.Calmed;foreach(string nm in pre){Flags.Calmed=1;var t=Apply(nm,a);if(t!=null){rc=Attempt(t,r,450);if(Finished(rc)){Flags.Calmed=pc;return rc==0?0:-1;}}}Flags.Calmed=pc;Flags.FbMs=0;
            string[] chain0={"cenon","llb","zoom","mlg19","mlg31","gl5","gl3","liftdn","crplain","zoomauto","zooman","gl6","gl7","gln","calmedon","gs3a2","deblkS","zoomw","mlw19","mlw31","lr2","veil","ml112","ml45","ml0","ml90","ml135"};
            var chain=new List<string>();if(fs=="calmedon,gs3a2,mlg31")chain.Add("mlg31probe");chain.AddRange(front);foreach(string nm in chain0)if(Array.IndexOf(front,nm)<0)chain.Add(nm);
            var oklist=new List<string>();double t0=Budget.Now();Flags.FbMs=450;
            foreach(string nm in chain)
            {
                if(Budget.Now()>Flags.PageCapS)return -1;if(Budget.Now()-t0>20)break;
                var t=Apply(nm,a);if(t==null)continue;if(nm!="cenon"&&nm!="veil")oklist.Add(nm);rc=RoiRead(t,r);if(Finished(rc))return rc==0?0:-1;
                if(nm=="cenon"){Flags.Dd=0;Flags.Pq=0;}if(nm=="veil"){Flags.Veil=0;Flags.Pq=0;}
            }
            Flags.Calmed=0;budgetT0=-1;
            foreach(string nm in oklist)
            {if(Budget.Now()>Flags.PageCapS)return -1;if(Budget.Now()-t0>20)break;var t=Apply(nm,a);if(t==null)continue;rc=RoiRead(t,r);if(Finished(rc))return rc==0?0:-1;}
            if(!small){Flags.Mix=1;rc=Attempt(a,r,6000);Flags.Mix=0;}
            return rc==0?0:-1;
        }
    }
}
