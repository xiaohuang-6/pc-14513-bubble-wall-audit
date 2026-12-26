#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using D=vector<double>;using S=string;
constexpr double pi=M_PI;
struct Run{
 int pc,a,b,rep;bool small;
 mt19937_64 rng;normal_distribution<double>normal;
 Run(int n,int c,int r,bool test):pc(n),a(c%4),b(c/4),rep(r),small(test),rng(1000003ULL*n+r){}
 double U(){return generate_canonical<double,53>(rng);}
 double G(){return normal(rng);}
};
struct Record{
 ostringstream o;
 Record(){o<<setprecision(9);}
 void val(S k,double x){if(!isfinite(x))throw runtime_error("numeric");o<<",\""<<k<<"\":"<<x;}
 void vec(S k,const D&v){o<<",\""<<k<<"\":[";int j=0;for(auto x:v){if(!isfinite(x))throw runtime_error("nonfinite");o<<(j++?",":"")<<x;}o<<"]";}
};
void execute(Run&,Record&);
int main(int argc,char**argv){
 if(argc<5)return 2;
 int pc=stoi(argv[1]),task=stoi(argv[2]);bool quick=argc>5;
 double deadline=omp_get_wtime()+stod(argv[3]);int cnt=quick?8:atoi(getenv("RUNS"));
 vector<S>rows(cnt);int fail=0;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:fail)
 for(int i=0;i<cnt;i++){
    if(omp_get_wtime()>deadline)continue;
    int c=quick?i:task*2+i%2,rep=quick?0:i/2;
    try{Run r(pc,c,rep,quick);Record row;execute(r,row);
        rows[i]="{\"case\":"+to_string(c)+",\"rep\":"+to_string(rep)+row.o.str()+"}";}
    catch(exception&e){fail++;}
 }
 ofstream f(argv[4]);f<<"{\"problem\":\"PC-"<<pc<<"\",\"task\":"<<task<<",\"requested\":"<<cnt<<",\"failed\":"<<fail<<",\"cases\":[";
 int k=0;for(auto&s:rows)if(s.size())f<<(k++?",":"")<<s<<"\n";
 f<<"]}\n";f.close();return !k||!f;
}
// Dimensionless effective potentials near Tc=1. Radial coordinate h in [0,1].
// Surface tension on a family of constrained paths in (h,s).
void bubbles(Run&r,Record&o){
 bool sing=r.pc==12169,two=r.pc==12170;
 double coupling=.2+.3*r.a,latent=.18*exp(.15*r.G()),barrier=.08*exp(.1*r.G()),corr=r.b?.15:0.;
 int n=r.small?64:512;double best=1e3,path=0;
 for(int j=-20;j<=20;j++){
  double a=j*.05,z=0;
  for(int i=0;i<n;i++){
   double h=(i+.5)/n,f=h*(1-h),s=(sing?1-h:two?.6*h:0)+a*f;
   double ds=(sing?-1:two?.6:0)+a*(1-2*h);
   double V=barrier*f*f*(1+corr*(1+coupling*h));
   if(sing)V+=.6*coupling*h*h*s*s+.10*pow(s*s+h*h-1,2);
   else if(two)V+=coupling*pow(s-.6*h*h,2)+.1*s*s*(s-.6)*(s-.6);
   else V=f*f*(barrier*(1+corr)+coupling*.025);
   z+=sqrt(2*V*(1+ds*ds))/n;
  }
  if(z<best){path=a;best=z;}
 }
 D lnrate,converted;
 double Tn=-1,per=-1,beta=-1,alpha=-1,speed=-1,J=0,M[4]={};
 int kmax=r.small?100:2000;
 double dt=.6/kmax;
 for(int i=1;i<=kmax;i++){
  double T=1-i*dt,dp=latent*(1-T),action=16*pi*pow(best,3)/(3*T*dp*dp);
  double lg=4*log(T)-action,H=1e-16*T*T,rate=exp(lg-4*log(H)),v=dp/hypot(.1,dp);
  J+=rate*dt/T;
  double x=dt*v/(T*T);
  M[3]+=3*x*M[2]+3*x*x*M[1]+x*x*x*M[0];M[2]+=2*x*M[1]+x*x*M[0];M[1]+=x*M[0];M[0]+=rate*dt*T*T;
  double c=1-exp(-4*pi/3*M[3]);
  if(J>=1&&Tn<0){
   Tn=T;beta=action*(2*T/(1-T)-1)-4;alpha=latent/(pi*pi*100*pow(T,4)/30);speed=v;
  }
  if(c>=.3&&per<0)per=T;
  if(i%(kmax/50)==0){lnrate.push_back(lg);converted.push_back(c);}
 }
 o.val("coupling",coupling);o.val("path",path);o.val("sigma",best);o.val("Tn",Tn);o.val("alpha",alpha);o.val("betaOverH",beta);o.val("terminalProxy",speed);o.val("T30",per);o.vec("lnRate",lnrate);o.vec("converted",converted);
}
// Relaxation-time kinetic response, integration over positive pz and both directions.
void friction(Run&r,Record&o){
 bool profile=r.pc==14513;
 double L=profile?(r.b?20:5):8,alpha=.025*(1+r.a),tau=1+3*r.U(),heat=profile?1:r.b;
 int N=r.small?32:128,J=r.small?12:64;
 D h(N),grad(N),drag,nu;double dx=10*L/N;
 for(int i=0;i<N;i++){
  double z=10.*(i+.5)/N-5;
  h[i]=.5*(1+tanh(z+.18*exp(-z*z)));
 }
 for(int i=1;i<N-1;i++)grad[i]=(h[i+1]*h[i+1]-h[i-1]*h[i-1])/(2*dx);
 double vterm=-1;
 for(int j=1;j<=30;j++){
  double v=j*.032,w=1/sqrt(1-v*v),P=0;
  for(int k=0;k<J;k++){
   double p=12*(k+.5)/J,mu=.02+.96*(k*.61803398875-floor(k*.61803398875));
   for(int s:{-1,1}){
    double f=0;
    for(int m=0;m<N;m++){
     int i=s==1?m:N-1-m;
     double E=sqrt(p*p+2*h[i]*h[i]+.2),T=1+heat*alpha*h[i]*v;
     double f0=1/(exp((E-v*s*mu*p)*w/T)+1),z=tau*abs(s*mu*p/E);
     double source=grad[i]*v*w*f0*(1-f0)/(E*T);
     double a=exp(-dx/z);f=f*a+tau*source*(1-a);
     P+=12*p*p/J/(4*pi*pi)*dx*grad[i]*f/E*12;
    }
   }
  }
  double total=P+heat*.10*v*v;drag.push_back(total);nu.push_back(P);
  if(total>alpha&&vterm<0)vterm=v;
 }
 o.val("width",L);o.val("drive",alpha);o.val("relaxTime",tau);o.val("firstBalance",vterm);o.vec("kinetic",nu);o.vec("opposition",drag);
}
void execute(Run&r,Record&o){if(r.pc==14513||r.pc==12165)friction(r,o);else bubbles(r,o);}
