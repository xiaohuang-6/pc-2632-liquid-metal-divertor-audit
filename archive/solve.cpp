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
void edge(Run&r,Record&o){
 int N=64,n=r.small?1000:32000;double dt=.0004,dx=1./N,amp=.7+.6*r.U();
 bool pellet=r.pc==3143,trace=r.pc==3144;
 D f(N),g(N+1),total(N+1),conv(N+1),dif(N+1),history,profiles;
 double sum=0,s0=0,sink=0,src=0,torque=0,fluct=0;
 for(int i=0;i<N;i++){f[i]=pellet?1-.8*(i+.5)/N:trace?1:0;s0+=f[i]*dx;}
 for(int t=0;t<n;t++){
  double phase=(t%4000)/4000.,p=exp(-pow((phase-.15)/.04,2));
  fluct=.99*fluct+.141067*r.G();
  for(int i=1;i<=N;i++){
   double x=i*dx,left=f[i-1],right=i<N?f[i]:pellet?.2:trace?left:0;
   double grad=(right-left)/dx,front=exp(-pow((x-.76)/.14,2));
   double D0=.018*amp*(1+.1*tanh(fluct)),V=0,stress=0;
   if(pellet){
    D0+=.01*(1+r.a)*min(2.,max(0.,-grad-1.))+.016*r.b*front;
    V=.03*r.b*x;
   }else if(trace){
    V=-.06*x+.05*r.a*front+.055*r.b*x*x;
    if(i==N)V=0;
   }else{
    V=-.015*x;
    stress=(.02*r.a*amp*front-.03*exp(-pow((x-.94)/.05,2)))*(1+.1*fluct);
   }
   dif[i]=D0;conv[i]=V;
   g[i]=-D0*grad+V*(V>=0?left:right)+stress;total[i]+=g[i]/n;
  }
  for(int i=0;i<N;i++){
   double x=(i+.5)*dx,s=pellet?4*p*exp(-pow((x-.62)/.12,2)):trace?0:-r.b*.7*x*x*f[i];
   f[i]+=dt*((g[i]-g[i+1])/dx+s);src+=dt*s*dx;
  }
  sink+=dt*g[N];
  if((t+1)%(n/32)==0){history.insert(history.end(),g.begin(),g.end());profiles.insert(profiles.end(),f.begin(),f.end());}
 }
 o.val("amp",amp);o.val("balance",accumulate(f.begin(),f.end(),0.)*dx-s0-src+sink);
 o.vec("final",f);o.vec("meanFlux",total);o.vec("Dlast",dif);o.vec("Vlast",conv);o.vec("fluxFrames",history);o.vec("profileFrames",profiles);
}
void film(Run&r,Record&o){
 int N=96,n=r.small?400:24000;double dt=.001,dx=1./N;
 double B=.1+r.U()*2,load=.5+.35*r.a,drive=.7+.4*r.U(),loss=0,minh=1,maxT=0;
 D h(N,1),E(N,.2),f(N+1),q(N+1);
 double forcing=0;
 for(int t=0;t<n;t++){
  forcing=.995*forcing+.1*r.G();f[0]=drive/(1+B*B);q[0]=.2*f[0];
  for(int i=0;i<N;i++){
   f[i+1]=drive*h[i]*h[i]/(h[i]+B*B);q[i+1]=f[i+1]*E[i]/h[i];}
  for(int i=0;i<N;i++){
   double T=E[i]/h[i],ev=min(.1*h[i],.005*exp(min(8.,5*(T-1))));
   double heat=load*(1+.2*tanh(forcing)+r.b*2*exp(-pow(((t%1000)-300)/60.,2)))*exp(-pow((i*dx-.5)/.23,2));
   h[i]+=dt*((f[i]-f[i+1])/dx-ev);
   E[i]+=dt*((q[i]-q[i+1])/dx+heat-.55*T-(2+T)*ev);
   loss+=ev*dx*dt;minh=min(minh,h[i]);maxT=max(maxT,T);
  }
 }
 o.val("field",B);o.val("drive",drive);o.val("minFilm",minh);o.val("peakT",maxT);o.val("evaporated",loss);o.vec("depth",h);
}
void cascade(Run&r,Record&o){
 double drive=.5+.6*r.a,dt=.002,lept=1,gamma=0,peak=0,critical=1e6,escape=.08+.3*r.U(),onset=-1;
 D fields,pairs;
 for(int i=0;i<(r.small?2000:20000);i++){
  double t=i*dt,e0=drive*exp(-.5*pow((t-20)/6,2)),e=e0/sqrt(1+r.b*lept/critical);
  double chi=e*e+.0001;
  auto count=[&](double x){return x<20?double(poisson_distribution<int>(x)(r.rng)):max(0.,round(x+sqrt(x)*r.G()));};
  double photon=count(dt*2*lept*pow(chi,2./3.)),conv=min(gamma,count(dt*1.7*gamma*pow(chi,2./3.)*exp(-8./(3*chi))));
  double glost=min(gamma-conv,count(dt*escape*gamma)),llost=min(lept-1,count(dt*escape*lept));
  gamma+=photon-conv-glost;lept+=2*conv-llost;
  if(lept>critical&&onset<0)onset=t;
  peak=max(peak,e);if((i+1)%500==0){fields.push_back(e);pairs.push_back(lept);}
 }
 o.val("peakRatio",peak*peak/(drive*drive));o.val("escape",escape);o.val("criticalTime",onset);o.vec("leptons",pairs);o.vec("field",fields);
}
void resonance(Run&r,Record&o){
 double rho=pow(10.,r.a-2+r.U()),T=r.b?1:.2,level=-1+.92*pow(rho,1./3.)/sqrt(1+T);
 double width=.04+.16*sqrt(rho*T),coupling=.22*sqrt(rho);
 int m=r.small?64:512,n=r.small?128:1024;D E(m),w(m),raw(32),ion(32);
 for(int i=0;i<m;i++){E[i]=6*(i+r.U())/m;w[i]=coupling*coupling*sqrt(E[i])*exp(-E[i])*6/m;}
 double err=0,area=0,c=0,ci=0,ai=0;
 for(int i=0;i<n;i++){
  complex<double> z(-3+10*(i+.5)/n,width),sigma;
  for(int j=0;j<m;j++)sigma+=w[j]/(z-E[j]);
  double x=-imag(1./(z-level-sigma)),y=-imag(1./(z-level));
  err+=abs(x-y);area+=x;ai+=y;if(z.real()>0)c+=x,ci+=y;
  raw[i*32/n]+=x*10/n/pi;ion[i*32/n]+=y*10/n/pi;
 }
 o.val("density",rho);o.val("temperature",T);o.val("level",level);o.val("L1",err/area);o.val("continuumDifference",c/area-ci/ai);o.val("passes10pct",err/area<.1&&abs(c/area-ci/ai)<.1);o.vec("spectral",raw);o.vec("isolated",ion);
}
void execute(Run&r,Record&o){
 switch(r.pc){case 3143:case 3144:case 3149:edge(r,o);break;case 2632:film(r,o);break;case 13080:cascade(r,o);break;case 1155:resonance(r,o);break;default:throw runtime_error("unknown");}
}
