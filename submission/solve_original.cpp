#define REPS 1024
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int pc,sh; bool small;
thread_local mt19937_64 rng;
inline double un(){return generate_canonical<double,53>(rng);}
inline double gauss(){return normal_distribution<double>()(rng);}
inline double sq(double x){return x*x;}
template<typename V> string arr(const V& a) {
 ostringstream o;o<<setprecision(10)<<"[";int k=0;for(auto x:a)o<<(k++?",":"")<<x;o<<"]";return o.str();
}
string run(int);
#ifndef REPS
#define REPS 128
#endif
int main(int argc,char**argv){
 if(argc<4)return 1;
 pc=atoi(argv[1]);sh=atoi(argv[2]);small=argc>4;
 int nr=small?2:REPS;
 vector<string> rows(nr);
 string out=argv[3];int finished=0;
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<nr;i++){
  long long seed=pc*1000000000LL+sh*1000000+i;
  rng.seed(seed);
  string s=run(i);
  if(s.find(":nan")!=string::npos||s.find(":inf")!=string::npos) abort();
  #pragma omp critical
  {
   rows[i]="{\"seed\":"+to_string(seed)+","+s+"}";
   if(++finished==nr||finished%16==0){
    ofstream f(out+".tmp");f<<"{\"pc\":"<<pc<<",\"shard\":"<<sh<<",\"target\":"<<nr<<",\"replicas\":[";
    int k=0;for(auto& v:rows)if(v.size())f<<(k++?",":"")<<v;
    f<<"]}\n";f.close();if(!f||rename((out+".tmp").c_str(),out.c_str()))abort();
   }
  }
 }
}

string climate(int idx){
 double feedback=.8+1.2*un(),kappa=.4+.9*un(),trigger=1.8+2.8*un(),loss=70+350*un();
 double yzero=30+30*sh;
 ostringstream o;o<<setprecision(9)<<"\"lambda\":"<<feedback<<",\"kappa\":"<<kappa<<",\"critical_T\":"<<trigger<<",\"stock\":"<<loss<<",\"years_to_zero\":"<<yzero<<",\"cases\":[";
 for(int mode=0;mode<4;mode++){
  double T=1.4,D=.4,atm=300,sea=190,land=125,em=0,released=0;
  o<<(mode?",":"")<<"[";
  for(int step=0;step<=8000;step++){
   double t=step*.1;
   if(step%200==0)o<<(step?",":"")<<"["<<t<<","<<280+atm/2.12<<","<<T<<","<<D<<","<<land<<","<<sea<<"]";
   double e=max(0.,11.*(1-t/yzero)),C=atm/2.12+280.;
   double fraction=1/(1+exp(-6*(T-trigger)));
   double die=(mode&1)?max(0.,loss*fraction-released)/20:0;
   double ocean=.012*(atm-.41*sea-12*T)*(1-((mode&2)?.7*fraction:0));
   double soil=.024*(.7*atm-land-13*T)-die;
   released+=.1*die;
   atm+=.1*(e-ocean-soil);sea+=.1*ocean;land+=.1*soil;em+=.1*e;
   if(abs(atm+sea+land-em-615)>1e-7)abort();
   double q=kappa*(T-D);
   T+=.1*(5.35*log(C/280)-feedback*T-q)/8;D+=.1*q/110;
  }o<<"]";
 }o<<"]";return o.str();
}
string clouds(int idx){
 const int n=24;double peak[n],sens[n],f[n],T[n]{},mix=sh*.25,lambda=1+un();
 for(int j=0;j<n;j++){peak[j]=.9+.7*un();sens[j]=.2+un();f[j]=1;}
 double global=0;ostringstream o;o<<"\"mix\":"<<mix<<",\"lambda\":"<<lambda<<",\"branch\":[";
 for(int i=0;i<=180;i++){
  double x=log(10.)*(1.-abs(90-i)/90.);
  double mean=0;
  for(int t=0;t<(small?5:1200);t++){
   double w=0;mean=0;
   for(int j=0;j<n;j++){
    double q=peak[j]-.82*x-.06*T[j]+.52*(f[j]-.5)+mix*(global-T[j]);
    f[j]+=.12*(1./(1+exp(-16*q))-f[j]);mean+=f[j]/n;
    T[j]+=.03*(5.35*x+sens[j]*(1.-f[j])*7-lambda*T[j]+(global-T[j])*.7);
    w+=T[j]/n;
   }
   global+=.012*(5.35*x+.25*(w-global)+2.*(1.-mean)-lambda*global);
  }
  o<<(i?",":"")<<"["<<280*exp(x)<<","<<mean<<","<<global<<"]";
 }o<<"]";return o.str();
}
string innercore(int idx){
 double C0=5200+1400*un(),liq=4650+1100*un(),conduct=50+sh*15.,q0=10.+20*un(),decay=1.5+4*un();
 double adiabat=1.22+.17*un(),slope=150+500*un(),C=C0;
 double inner=sqrt(clamp(1+(liq-adiabat*C)/slope,0.,6.25)),dynamo=0,nucleation=-1,dt=.0005,excess=-1;
 double cap=1.5e27,latent=1.e30;
 for(int i=0;i<9000;i++){
  double t=dt*i,q=5+q0*exp(-t/decay),qad=conduct*4*M_PI*sq(3480.e3)*.0008*C/4000*1.e-12;
  if(q>qad)dynamo+=dt;
  if(i==1)excess=q-qad;
  double E=q*1e12*dt*3.15576e16;
  // Radius in present ICB units. Monotone enthalpy solve including release of latent heat.
  double l=C-E/cap,h=C;
  for(int j=0;j<28;j++){
   double u=(l+h)/2;
   double r=sqrt(clamp(1+(liq-adiabat*u)/slope,0.,6.25));
   if(cap*(C-u)+latent*(r*r*r-inner*inner*inner)>E)l=u;else h=u;
  }
  C=(l+h)/2;inner=sqrt(clamp(1+(liq-adiabat*C)/slope,0.,6.25));if(nucleation<0&&inner>0)nucleation=t;
 }
 ostringstream o;o<<"\"C0\":"<<C0<<",\"liquidus\":"<<liq<<",\"k\":"<<conduct<<",\"q0\":"<<q0<<",\"decay\":"<<decay<<",\"adiabat\":"<<adiabat<<",\"slope\":"<<slope<<",\"Cfinal\":"<<C<<",\"nuc_Gyr\":"<<nucleation<<",\"radius_ratio\":"<<inner<<",\"initial_excess_TW\":"<<excess<<",\"superadiabatic_Gyr\":"<<dynamo;return o.str();
}
string dynamo(int idx){
 double width=.1*pow(3.,sh),amp=.1+7*un(),quench=.35+1.8*un(),noise=.005+.06*un();
 ostringstream o;o<<"\"width\":"<<width<<",\"buoyancy\":"<<amp<<",\"mode_coupling\":"<<quench<<",\"noise\":"<<noise<<",\"traces\":[";
 auto start=rng;
 for(int mode:{0,1}){
  rng=start;double d=1,m=.12,u=0;
  o<<(mode?",":"")<<"[";
  double dt=.002;
  for(int k=0;k<15000;k++){
   double t=dt*k;double pump=(mode?amp:0)*exp(-.5*sq((t-6)/width));
   u+=dt*(pump-u);
   double dd=(1+.4*u-d*d-quench*m*m)*d,dm=(.6+u-m*m-1.4*d*d)*m;
   d+=dt*dd+sqrt(dt)*noise*gauss();m+=dt*dm+sqrt(dt)*noise*gauss();
   if(k%125==0)o<<(k?",":"")<<"["<<t<<","<<d<<","<<m<<","<<u<<"]";
  }o<<"]";
 }o<<"]";return o.str();
}
string mantle(int idx){
 double slope=.25+.9*un(),thinning=.2+.65*un(),retreat=.05+1.1*un(),visc=1+2.*un();
 ostringstream o;o<<"\"barrier\":"<<slope<<",\"thinning\":"<<thinning<<",\"retreat\":"<<retreat<<",\"viscosity_sensitivity\":"<<visc<<",\"paired\":[";
 auto start=rng;
 for(int mode=0;mode<2;mode++){
  rng=start;
  double heat=mode*(sh+1)*.125,eta=exp(-visc*heat),speed=pow(eta,-1./3.),thin=exp(-thinning*heat);
  int stuck=0;double flux=0,up=0;
  for(int trial=0;trial<(small?10:10000);trial++){
   double pull=thin*exp(.3*gauss()),x=0,z=-1,back=retreat*thin*thin;
   // Overdamped stochastic passage through a narrow phase boundary.
   for(int t=0;t<400;t++){
    double b=slope*exp(-sq(z/.22));
    x+=.01*back*exp(-sq(z/.5));
    z+=.01*speed*(pull/(1+x)-b)+.01*gauss();if(z>.5)break;
   }
   if(z>.5)flux+=speed*thin;else ++stuck;
   up+=speed*max(0.,exp(.3*gauss())-.65*slope);
  }
  int nt=small?10:10000;
  o<<(mode?",":"")<<"["<<heat<<","<<double(stuck)/nt<<","<<flux/nt<<","<<up/nt<<"]";
 }o<<"]";return o.str();
}
string run(int idx){
 if(pc==1252)return climate(idx);
 if(pc==5126)return clouds(idx);
 if(pc==1263)return innercore(idx);
 if(pc==3876)return dynamo(idx);
 return mantle(idx);
}
