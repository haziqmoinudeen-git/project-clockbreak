#include <bits/stdc++.h>
using namespace std;
struct Node{int id;double a,b,h,f,t;vector<int> pa,ch;};
int main(int argc,char**v){
 if(argc!=7)return 2;
 int seed=atoi(v[1]),N=atoi(v[2]),mode=atoi(v[4]),thin=atoi(v[6]);double B=atof(v[3]),tilt=atof(v[5]);
 mt19937_64 rng(seed);auto U=[&](){return (rng()>>12)*0x1p-52+0x1p-53;};
 vector<Node>x(124);map<int,int>idx;
 for(int i=0;i<124;i++){auto &n=x[i];int k;cin>>n.id>>n.a>>n.b>>n.h>>n.f>>k;idx[n.id]=i;
 for(int j=0;j<k;j++){int p;cin>>p;n.pa.push_back(p);}
 if(mode==n.id|| (mode==-1&&i==1)||mode==-2)n.b=0;
 if(mode==-n.id)n.f=.025;
 n.t=n.b?(n.a+n.b)*.5:0;}
 for(int i=1;i<124;i++)for(auto&p:x[i].pa){p=idx.at(p);x[p].ch.push_back(i);}
 auto low=[&](Node&n){double y=0;for(int k:n.ch)y=max(y,x[k].t);return y;};
 x[0].t=B;
 for(int q=0;q<124;q++)for(int i=1;i<124;i++){auto &n=x[i];n.t=max(n.t,low(n)+1e-6);}
 for(int q=0;q<124;q++)for(int i=1;i<124;i++)for(int p:x[i].pa)x[i].t=min(x[i].t,x[p].t-1e-7);
 for(int r=-5000;r<N*thin;r++){
  for(int z=0;z<124;z++){int i=(r%2==0?z:123-z);auto&n=x[i];double a=low(n),b=B;
   for(int k:n.pa)b=min(b,x[k].t);
   if(i==0 && mode==-1){double d=1+0.5*a;n.t=a-2*log(U());if(U()<1/d)n.t-=2*log(U());continue;}
   if(mode==-1 && i){b=1e9;for(int k:n.pa)b=min(b,x[k].t);}
   if(n.b && n.h<1e-100)a=max(a,n.a);
   if(n.b && n.f<1e-100)b=min(b,n.b);
   if(!(b>a)){cerr<<"infeasible "<<n.id<<" "<<a<<" "<<b;return 3;}
   double u=U();
   if(i==1&&tilt){double p=1-tilt;n.t=a*exp(log1p(u*expm1(p*log(b/a)))/p);continue;}
   if(!n.b||(a>=n.a&&b<=n.b)){n.t=a+u*(b-a);continue;}
   double s=(1-n.h-n.f)/(n.b-n.a),l=n.a,h=n.b;
   if(a>=h){double t=s/n.f;n.t=a-log1p(u*expm1(-t*(b-a)))/t;continue;}
   if(b<=l){double p=s*l/n.h;n.t=b*pow(u+(1-u)*pow(a/b,p),1/p);continue;}
   double left=a<l?n.h*(1-pow(a/l,s*l/n.h)):0,right=b>h?-n.f*expm1(-(b-h)*s/n.f):0,mid=s*(min(b,h)-max(a,l));
   u*=left+right+mid;
   if(u<left)n.t=l*pow(1+(u-left)/n.h,n.h/(s*l));
   else if(u<left+mid)n.t=max(a,l)+(u-left)/s;
   else n.t=h-log1p(-(u-left-mid)/n.f)*n.f/s;
  }
  if(r>=0&&r%thin==0)for(auto&n:x)fwrite(&n.t,8,1,stdout);
 }
}
