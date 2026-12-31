// Outward enclosures of the smooth pulse's *continuum* work and axial momentum.
// C++17, IEEE 754 binary64, gradual underflow, no fast math or reassociation.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
using namespace std;
void require(bool ok){if(!ok)throw runtime_error("invalid interval, platform or subdivision");}
double low(double x){return nextafter(x,-numeric_limits<double>::infinity());}
double high(double x){return nextafter(x,numeric_limits<double>::infinity());}
struct I{
 double l,r;
 I(double a=0):l(a),r(a){}
 I(double a,double b):l(a),r(b){require(a<=b);}
 double norm()const{return max(abs(l),abs(r));}
};
I operator+(I x,I y){return {low(x.l+y.l),high(x.r+y.r)};}
I operator-(I x){return {-x.r,-x.l};}
I operator-(I x,I y){return x+(-y);}
I operator*(I x,I y){
 double a=x.l*y.l,b=x.l*y.r,c=x.r*y.l,d=x.r*y.r;
 return {low(min(min(a,b),min(c,d))),high(max(max(a,b),max(c,d)))};
}
I operator/(I x,I y){
 require(y.l>0||y.r<0);
 return x*I(low(1/y.r),high(1/y.l));
}
I sqroot(I x){
 require(x.l>0);
 double l=low(sqrt(x.l)),r=high(sqrt(x.r));
 while((I(l)*l).r>x.l)l=low(l);
 while((I(r)*r).l<x.r)r=high(r);
 return {l,r};
}
I exp_point(double x){
 require(x<=0.&&x>=-512.);
 // Alternating terms at x / 1024. Degree 11 is below, 12 above.
 I u=I(x)/1024.,s=1.,term=1.;
 for(int i=1;i<=11;i++){term=(term*u)/i;s=s+term;}
 I out(s.l,(s+term*u/12).r);
 require(out.l>0);
 for(int i=0;i<10;i++)out=out*out;
 return out;
}
I ex(I x){
 // Nonpositive exponent known also analytically at all evaluated nodes.
 require(x.l<=0 && x.r<1e-8);
 return {exp_point(x.l).l,exp_point(min(0.,x.r)).r};
}
I trig_point(double t,int p){
 require(t>=0&&t<=1.);
 I term=p?I(t):I(1.),s=term,u=I(-t)*t;
 for(int k=1;k<=9;k++){term=term*u/((2*k+p)*(2*k+p-1));s=s+term;}
 return {s.l,(s+term*u/((20+p)*(19+p))).r};
}
I trig(I x,int p){
 require(x.l>=0.&&x.r<=1.);
 I a=trig_point(x.l,p),b=trig_point(x.r,p);
 return p?I(a.l,b.r):I(b.l,a.r);
}
// coefficients x^(j)/j!, for intervals containing all points of a cell
template<int n>struct J{
 array<I,n+1> a;
 J(I v=0){a[0]=v;}
 I&operator[](int i){return a[i];}
 I operator[](int i)const{return a[i];}
 friend J operator+(J x,J y){for(int i=0;i<=n;i++)x[i]=x[i]+y[i];return x;}
 friend J operator-(J x){for(int i=0;i<=n;i++)x[i]=-x[i];return x;}
 friend J operator-(J x,J y){return x+(-y);}
 friend J operator*(J x,J y){
  J z;for(int k=0;k<=n;k++){z[k]=x[0]*y[k];for(int i=1;i<=k;i++)z[k]=z[k]+x[i]*y[k-i];}return z;
 }
 friend J operator/(J x,J y){
  for(int k=0;k<=n;k++){for(int i=1;i<=k;i++)x[k]=x[k]-x[k-i]*y[i];x[k]=x[k]/y[0];}return x;
 }
 friend J root(J x){
  J z(sqroot(x[0]));
  for(int k=1;k<=n;k++){for(int i=1;i<k;i++)x[k]=x[k]-z[k-i]*z[i];z[k]=x[k]/(2*z[0]);}return z;
 }
 friend J expo(J x){
  J z(ex(x[0]));
  for(int k=1;k<=n;k++){for(int i=1;i<=k;i++)z[k]=z[k]+i*x[i]*z[k-i];z[k]=z[k]/k;}return z;
 }
 friend J cosine(J x){
  J z(trig(x[0],0)),s(trig(x[0],1));
  for(int k=1;k<=n;k++){
   for(int i=1;i<=k;i++){
    auto t=i*x[i];z[k]=z[k]-t*s[k-i];s[k]=s[k]+t*z[k-i];}
   z[k]=z[k]/k;s[k]=s[k]/k;
  }return z;
 }
};
const I a=I(1)/4., b=sqroot(I(15)/16.), v=I(77)/100., R=I(27)/2.,Z=I(18)/5.,
 r=I(19)/2.,z=I(23)/10.;
constexpr int countq=5; // W, Pz, b Pz-W, Q above background, Bz
using Vec=array<I,countq>;
struct BadD{};
template<int n> Vec density(J<n> u,J<n> y, double& dl){
 using F=J<n>;
 F theta=I(19)/20.*expo(-u*((R*R)/(r*r))-y*y*((Z*Z)/(2*z*z)));
 F c=cosine(theta),G=I(31)/50.*expo(-u-y*y*I(.5));
 F rr=2*R*R*u, zc=Z*y;
 F rx=-theta/(r*r),ry=-c*G*zc/(R*R); // radial vector divided by rho
 F sx=-theta*zc/(z*z),sy=c*G*(I(1)-y*y);
 F d=I(1)+rr*rx*rx+sx*sx,f=rr*rx*ry+sx*sy;
 // d>=1 analytically. Special bound when intervals straddle the zero of x.
 d[0].l=max(d[0].l,1.);
 F vx=-b*sx, corr=f*vx/d, x=a*c-b*sy-corr;
 I delta=I(2)/I(25);
 F w=x*x+(delta*delta)*(a-x)*(a-x);
 I minw=(delta*delta*a*a)/(I(1)+delta*delta);
 w[0].l=max(w[0].l,minw.l);
 if(w[0].l>w[0].r)throw BadD();
 F vy=corr+(x+root(w))*I(.5);
 F cross=rx*sy-ry*sx, kr=vx*ry-vy*rx,ks=vx*sy-vy*sx;
 F C=I(1)+rr*(rx*rx+ry*ry+cross*cross)+sx*sx+sy*sy;
 F D=C-(vx*vx+vy*vy+rr*kr*kr+ks*ks);
 if(D[0].l<.6)throw BadD();
 dl=min(dl,D[0].l);
 F sD=root(D);
 F px=(vx+rr*kr*ry+ks*sy)/sD,py=(vy-rr*kr*rx-ks*sx)/sD;
 F Q=c*py, S=-(px*sx+py*sy);
 F W=C/sD-a*Q-b;
 return {W[n],S[n],(b*S-W)[n],(Q-a/b)[n],(c*sy)[n]};
}
double dmin=1.;
long leaves=0;
double tolerance=1.;
Vec box(double x0,double x1,double y0,double y1,int depth){
 // boundaries, centres and half widths are small exact dyadic rationals.
 require(depth<30);
 double xx=(x0+x1)/2.,yy=(y0+y1)/2.,dx=(x1-x0)/2.,dy=(y1-y0)/2.;
 auto split=[&](bool coord){
  Vec p=coord?box(x0,xx,y0,y1,depth+1):box(x0,x1,y0,yy,depth+1);
  Vec q=coord?box(xx,x1,y0,y1,depth+1):box(x0,x1,yy,y1,depth+1);
  for(int k=0;k<countq;k++)p[k]=p[k]+q[k];
  return p;
 };
 J<6> x(I(x0,x1)),y(I(y0,y1)); Vec p,q;
 double dl=1.;
 try{
  x[1]=I(1);p=density(x,y,dl);
  x[1]=I(0);y[1]=I(1);q=density(x,y,dl);
 }catch(BadD&){return split(dx>=dy);}
 auto e=[](double h){I s=I(h)*h;return (I(263)/1000*s*s*s).r;};
 double wx=e(dx),wy=e(dy),sx=0.,sy=0.;
 for(int k=0;k<countq;k++){sx=max(sx,(I(wx)*p[k].norm()).r);sy=max(sy,(I(wy)*q[k].norm()).r);}
 // Target density error controls subdivision only, the reported enclosures include the actual errors.
 if(sx+sy>tolerance*1.e-7/(1.+xx+yy))return split(sx>=sy);
 I w[3]={I(5)/18,I(4)/9,I(5)/18};
 I node=sqroot(I(3)/5),nodes[3]={-node,0.,node};
 Vec s{};
 for(int i=0;i<3;i++)for(int j=0;j<3;j++){
  auto val=density(J<0>(I(xx)+dx*nodes[i]),J<0>(I(yy)+dy*nodes[j]),dl);
  for(int k=0;k<countq;k++)s[k]=s[k]+w[i]*w[j]*val[k];
 }
 for(int k=0;k<countq;k++){
  double err=(I(wx)*p[k].norm()+I(wy)*q[k].norm()).r;
  s[k]=(s[k]+I(-err,err))*I(4)*dx*dy;
 }
 leaves++; dmin=min(dmin,dl); return s;
}
int main(int argc,char**argv){
 require(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
 require(low(0.)<0. && high(0.)>0.);
 if(argc==2)tolerance=atof(argv[1]);
 require(tolerance>0.);
 auto s=box(0,50,0,10,0);
 // Enclose pi between two consecutive representable doubles.
 I mult=I(4)*I(0x1.921fb54442d18p+1,0x1.921fb54442d19p+1)*R*R*Z;
 printf("{\"leaves\":%ld,\"D_lower\":%.17g,\"bounds\":[",leaves,dmin);
 for(int i=0;i<countq;i++){
  I y=s[i]*mult+I(-1.e-10,1.e-10); // includes analytic tail estimate
  require(isfinite(y.l)&&isfinite(y.r));
  printf("%s[%.17g,%.17g]",i?",":"",y.l,y.r);
 }
 puts("]}");
}

