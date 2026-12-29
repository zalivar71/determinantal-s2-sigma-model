// Equatorial chart, x and z periodic, third direction invariant. Pure L0, no dissipation.
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
using row=std::vector<double>;
constexpr double pi=3.14159265358979323846,a=.4,k=.8,b=.9165151389911680013;
using State=std::array<row,4>;
int X,Z,n;double dx,dz;
State empty(){return {row(n),row(n),row(n),row(n)};}
double D(const row& v,int i,int step,int d,int j){
    double val=0.;
    const double co[4]={.8,-.2,4./105.,-1./280.};
    for(int q=1;q<=4;++q){
        int l=j+q>=d?q-d:q, r=j<q?d-q:-q;
        val+=co[q-1]*(v[i+step*l]-v[i+step*r]);
    }
    return val/(step==1?dz:dx);
}
double Dx(const row& u,int x,int i){return D(u,i,Z,X,x);}
double Dz(const row& u,int z,int i){return D(u,i,1,Z,z);}
struct Stats {
    double mind=100.,maxf=0.,maxangle=0.,minw=100.,worst=0.;
    double W0=0.,Q0=0.,P0=0.,errV=0.;
};
void calc(const State& y,State& f, State& g,Stats& st,int j,bool full,double* res){
    double W=0.,P=0.,Q=0.,I=0.,T=0.,Tube=0.,Px=0.;
    for(int x=0;x<X;++x)for(int z=0;z<Z;++z){
        int i=x*Z+z;
        double l=y[0][i],s=std::sin(l),c=std::cos(l),d=c*c,p=y[2][i],q=y[3][i];
        double u=Dx(y[0],x,i),v=Dz(y[0],z,i),h=Dx(y[1],x,i),r=Dz(y[1],z,i);
        double L=1.+u*u+v*v,A=1.+d*(h*h+r*r),B=u*h+v*r;
        double C=L*A-d*B*B, U=p*u+q*h,V=p*v+q*r;
        double H=std::sqrt(C+p*p+q*q/d+U*U+V*V);
        double w=H-a*q-b;
        if(!std::isfinite(H)||std::abs(l)>1.5||C<.99||w< -2.e-10) std::exit(2);
        st.mind=std::min(st.mind,C*C/(H*H));st.maxf=std::max(st.maxf,std::abs(l));
        st.minw=std::min(st.minw,w);
        double ft=(p+U*u+V*v)/H;
        f[0][i]=ft; f[1][i]=(q/d+U*h+V*r)/H-a;
        f[2][i]=s*c*((h*h+r*r)*L-B*B-q*q/(d*d))/H;
        g[0][i]=(u*A-d*h*B+p*U)/H;g[1][i]=(v*A-d*r*B+p*V)/H;
        g[2][i]=(d*(h*L-u*B)+q*U)/H;g[3][i]=(d*(r*L-v*B)+q*V)/H;
        W+=w;P-=V;Q+=q-a/b;
        if(full){
            int ip=x*Z+(z+1)%Z,jp=((x+1)%X)*Z+z;
            for(int j2:{ip,jp})st.maxangle=std::max(st.maxangle,std::hypot(l-y[0][j2],y[1][i]-y[1][j2]));
            double S=-(z==0||z==Z/2?0.:z>Z/2?.5:-.5)*V;
            double wt=z==0||z==Z/2?1./3.:z%2==1?4./3.:2./3.;
            double zz=(z-Z/2)*dz;
            I+=S*wt;
            if(std::abs(std::abs(zz)-2.)<=1.) Tube+=S;
            if(z==Z/2||z==0) T+=(z==Z/2?1.:-1.)*(b+(V*V-1.-u*u-d*h*h)/H);
            if(zz<0.) Px-=U;
        }
    }
    for(int x=0;x<X;++x)for(int z=0;z<Z;++z){
        int i=x*Z+z;
        f[2][i]+=Dx(g[0],x,i)+Dz(g[1],z,i);
        f[3][i]=Dx(g[2],x,i)+Dz(g[3],z,i);
    }
    if(full){
        double u=dz/X;
        if(j==0){st.W0=W;st.P0=P;st.Q0=Q;}
        st.worst=std::max({st.worst,std::abs(W-st.W0)/st.W0,std::abs(P-st.P0)/st.W0,std::abs(Q-st.Q0)/st.W0});
        res[0]=I*u;res[1]=T/X;res[2]=Tube*u;res[3]=Px*u;
    }
}
int main(int argc,char** argv){
    if(argc!=9)return 1;
    X=std::atoi(argv[1]);Z=std::atoi(argv[2]);n=X*Z;int steps=std::atoi(argv[3]);
    if(X<12||Z%4!=0||Z<24||steps%20!=0||steps<=0)return 1;
    dx=2.*pi/(k*X);dz=12./Z;
    double dt=2./steps,amp=std::atof(argv[4]),va=std::atof(argv[5]),vb=std::atof(argv[6]);
    double sa=std::atof(argv[7]),sb=std::atof(argv[8]);
    State y=empty(),buf=empty(),g=empty(),f=empty(),sum=empty();
    row ft0(n);
    for(int x=0;x<X;++x)for(int z=0;z<Z;++z){
        int i=x*Z+z;double zz=dz*(z-Z/2);
        auto bump=[](double u){return std::abs(u)<1.?std::exp(1.-1./(1.-u*u)):0.;};
        double phi=k*x*dx;
        y[0][i]=amp*std::cos(phi)*(sa*bump(zz+2.)+sb*bump(zz-2.));
        ft0[i]=amp*k*std::sin(phi)*(sa*va*bump(zz+2.)+sb*vb*bump(zz-2.));
    }
    for(int x=0;x<X;++x)for(int z=0;z<Z;++z){
        int i=x*Z+z;
        double u=Dx(y[0],x,i),v=Dz(y[0],z,i),L=1.+u*u+v*v,c=std::cos(y[0][i]);
        double H=std::sqrt(L/(1.-a*a*c*c-ft0[i]*ft0[i]/L));
        y[2][i]=ft0[i]*H/L;y[3][i]=a*c*c*H;
    }
    Stats st;
    for(int j=0;j<=steps;++j){
        double vals[4];calc(y,f,g,st,j,true,vals);
        if(!j)for(int i=0;i<n;++i)st.errV=std::max({st.errV,std::abs(f[0][i]-ft0[i]),std::abs(f[1][i])});
        std::printf("%.15g %.17g %.17g %.17g %.17g\n",j*dt,vals[0],vals[1],vals[2],vals[3]);
        if(j==steps)break;
        for(int s=0;s<4;++s){
            if(s)calc(buf,f,g,st,j,false,vals);
            for(int c=0;c<4;++c)for(int i=0;i<n;++i){
                if(s==0)sum[c][i]=f[c][i];
                if(s==1||s==2)sum[c][i]+=2.*f[c][i];
                if(s<3)buf[c][i]=y[c][i]+(s==2?dt:.5*dt)*f[c][i];
                else y[c][i]+=dt/6.*(sum[c][i]+f[c][i]);
            }
        }
    }
    std::printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",st.W0*dz/X,st.mind,st.maxf,st.maxangle,st.minw,st.worst,st.errV);
}
