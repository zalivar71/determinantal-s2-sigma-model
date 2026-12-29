// Periodic serial RK4 on the tangent bundle.
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstddef>
struct V{double x,y,z;};
struct S{V n,p;};
static_assert(sizeof(S)==6*sizeof(double));
static inline V operator+(V a,V b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
static inline V operator-(V a,V b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
static inline V operator*(V a,double b){return {a.x*b,a.y*b,a.z*b};}
static inline double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static inline S shift(S a,S b,double dt){return {a.n+b.n*dt,a.p+b.p*dt};}
static inline S project(S a){
    V n=a.n*(1/std::sqrt(dot(a.n,a.n)));
    return {n,a.p-n*dot(n,a.p)};
}
struct Edge{V m,g;double c,f,df;};
static inline Edge get(V n,V m,double scale){
    double c=dot(m,n),q=std::max(-1.+1.e-12,std::min(1.,c)),u=1-q,f,df;
    if(u<1.e-3){
        f=1.+u*(1./3.+u*(2./15.+u*(2./35.+u*(8./315.+u*(8./693.+u*(16./3003.+u*16./6435.))))));
        df=-(1./3.+u*(4./15.+u*(6./35.+u*(32./315.+u*(40./693.+u*(96./3003.+u*112./6435.))))));
    }else{
        double v=u*(2-u);
        f=std::acos(q)/std::sqrt(v);df=(q*f-1.)/v;
    }
    return {m,(m-n*c)*(scale*f),c,scale*f,scale*df};
}
static inline void one(S* r,const S* s,int k,const int* adj,double ih){
    V n=s[k].n,p=s[k].p;
    double pp=dot(p,p);
    bool same=true;
    for(int j=0;j<6;++j){
        V m=s[adj[j]].n;
        if(m.x!=n.x || m.y!=n.y || m.z!=n.z){same=false;break;}
    }
    if(same){
        // Exactly identical neighbours have zero geodesic gradient; incoming edge terms remain.
        r[k].n=p*(1./std::sqrt(1.+pp));return;
    }
    Edge g[6];V total[6]={};
    for(int j=0;j<6;++j)g[j]=get(n,s[adj[j]].n,(j%2?-ih:ih));
    V v{};
    for(int a=0;a<2;++a)for(int b=2;b<4;++b){
        int c=4+((a^b)&1);
        V x=g[a].g,y=g[b].g,z=g[c].g;
        double X=dot(x,x),Y=dot(y,y),Z=dot(z,z),A=dot(x,y),B=dot(x,z),C=dot(y,z);
        double px=dot(p,x),py=dot(p,y),pz=dot(p,z);
        double w=.25/std::sqrt(1.+X+Y+Z+(X*Y-A*A)+(X*Z-B*B)+(Y*Z-C*C)+pp+px*px+py*py+pz*pz);
        v=v+(p+x*px+y*py+z*pz)*w;
        total[a]=total[a]+(x*(1.+Y+Z)-y*A-z*B+p*px)*w;
        total[b]=total[b]+(y*(1.+X+Z)-x*A-z*C+p*py)*w;
        total[c]=total[c]+(z*(1.+X+Y)-x*B-y*C+p*pz)*w;
    }
    V local{};
    for(int j=0;j<6;++j){
        V K=total[j];auto e=g[j];double t=e.df*dot(e.m,K);
        local=local+K*(e.c*e.f)-e.m*t;
        S& nb=r[adj[j]];
        nb.p=nb.p-n*t-K*e.f;
    }
    r[k].p=r[k].p+local;r[k].n=v;
}
static void rhs(int N,double ih,const S* s,S* r){
    int L=N*N*N;
    std::fill(r,r+L,S{});
    for(int i=0,k=0;i<N;++i)for(int j=0;j<N;++j)for(int l=0;l<N;++l,++k){
        int adj[6]={k+N*N*(i==N-1?1-N:1),k-N*N*(i?1:1-N),k+N*(j==N-1?1-N:1),k-N*(j?1:1-N),
                    k+(l==N-1?1-N:1),k-(l?1:1-N)};
        one(r,s,k,adj,ih);
    }
    for(int k=0;k<L;++k){
        auto n=s[k].n;auto& a=r[k];
        a.n=a.n-n*dot(a.n,n);
        a.p=a.p-n*(dot(n,a.p)+dot(s[k].p,a.n));
    }
}
extern "C" double advance67(S* s,int N,double h,double step,int count){
    if(!s||N<5||N>160||h<=0||step<=0||count<0)return -1;
    int L=N*N*N;
    std::vector<S> temp(L),acc(L),r(L);double err=0.;
    for(int t=0;t<count;++t){
        for(int j=0;j<4;++j){
            rhs(N,1/h,j?temp.data():s,r.data());
            for(int i=0;i<L;++i){
                acc[i]=shift(j?acc[i]:s[i],r[i],step/(j==0||j==3?6.:3.));
                if(j<3)temp[i]=project(shift(s[i],r[i],step*(j==2?1.:.5)));
                else{
                    err=std::max(err,std::max(std::abs(dot(acc[i].n,acc[i].p)),std::abs(1.-dot(acc[i].n,acc[i].n))));
                    s[i]=project(acc[i]);
                }
            }
        }
    }
    return err;
}
