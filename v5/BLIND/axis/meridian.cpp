// Independent axisymmetric graph evolution for m=0. LAB coordinates, optional rigid target frame, no shape constraint.
// Six doubles per grid point: unit N and lab velocity. Row ghosts even on r, periodic on z.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
#include <stdexcept>
using namespace std;

struct V{
    double x,y,z;
    V rot()const{return {-y,x,0.};}
    V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
    V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
    V operator*(double k)const{return {x*k,y*k,z*k};}
    double dot(V b)const{return x*b.x+y*b.y+z*b.z;}
};
struct Y{V n,v;
    Y operator+(Y b)const{return {n+b.n,v+b.v};}
    Y operator-(Y b)const{return {n-b.n,v-b.v};}
    Y operator*(double c)const{return {n*c,v*c};}
};
static_assert(sizeof(Y)==6*sizeof(double));
inline void save(FILE *f,const void *p,size_t n){
    if(fwrite(p,1,n,f)!=n) throw runtime_error("output");
}
struct Run{
    int R,Z,B; double h,dt,a,b,dmin=100,dotmin=1,nerr=0,verr=0,spin=0;
    vector<Y> x,q,e;
    int step_id=0;
    bool shifted=false, normalize=true, whole=false;
    Run(int R,int Z,double h,double dt,double a):
      R(R),Z(Z),B(Z+8),h(h),dt(dt),a(a),b(sqrt(1-a*a)),
      x((R+9)*B),q(x.size()),e(x.size()){}
    int idx(int i,int j){return (i+4)*B+j+4;}
    void ghosts(vector<Y>&w){
        for(int i=0;i<=R;i++){
            auto p=&w[idx(i,0)];
            for(int d=1;d<=4;d++){p[-d]=p[Z-d];p[Z+d-1]=p[d-1];}
        }
        for(int i=1;i<=4;i++){
            copy_n(&w[idx(i,-4)],B,&w[idx(-i,-4)]);
            copy_n(&w[idx(R-i,-4)],B,&w[idx(R+i,-4)]);
        }
    }
    inline Y der(const Y *p,int d)const{
        return ((p[d]-p[-d])*8-(p[2*d]-p[-2*d]))*(1/(12*h));
    }
    inline V second(const Y *p,int d)const{
        return ((p[d].n+p[-d].n)*16-(p[2*d].n+p[-2*d].n)-p[0].n*30)*(1/(12*h*h));
    }
    inline V composed(const Y *p,int d)const{
        return ((p[d].n+p[-d].n)*16+(p[2*d].n+p[-2*d].n)*64
                -(p[3*d].n+p[-3*d].n)*16+(p[4*d].n+p[-4*d].n)-p[0].n*130)*(1/(144*h*h));
    }
    inline V mixed(const Y *p)const{
        return ((der(p+B,1).n-der(p-B,1).n)*8-(der(p+2*B,1).n-der(p-2*B,1).n))*(1/(12*h));
    }
    // Stage at q, or x. Stencils read only this stage. Store the new stage
    // in the OTHER work plane; accumulate RK4 in e.
    vector<Y> zbuf;
    void evolve(vector<Y>&w,vector<Y>&out,int stage){
        ghosts(w);
        double bb=stage==1||stage==2?dt/2:dt;
        for(int i=0;i<=R;i++){
            for(int j=0;j<Z;j++){
                int k=idx(i,j);
                const auto p=&w[k];
                auto N=p->n,T=p->v;
                auto X=der(p,B),Yz=der(p,1);
                V U=X.n,Zd=Yz.n;
                double xx=1+U.dot(U),zz=1+Zd.dot(Zd),xz=U.dot(Zd);
                double c=xx*zz-xz*xz;
                double ir=zz/c,iz=xx/c,ij=-xz/c;
                double vt=T.dot(U),vz=T.dot(Zd);
                double r=ir*vt+ij*vz,z=ij*vt+iz*vz;
                double A=1-T.dot(T)+vt*r+vz*z;
                if(!(A>0.) || !isfinite(c)){
                    fprintf(stderr,"D failure t=%g stage=%d r=%g z=%g A=%g D=%g minD=%g min_dot=%g\n",
                        step_id*dt,stage,i*h,(j-Z/2)*h,A,A*c,dmin,dotmin);
                    throw runtime_error("D");
                }
                dmin=min(dmin,c*A);
                V rr=second(p,B),ss=second(p,1);
                V rs=shifted?mixed(p):(second(p,B+1)-second(p,B-1))*.25;
                V F=X.v*(2*r)+Yz.v*(2*z)+rr*(A*ir-r*r)+ss*(A*iz-z*z)+rs*(2*(A*ij-r*z));
                if(shifted)
                    F=F+(rr-composed(p,B))*(r*r)+(ss-composed(p,1))*(z*z);
                F=F+(i==0?rr:U*(1/(i*h)))*A;
                // Covariant 2nd derivative on the unit sphere
                V acc=F-N*(N.dot(F)+T.dot(T));
                Y d{T-N.rot()*spin,acc-T.rot()*spin};
                if(stage==1){
                    dotmin=min(dotmin,min(N.dot(p[B].n),N.dot(p[1].n)));
                    e[k]=d;
                }else if(stage!=4) e[k]=e[k]+d*2;
                if(stage<4) out[k]=x[k]+d*bb;
                else{
                    Y y=x[k]+(e[k]+d)*(dt/6.);
                    double cov=y.n.dot(y.n), nv=y.n.dot(y.v);
                    nerr=max(nerr,abs(cov-1));
                    verr=max(verr,abs(nv));
                    if(!(cov>.9 && cov<1.1 && abs(nv)<.1))throw runtime_error("constraint");
                    if(normalize){
                        y.n=y.n*(1/sqrt(cov));
                        y.v=y.v-y.n*(y.n.dot(y.v));
                    }
                    x[k]=y;
                }
            }
        }
    }
    // Optional side channel, accessible only through a const reference. No feedback.
    void detail(FILE *o,int k) const {
        int i0=int(round(22.5/h)), m=int(round(22.5/h));
        if(i0>=R || 2*m>=Z) throw runtime_error("observation window");
        double inside=2., outside=2.;
        for(int i=0;i<=R;i++){
            auto row=&x[(i+4)*B+4];
            for(int j=0;j<Z;j++){
                auto &n=row[j].n;
                double &target=(i<=i0 && abs(j-Z/2)<=m)?inside:outside;
                target=min(target,n.x*n.x+n.y*n.y);
            }
        }
        double obs[]={double(k),sqrt(inside),sqrt(outside),dmin,dotmin,nerr,verr};
        save(o,obs,sizeof(obs));
        if(k*dt>=18.-1.e-8)
            for(int i=0;i<=i0;i++)save(o,&x[(i+4)*B+4+Z/2-m],(2*m+1)*sizeof(Y));
    }
    void step(){
        if(zbuf.empty())zbuf.resize(x.size());
        evolve(x,q,1);
        evolve(q,zbuf,2);
        evolve(zbuf,q,3);
        evolve(q,x,4);
    }
    void snapshot(FILE*o){
        ghosts(x);
        double W=0,P=0,Q=0,md=10,mx=1;
        double q0=a/b;
        for(int i=0;i<=R;i++){
            double vol=2*acos(-1.)*i*h*h*h*(i==R?1:(i%2?4:2))/3;
            for(int j=0;j<Z;j++){
                const auto p=&x[idx(i,j)];
                V n=p->n,v=p->v, u=der(p,B).n,w=der(p,1).n;
                double g=1+u.dot(u),l=1+w.dot(w),f=u.dot(w);
                double c=g*l-f*f,r=v.dot(u),s=v.dot(w);
                double d=c*(1-v.dot(v))+l*r*r-2*f*r*s+g*s*s;
                if(!(d>0))throw runtime_error("snapshot D");
                double H=c/sqrt(d);
                V pi=(v-u*((r*l-s*f)/c)-w*((s*g-r*f)/c))*H;
                double q=n.x*pi.y-n.y*pi.x;
                W+=vol*(H-a*q-b);
                P-=vol*pi.dot(w);
                Q+=vol*(q-q0);
                md=min(md,d);mx=min(mx,min(n.dot(p[B].n),n.dot(p[1].n)));
            }
        }
        dmin=min(dmin,md);dotmin=min(dotmin,mx);
        double diag[]={W,P,Q,md,mx,dmin,dotmin,nerr,verr};
        save(o,diag,sizeof(diag));
        for(int i=0;i<=(whole?R:int(10/h)+1);i++){
            save(o,&x[idx(i,0)],Z*sizeof(Y));
        }
    }
};
int main(int argc,char**argv){
    if(argc<11 || argc>14)return 2;
    FILE *f=fopen(argv[1],"rb"),*o=fopen(argv[2],"wb");
    if(!f || !o) return 3;
    int R=atoi(argv[3]), Z=atoi(argv[4]), steps=atoi(argv[8]),st=atoi(argv[9]);
    if(R%2 || R<10 || Z%2 || Z<20 || steps<1 || st<1)return 4;
    Run sim(R,Z,atof(argv[5]),atof(argv[6]),atof(argv[7]));
    sim.spin=atof(argv[10]);
    sim.shifted=(argc>=12 && atoi(argv[11])==1);
    // Optional forward tests. Readout never modifies the interior state.
    int options=(argc>=13?atoi(argv[12]):0);
    if(options<0 || options>7)return 9;
    sim.normalize=!(options&1);
    sim.whole=options&2;
    bool blind=options&4;
    if(blind && argc==14)return 9;
    FILE* details=argc==14?fopen(argv[13],"wb"):nullptr;
    if(argc==14 && !details)return 3;
    if(R<10/sim.h+2 || sim.dt>sim.h*.26)return 5;
    for(int i=0;i<=R;i++){
        if(fread(&sim.x[sim.idx(i,0)],sizeof(Y),Z,f)!=size_t(Z))return 6;
    }
    if(fgetc(f)!=EOF)return 7;
    fclose(f);
    for(int k=0;k<=steps;k++){
        if(details)sim.detail(details,k);
        if(!blind){
            if(k%st==0 || k==steps)sim.snapshot(o);
            save(o,&sim.x[sim.idx(0,0)],Z*sizeof(Y));
        }else if(k==steps){
            for(int i=0;i<=R;i++)save(o,&sim.x[sim.idx(i,0)],Z*sizeof(Y));
        }
        sim.step_id=k;
        if(k!=steps){
            try{sim.step();}
            catch(const runtime_error& error){
                fprintf(stderr,"stop at step %d: %s\n",k,error.what());
                fclose(o);
                return 10;
            }
        }
    }
    if(details && fclose(details)!=0)return 8;
    if(fclose(o)!=0)return 8;
}
