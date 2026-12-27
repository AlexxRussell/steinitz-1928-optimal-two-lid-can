#!/bin/sh
set -eu
export LC_ALL=C
umask 077
cat >interval.hpp <<'END_LID_SOURCE'
// Closed intervals, finite endpoints, default binary64 round-to-nearest.
// Build without fast math, with -ffp-contract=off. No library transcendentals.
#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>
using std::max;
using std::min;
static_assert(std::numeric_limits<double>::is_iec559);
inline double up(double x){
    if(x==0)return 0x1p-1074;
    return std::bit_cast<double>(std::bit_cast<uint64_t>(x)+(x>0?1:-1));
}
inline double dn(double x){return -up(-x);}
struct I{
    double l,h;
    I(double x=0):l(x),h(x){}
    I(double a,double b):l(a),h(b){assert(a<=b && std::isfinite(a)&&std::isfinite(b));}
    double mid()const{return .5*(l+h);}
    double rad()const{return up(max(mid()-l,h-mid()));}
};
I hull(I a,I b){return I(min(a.l,b.l),max(a.h,b.h));}
I cut(I a,I b){return I(max(a.l,b.l),min(a.h,b.h));}
I wrap(double a){return I(dn(a),up(a));}
I err(double a){return I(-a,a);}
double mag(I a){return max(-a.l,a.h);}
I operator+(I a,I b){return I(dn(a.l+b.l),up(a.h+b.h));}
I operator-(I a,I b){return I(dn(a.l-b.h),up(a.h-b.l));}
I operator-(I a){return I(-a.h,-a.l);}
I operator*(I a,I b){
    double u=a.l*b.l,v=a.l*b.h,w=a.h*b.l,x=a.h*b.h;
    return I(dn(min(min(u,v),min(w,x))),up(max(max(u,v),max(w,x))));
}
I inv(I a){assert(a.l>0||a.h<0);return I(dn(1/a.h),up(1/a.l));}
I operator/(I a,I b){return a*inv(b);}
I sq(I a){return I(a.l<=0 && a.h>=0?0:dn(min(a.l*a.l,a.h*a.h)),up(mag(a)*mag(a)));}
I root(I a){assert(a.l>=0);return I(max(0.,dn(std::sqrt(a.l))),up(std::sqrt(a.h)));}
I Pi=wrap(0x1.921fb54442d18p+1);
I atanpt(double x){
    bool big=std::abs(x)>1;
    I u=big?inv(I(x)):I(x);
    for(int i=0;i<2;i++)u=u/(1+root(1+sq(u)));
    I v=sq(u),p=0;
    for (int i=13;i>=0;i--)p=inv(I(2*i+1))-v*p;
    I a=4*u*p+err(1e-20); // |u|<.2
    return big?((x>0?Pi:-Pi)/2-a):a;
}
I at(I x){return hull(atanpt(x.l),atanpt(x.h));}
void show(const char *s,I x){std::printf("%s [%.17g, %.17g]\n",s,x.l,x.h);}
struct J{
    I x,d;
    J(double a=0):x(a),d(0){}
    J(I v,I p=0):x(v),d(p){}
};
J operator+(J a,J b){return {a.x+b.x,a.d+b.d};}
J operator-(J a,J b){return {a.x-b.x,a.d-b.d};}
J operator-(J a){return {-a.x,-a.d};}
J operator*(J a,J b){return {a.x*b.x,a.x*b.d+b.x*a.d};}
J operator/(J a,J b){I q=a.x/b.x;return {q,(a.d-b.d*q)/b.x};}
J sq(J a){return {sq(a.x),2*a.x*a.d};}
J root(J a){I q=root(a.x);return {q,a.d/(2*q)};}
J at(J a){return {at(a.x),a.d/(1+sq(a.x))};}
I val(I a){return a;} I val(J a){return a.x;}
double slope(I){return 0;}double slope(J a){return mag(a.d);}
template<class R>struct Triple{R t=0,A=0,M=0;};
// Quadrature on v*[0,1]. Uniform composite Gauss of order 12.
constexpr double xr[6]={0x1.007a5f8f630e4p-3,0x1.78a8d20a8b19dp-2,0x1.2cb4f05c077f9p-1,0x1.8a30aeed88f36p-1,0x1.cee874ffb88b4p-1,0x1.f68f1d8e42e81p-1};
constexpr double wr[6]={0x1.fe40ce6d4f025p-3,0x1.de3155c256ab5p-3,0x1.a0163e6b1ab72p-3,0x1.47d7258f22d8fp-3,0x1.b60602bce6181p-4,0x1.8275d9dea6d8fp-5};
I widen(I v,double e){return v+err(e);}
J widen(J v,double e){return J(v.x+err(e),v.d+err(1e4*e));}
template<bool all=true,class R>
Triple<R> integrate(R a,R K,R v,int n=32,bool average=false){
    assert(val(a).l>=.249 && val(a).h<=.30 && val(K).l>=-.2 && val(K).h<=1.8 && mag(val(v))<=1.6);
    assert(slope(a)<=10&&slope(K)<=10&&slope(v)<=10);
    assert(n>0 && n<=128);
    // Cauchy radius .10, 6e-15 * (10/n)^24 times integrand bound.
    double E=6.1e-15;
    for(int i=0;i<24;++i)E=up(E*up(10./n));
    Triple<R> sum;
    for(int i=0;i<n;i++){
        Triple<R> block;
        for(int j=0;j<6;j++)for(int s:{-1,1}){
            R u=(I(2*i+1)+s*wrap(xr[j]))/(2*n);
            R w=wrap(wr[j]);
            R r=1+sq(v*u),H=K/r;
            R L=root(1-sq(a)+sq(2*H-a));
            block.t=block.t+w*(2*H)/(r*L);
            if constexpr(all){
                block.M=block.M+w/L;
                block.A=block.A+w*(a+(a-2*H)/L)/(2*(1-sq(a)));
            }
        }
        sum.t=sum.t+block.t;sum.M=sum.M+block.M;sum.A=sum.A+block.A;
    }
    R sc=(average?R(1):v)/(2*n);
    return {widen(sum.t*sc,20*E),widen(sum.A*sc,100*E),widen(sum.M*sc,20*E)};
}
END_LID_SOURCE
cat >pair.hpp <<'END_LID_SOURCE'
#include "interval.hpp"
template<class R>struct Edge {
    R b,z,u,x,a,C,c,d,w,m,T,Xi,chi;
    R k[2],v[2],omega[2],f[2],M[2],N[2],W,H;
    Edge(R b0,R z0,R u0,R x0,bool alt=false):b(b0),z(z0),u(u0),x(x0){
        C=3*b-1;a=2*b-1;
        if(alt){d=x;x=root(1-sq(d));u=u*d;}else d=root(1-sq(x));c=root(1-sq(u));w=root(1+sq(z));m=c*d;
        T=sq(c)+C*(1-b)*sq(z)+sq(c*z*x)-2*C*u*z*w*d;
        Xi=2*C*z*m;
        R D=sq(c)*(1+sq(z*x))-sq(C*z);
        if(val(D).l>.1)chi=at(Xi/D);
        else if(val(Xi).l>0)chi=Pi/2-at(D/Xi);
        else chi=at((C*z+w*c*x)/m)+at((C*z-w*c*x)/m);
        for(int i=0;i<2;i++){
            int j=i?-1:1;
            R s=u*d+(j*c)*x,X=-z*s/w;
            k[i]=a*sq(z)+z*w*s;
            v[i]=z*(m-(j*u)*x);
            omega[i]=at(((C-sq(c)*X)*v[i]-c*u*w*(1-sq(X)))/(sq(c)-C*X));
        }
    }
    void eval(int n){
        W=0;
        for(int i=0;i<2;i++){
            auto [t,A,B]=integrate(a,k[i]+a,v[i],n);
            f[i]=omega[i]-t;M[i]=B;N[i]=A;
            W=W+B/2-k[i]*f[i];
        }
        H=2*W-3*b*z*m/C-2*b*(N[0]+N[1]);
    }
};
struct Domain {I b,z,u,x;};
Edge<I> edge(Domain r){return Edge<I>(r.b,r.z,r.u,r.x);}
Edge<J> diff(Domain r,int j){
    return Edge<J>(J(r.b,j==0),J(r.z,j==1),J(r.u,j==2),J(r.x,j==3));
}
Domain center(Domain r){return {r.b.mid(),r.z.mid(),r.u.mid(),r.x.mid()};}
END_LID_SOURCE
cat >constants.hpp <<'END_LID_SOURCE'
#pragma once
#include "pair.hpp"
#include <chrono>
const I Kstar=I(16525646134.,16525646136.)/100000000;
const I Bstar=I(633461353141.,633461353145.)/1e12;
const I Tstar=I(95373556389.,95373556394.)/1e11;
const I match=243*Pi*sq(Bstar)*Tstar/(2*(3*Bstar-1));
const I q=I(9)/100;
const I zero=I(0);
const Domain whole{{.62999,.63901},{0,1.55},{0,.55},{0,.8}};
void display(Domain r){
    show("b",r.b);show("z",r.z);show("u",r.u);show("x",r.x);
}
bool contains(I a,I b){return a.l<=b.l&&a.h>=b.h;}
bool inside(I a,I b){return a.l>b.l&&a.h<b.h;}
bool nonzero(I a){return a.l>0||a.h<0;}
END_LID_SOURCE
cat >compare.cc <<'END_LID_SOURCE'
#include "constants.hpp"
int near=0;
bool acceptable(Domain r,int &split){
    auto [b,z,u,x]=r;
    double rad[]={b.rad(),z.rad(),u.rad(),x.rad()};
    double score[]={5*rad[0],rad[1],1.4*rad[2],rad[3]};
    auto select=[&](){split=std::max_element(score,score+4)-score;};
    select();
    if(score[split]>.078)return false;
    auto e=edge(r);
    if(e.k[1].h<0||e.k[0].l>.85)return true;
    bool reg=inside(z,whole.z)&&inside(u,whole.u)&&x.h<whole.x.h&&e.k[1].l>0&&e.k[0].h<.85;
    bool cross=e.k[0].h>=q.l&&e.k[1].l<=q.h;
    bool large=e.chi.h>=Pi.l/2;
    bool small=e.k[1].l<=q.h;
    bool tangent=e.k[1].h>=q.l;
    bool local=inside(z,I(.625,.647))&&inside(u,I(.112,.132))&&x.h<.012;
    double target=large?1.6:cross?.8:0;
    e.eval(6);
    // Derivatives of the moment coordinates
    auto d0=diff(r,0),d1=diff(r,1),d2=diff(r,2),d3=diff(r,3);
    Edge<J>* d[]={&d0,&d1,&d2,&d3};
    auto c=edge(center(r));c.eval(7);
    I A=243*Pi*sq(b),A0=243*Pi*sq(c.b);
    I g=A*e.T/(2*e.C);
    I s0=A0*c.W;
    I grad[4];
    for(int j=0;j<4;j++){
        grad[j]=-A*(e.f[0]*d[j]->k[0].d+e.f[1]*d[j]->k[1].d);
        if(j==0)grad[j]=grad[j]+A/b*e.H;
    }
    auto test=[&](I h,I line,bool interior,double threshold){
        I w=s0-h*c.chi-line;
        double t[]= {0,0,0,0};

        for(int j=0;j<4;j++){
            I a=grad[j]+(g-h)*d[j]->chi.d;
            if(j==1&&z.l==0&&a.l>0&&threshold==0&&line.h<=0)return true;
            if(interior&&(j!=0||inside(b,whole.b))&&nonzero(a))return true;
            t[j]=up(mag(a)*rad[j]);
            w=w+err(t[j]);
        }
        if(w.l>threshold)return true;
        for(int j=0;j<4;j++)score[j]=t[j]+.1*score[j];
        select();
        return false;
    };
    if(!test(Kstar-.25,zero,reg&&!cross&&!large,target))return false;
    if(small&&!cross&&!test(Kstar,zero,reg,0))return false;
    if(tangent){
        if(local){near++;return true;}
        if(!test(match,(Kstar-match)*(Pi/3),reg&&!cross,0))return false;
    }
    return true;
}
int main(){
    auto start=std::chrono::steady_clock::now();
    std::vector<Domain> L{whole};
    for(int i=0;i<5000000;i++){
        if(L.empty()){
            std::printf("verified %d boxes, local %d\n",i,near);return 0;
        }
        auto r=L.back(); L.pop_back();
        int j=0;
        if(i%100000==99999){
            auto sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            std::printf("%d  %.1f s  z %.5f u %.5f x %.5f\n",i,sec,r.z.mid(),r.u.mid(),r.x.mid());std::fflush(stdout);
            if(sec>900)return 2;
        }
        if(acceptable(r,j))continue;
        I* p[]={&r.b,&r.z,&r.u,&r.x};I a=*p[j];double m=a.mid();
        if(a.rad()<1e-8){
            display(r);auto g=edge(r);g.eval(14);show("W",g.W);show("chi",g.chi);
            show("D",243*Pi*sq(g.b)*g.W-Kstar*g.chi);show("big",g.k[0]);show("little",g.k[1]);
            return 1;
        }
        *p[j]=I(a.l,m);L.push_back(r);*p[j]=I(m,a.h);L.push_back(r);
    }
    return 3;
}
END_LID_SOURCE
cat >critical.cc <<'END_LID_SOURCE'
#include "constants.hpp"
I det(I A[3][3]){
    I v;
    for(int i=0;i<3;i++){
        int j=(i+1)%3,k=(i+2)%3;
        v=v+A[0][i]*(A[1][j]*A[2][k]-A[1][k]*A[2][j]);
    }
    return v;
}
I block(I a,int j,int n){return a.l+(I(a.h)-a.l)*I(j,j+1)/n;}
void symforce(Domain R){
    int n=4;
    for(int b=0;b<n;b++)for(int z=0;z<n;z++)for(int u=0;u<n;u++)for(int x=0;x<n;x++){
        Domain r{block(R.b,b,n),block(R.z,z,n),block(R.u,u,n),block(R.x,x,n)};
        I M[3][3];
        for(int j=0;j<3;j++){
            auto p=diff(r,j+1);
            M[0][j]=p.chi.d;M[1][j]=p.k[0].d;M[2][j]=p.k[1].d;
            if(j==2){
                p.eval(7);
                assert((p.f[0].d-p.f[1].d).h<0);
            }
        }
        assert(nonzero(det(M)));
    }
}
I potential(Edge<I>&p){return 243*Pi*sq(p.b)*p.T/(2*p.C)-match;}
void critical(Domain R){
    R.x=0;
    std::vector<Domain> pending{R};
    for(int i=0;i<500000;i++){
        if(pending.empty()){
            std::printf("critical covered by %d boxes\n",i);return;
        }
        Domain r=pending.back();pending.pop_back();
        auto e=edge(r);
        if(nonzero(potential(e)))continue;
        e.eval(7);
        if(nonzero(e.f[0]))continue;
        if((e.H.l>0&&r.b.l>R.b.l)||(e.H.h<0&&r.b.h<R.b.h))continue;
        I G[3][3];
        auto c=edge(center(r));c.eval(8);
        I s[]={c.H,potential(c),c.f[0]};
        I *p[]={&r.b,&r.z,&r.u};
        for(int j=0;j<3;j++){
            auto v=diff(r,j);v.eval(7);
            G[0][j]=v.H.d;G[1][j]=(243*Pi*sq(v.b)*v.T/(2*v.C)).d;G[2][j]=v.f[0].d;
            for(int k=0;k<3;k++)s[k]=s[k]+G[k][j]*(*p[j]-p[j]->mid());
        }
        if(nonzero(s[1])||nonzero(s[2])||(s[0].l>0&&r.b.l>R.b.l)||(s[0].h<0&&r.b.h<R.b.h))continue;
        if(inside(r.b,I(.6333,.6336))&&inside(r.z,I(.636,.637))&&inside(r.u,I(.121,.122)))continue;
        double t[]={r.b.rad()*3,r.z.rad(),r.u.rad()};
        int j=std::max_element(t,t+3)-t;
        if(t[j]<1e-8){display(r);std::abort();}
        I a=*p[j];
        *p[j]=I(a.l,a.mid());pending.push_back(r);
        *p[j]=I(a.mid(),a.h);pending.push_back(r);
    }
    std::abort();
}
int main(){
    Domain R{whole.b,I(.625,.647),I(.112,.132),I(0,.012)};
    symforce(R);critical(R);
    Domain r{I(.6333,.6336),I(.636,.637),I(.121,.122),0};
    I G[3][3];
    for(int j=0;j<3;j++){
        auto v=diff(r,j);v.eval(8);
        G[0][j]=v.H.d;G[1][j]=(243*Pi*sq(v.b)*v.T/(2*v.C)).d;G[2][j]=v.f[0].d;
    }
    show("Jacobian",det(G));assert(nonzero(det(G)));
}
END_LID_SOURCE
cat >extra.cc <<'END_LID_SOURCE'
#include "constants.hpp"
struct Rule{double maxT,q,rho;};
Rule rules[]={{1.002,.107,.25},{1.012,.13,.17},{1.021,.15,.13},{1.032,.175,.085},{10,.20,0}};
bool low=false;
bool aux(Domain r,bool neg,bool alt,int &j){
    auto [b,z,u,x]=r;
    I gamma1=I(low?49:32)/1000;
    double rad[]={b.rad(),z.rad(),u.rad(),x.rad()};
    double score[]={5*rad[0],rad[1],(alt?.55:1.3)*rad[2],rad[3]};
    auto select=[&](){j=std::max_element(score,score+4)-score;};
    select();
    if(score[j]>.067)return false;
    if(alt&&u.l*x.l>.50)return true;
    auto e=Edge<I>(b,z,u,x,alt);
    if(low&&e.T.l>1)return true;
    if(e.k[1].h+e.a.h<0||e.k[0].l>.85||e.u.l>.50||(neg?e.k[1].l>0:e.k[1].h<0))return true;
    if(!neg && e.k[1].h<q.l)return true; // see separate predicate for k<.09
    if(e.k[1].l+e.a.l<-.19||e.k[0].h+e.a.h>1.8)return false;
    if(!neg&&e.k[1].l>.1071&&e.T.h<1.00199)return true;
    if(alt&&x.l==0&&z.l==0){
        if(z.h<.001 && x.h<.02)return true; // corner, separate
        j=z.rad()>x.rad()*.1?1:3;return false;
    }
    e.eval(6);
    if(low && e.f[1].h>=.23999)return false;
    Edge<J> d[4]={{J(b,1),J(z),J(u),J(x),alt},{J(b),J(z,1),J(u),J(x),alt},{J(b),J(z),J(u,1),J(x),alt},{J(b),J(z),J(u),J(x,1),alt}};
    auto c=Edge<I>(b.mid(),z.mid(),u.mid(),x.mid(),alt);c.eval(7);
    I A=243*Pi*sq(b),A0=243*Pi*sq(c.b),g=A*e.T/(2*e.C);
    I s0=A0*c.W,grad[4];
    if(neg)s0=s0-A0*gamma1*c.f[1];
    for(int m=0;m<4;m++){
        grad[m]=-A*(e.f[0]*d[m].k[0].d+e.f[1]*d[m].k[1].d);
        if(m==0)grad[m]=grad[m]+A/b*e.H;
        if(neg){
            auto &p=d[m];
            auto y=integrate<false>(p.a,p.k[1]+p.a,p.v[1],6);
            grad[m]=grad[m]-(243*Pi*sq(p.b)*gamma1*(p.omega[1]-y.t)).d;
        }
    }
    double bottom=-100;
    for(auto row:rules){
        double floor=bottom;bottom=row.maxT;
        if(e.T.l>up(row.maxT)||e.T.h<dn(floor))continue;
        if(!neg&&row.maxT==1.002&&e.k[1].l>up(row.q))continue;
        bool barrier=neg?e.k[0].h>=dn(row.q):e.k[1].l<=up(row.q);
        if(row.rho==0)barrier=false;
        I rho=wrap(row.rho);
        I h=barrier||!neg?Kstar-rho:Kstar;
        I threshold=barrier?Pi*rho:I(0);
        I w=s0-h*c.chi-threshold;
        double t[]={0,0,0,0};
        bool ok=false;
        for(int m=0;m<4;m++){
            I a=grad[m]+(g-h)*d[m].chi.d;
            if(m==3&&alt&&x.l==0&&a.l>0&&!barrier)ok=true;
            if(m==1&&z.l==0&&a.l>0&&!barrier)ok=true;
            t[m]=up(mag(a)*rad[m]);
            w=w+err(t[m]);
        }
        if(w.l>0||ok)continue;
        for(int m=0;m<4;m++)score[m]=t[m]+.2*score[m];
        select();
        if(score[j]<1e-6){
            display(r);show("U",e.k[0]);show("V",e.k[1]);show("T",e.T);show("f2",e.f[1]);
            show("chi",e.chi);show("margin",w);std::printf("q=%g\n",row.q);
            std::exit(1);
        }
        return false;
    }
    return true;
}
int main(int argc,char **argv){
    int mode=argc==2?std::atoi(argv[1]):0;
    assert(0<=mode&&mode<=4);
    low=mode>=3;
    bool neg=mode!=0,alt=mode==2||mode==4;
    Domain first=whole;
    first.u=alt?I(0,1):I(0,.5);
    if(alt){first.z=I(0,.8);first.x=I(0,up(.6));}
    auto start=std::chrono::steady_clock::now();
    std::vector<Domain>L{first};
    for(int i=0;i<3000000;i++){
        if(L.empty()){std::printf("verified mode %d, %d boxes\n",mode,i);return 0;}
        auto r=L.back();L.pop_back();
        if(i%100000==99999){
            double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            std::printf("%d  %.1f s  z %.5f u %.5f x %.5f\n",i,sec,r.z.mid(),r.u.mid(),r.x.mid());std::fflush(stdout);
            if(sec>900)return 2;
        }
        int j=0;
        if(aux(r,neg,alt,j))continue;
        I *p[]={&r.b,&r.z,&r.u,&r.x};I a=*p[j];double m=a.mid();assert(m>a.l&&m<a.h);
        *p[j]=I(a.l,m);L.push_back(r);*p[j]=I(m,a.h);L.push_back(r);
    }
    return 3;
}
END_LID_SOURCE
cat >corner.cc <<'END_LID_SOURCE'
#include "constants.hpp"
// atan(t)/t
I ar(I t){return I(1)-I(0,1)*sq(t)/3;}
int main(){
    for(int j=0;j<20;j++)for(int l=0;l<1000;l++)for(int k=0;k<10;k++){
        I b=whole.b.l+(I(whole.b.h)-whole.b.l)*I(j,j+1)/20;
        I a=2*b-1,C=3*b-1,z=I(0,.001),d=I(k,k+1)/500;
        I x=root(1-sq(d)),p=I(l,l+1)/1000,u=d*p,w=root(1+sq(z)),c=root(1-sq(u));
        I chi=2*C*c/(sq(c)*(1+sq(z*x))-sq(C*z));
        chi=chi*ar(z*d*chi); // angle / (z*d)
        I W;
        for(int s:{1,-1}){
            I si=u*d+s*c*x,X=-z*si/w,K=a*z+w*si,V=c-s*p*x;
            // K=k/z, V=v/(zd)
            I Y=((C-sq(c)*X)*z*V-c*p*w*(1-sq(X)))/(sq(c)-C*X);
            I omega=Y*ar(d*Y);
            I H=(a+z*K)/(1+sq(z*d*V)*I(0,1)),L=root(1-sq(a)+sq(2*H-a));
            I tau=V*2*H/((1+sq(z*d*V)*I(0,1))*L); // theta/(zd)
            I f=omega-z*tau; // f/d
            W=W+V/(2*L)-K*f;
            if(s==-1 && f.h>0){
                // drop the negative term in numerator of tan(omega)
                I top=(C-sq(c)*X)*V/(sq(c)-C*X);
                W=W-I(32)/1000*I(0,max(0.,(top-tau).h));
            }
        }
        I F=243*Pi*sq(b)*W-Kstar*chi;
        if(F.l<=0){show("b",b);show("d",d);show("p",p);show("F",F);return 1;}
    }
    std::puts("corner covered");
}
END_LID_SOURCE
cat >turn.cc <<'END_LID_SOURCE'
#include "constants.hpp"
I ac(I y){
    double l=mag(y),h=max(0.,max(y.l,-y.h));
    I L=l<1e-6?I(.999999999999,1):at(I(l))/l;
    I H=h<1e-6?I(1):at(I(h))/h;
    return I(L.l,H.h);
}
bool test(Domain r,int mode,int &split){
    auto [b,p,u,t]=r;

    double choices[]={(mode>=2?1.5:4)*b.rad(),p.rad(),(mode>=2?.6:2)*u.rad(),(mode>=2?.24:1)*t.rad()};
    split=std::max_element(choices,choices+4)-choices;
    if(choices[split]>.064)return false;
    bool rev=mode<2;
    // reverse: p=z/u, t=x (mode 0) or -d (mode 1)
    // mixed: p=z, t=d/u
    I a=2*b-1,C=3*b-1,c=root(1-sq(u));
    I z=rev?u*p:p,d=rev?(mode==0?-root(1-sq(t)):-t):u*t;
    I x=mode==0?t:root(1-sq(d));
    I w=root(1+sq(z));
    I T=C*(1-b)+sq(c*x);
    if(rev&& (T*sq(p)-2*C*p*w*d).l>1)return true;
    if(mode==2&&(T*sq(z)-sq(u)-2*C*u*z*w*d).l>0)return true;
    if(mode==3&&(T*sq(z)-sq(u)-2*C*u*z*w*d).h<0)return true;
    I K[2],S[2],V[2],Y[2],M=0,W=0;
    for(int i=0;i<2;i++){
        int j=i?-1:1;
        S[i]=u*d+(j*c)*x;
        K[i]=a*sq(z)+z*w*S[i];
        if(K[i].h+a.h<0)return true;
        if(K[i].l+a.l<-.19)return false;
        V[i]=rev?p*(c*d-(j*u)*x):z*(c*t-j*x);
        I X=-z*S[i]/w;
        I ang=((C-sq(c)*X)*V[i]-c*w*(1-sq(X)))/(sq(c)-C*X);
        auto A=integrate(a,a+K[i],u*V[i],6,true);
        Y[i]=ang*ac(u*ang)-V[i]*A.t;
        M=M+V[i]*A.M/2;
        W=W-K[i]*Y[i];
    }
    if(rev&&(Y[1]*u).h<-.24001)return Y[0].h<=0;
    if(Y[0].h>0 || Y[1].h>0)return false;
    // low endpoint has negative k, possible additional negative k on high side only helps
    W=W+M-(mode==3?I(32):I(49))/1000*Y[1];
    I den=sq(c)*(1+sq(z*x))-sq(C*z);
    I a0=2*C*c*(rev?p*d:z*t)/den,chi=a0*ac(u*a0);
    I margin=243*Pi*sq(b)*W-Kstar*chi;
    if(margin.l<=0 || (rev && (margin+chi/4).l<=0))return false;
    I A=K[0];
    if(A.h<.10699)return true;
    if((margin+chi/4).l*u.l>.78541)return true;
    if(mode==3){
        // assign the same four thresholds in T as in extra.cc
        I E=1+T*sq(z)-sq(u)-2*C*u*z*w*d;
        if(E.l>1.03201)return true;
        if(E.l>1.02101 && (A.h<.17499 || (margin+.085*chi).l*u.l>.2671))return true;
        if(E.l>1.01201 && (A.h<.14999 || (margin+.13*chi).l*u.l>.4085))return true;
        if(E.l>1.00201 && (A.h<.12999 || (margin+.17*chi).l*u.l>.5341))return true;
    }
    if(choices[split]<.00001){display(r);show("K1",A);show("K2",K[1]);show("E",1+T*sq(z)-sq(u)-2*C*u*z*w*d);show("margin",margin);show("f2",Y[1]*u);std::exit(1);}
    return false;
}
int main(){
    for(int mode=0;mode<4;mode++){
        std::vector<Domain>L{{whole.b,I(0,mode<2?1:.40),I(0,.39),I(0,mode==0?.80:mode==1?up(.60):1)}};
        for(int n=0;n<=1200000;n++){
            if(L.empty()){printf("mode %d %d boxes\n",mode,n);break;}
            int j;
            Domain r=L.back();L.pop_back();
            if(test(r,mode,j))continue;
            I *P[]={&r.b,&r.z,&r.u,&r.x};I a=*P[j];double m=a.mid();
            if(a.rad()<1e-8){display(r);return 1;}
            *P[j]=I(a.l,m);L.push_back(r);*P[j]=I(m,a.h);L.push_back(r);
        }
        assert(L.empty());
    }
}
END_LID_SOURCE
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG compare.cc -o compare
./compare
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG critical.cc -o critical
./critical
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG extra.cc -o extra
./extra
./extra 1
./extra 2
./extra 3
./extra 4
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG corner.cc -o corner
./corner
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG turn.cc -o turn
./turn
