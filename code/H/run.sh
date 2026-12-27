#!/bin/sh
set -eu
export LC_ALL=C
umask 077
cat >interval.hpp <<'END_LID_SOURCE'
// Closed intervals, finite endpoints, default binary64 round-to-nearest.
// Build without fast math, with -ffp-contract=off. No library transcendentals.
#pragma once
#ifdef NDEBUG
#error Assertions must remain enabled
#endif
#ifdef __FAST_MATH__
#error Strict arithmetic is required
#endif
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
// Quadrature on v*[0,1]. Uniform composite Gauss of order 12.
constexpr double xr[6]={0x1.007a5f8f630e4p-3,0x1.78a8d20a8b19dp-2,0x1.2cb4f05c077f9p-1,0x1.8a30aeed88f36p-1,0x1.cee874ffb88b4p-1,0x1.f68f1d8e42e81p-1};
constexpr double wr[6]={0x1.fe40ce6d4f025p-3,0x1.de3155c256ab5p-3,0x1.a0163e6b1ab72p-3,0x1.47d7258f22d8fp-3,0x1.b60602bce6181p-4,0x1.8275d9dea6d8fp-5};
END_LID_SOURCE
cat >correction.hpp <<'END_LID_SOURCE'
#pragma once
#include "interval.hpp"
#include <chrono>
const I bRange{.62999,.63901};
const I target=I(165257)/1000;
const I clip=I(-45)/1000, Slope=I(2)/5;
I scale(I b){return 243*Pi*sq(b);}
I larger(I x,I y){return {max(x.l,y.l),max(x.h,y.h)};}
struct Node{I s,s2,w;};
template<int n>const auto &nodes(){
    static const auto v=[](){
        std::vector<Node> r;
        for(int i=0;i<n;i++)for(int j=0;j<6;j++)for(int h:{-1,1}){
            I s=(2*i+1+h*wrap(xr[j]))/(2*n);
            r.push_back({s,sq(s),wrap(wr[j])/(2*n)});
        }
        return r;
    }();
    return v;
}
// Normalized integrals at a possibly negative squared velocity.
struct Avg {
    I m,d,o;
    void eval(I a,I K,I y,I e){
        assert(a.l>=.25&&a.h<=.29&&K.l>=-.15&&K.h<=1.1&&y.l>=-.32&&y.h<=.48&&mag(e)<=1);
        I e2=sq(e),a2=1-sq(a);
        for(auto n:nodes<3>()){
            I p=inv(1+y*n.s2),H=K*p,Y=2*H-a,q=inv(a2+sq(Y));
            I M=n.w*root(q),g=2*H*p*M,O=n.w*e/(1+(y*e2)*n.s2);
            m=m+M;d=d+g;o=o+O;
        }
        I eps=err(3e-7);
        m=m+eps;d=d+eps;o=o+eps;
    }
};
struct Base{
    I h;
    void eval(I b,I t){
        I C=3*b-1,D=1-b,a=2*b-1,L=C*D,lam=target/scale(b),y=t/L,k=a*y;
        Avg s;s.eval(a,a+k,y,C);
        I f=s.o-s.d;
        assert(f.l>0);
        h=(s.m/2-lam*s.o)/f-k;
    }
};
void display3(I b,I t,I x){
    show("b",b);show("t",t);show("X",x);
}
// Recover the low endpoint weight from the zero-width equality.
struct Lower{
    I g,f;
    bool eval(I b,I t,I X,Base bas){
        I C=3*b-1,D=1-b,a=2*b-1,L=C*D,lam=target/scale(b);
        I w=1+(t-sq(X))/(L+sq(X)),y=(1-sq(X))*w-1;
        if(y.l<-.32||y.h>.48)return false;
        I k[2],F[2],sum(0),K[2],e[2];
        Avg s[2];
        for(int i=0;i<2;i++){
            int j=i?-1:1;
            K[i]=(a-j*X)*w;k[i]=K[i]-a;
            e[i]=(C-j*X)/(1-C*j*X);
            if(K[i].l<-.15||K[i].h>1.1||mag(e[i])>1)return false;
            s[i].eval(a,K[i],y,e[i]);
            F[i]=s[i].o-s[i].d;
            sum=sum+s[i].m/2-lam*s[i].o;
        }
        f=F[0];if(f.l<=0)return false;
        I line=bas.h-Slope*(k[1]-a*t/L);
        I hi=larger(clip,line);
        g=(sum-(hi+k[1])*F[1])/F[0]-k[0];
        return true;
    }
};
END_LID_SOURCE
cat >direct.cc <<'END_LID_SOURCE'
#include "correction.hpp"

struct Box{I b,z,u,t;bool reverse=false;};
const double small=.016;
const I normalT{0,.1121},extendedT{0,up(.1429)};
void report(Box p){show("b",p.b);show("z",p.z);show("u",p.u);show("coordinate",p.t);}
Box center(Box p){return {p.b.mid(),p.z.mid(),p.u.mid(),p.t.mid(),p.reverse};}
I clamp(I x,I range){return {std::clamp(x.l,range.l,range.h),std::clamp(x.h,range.l,range.h)};}
bool overlap(I a,I b){return a.l<=b.h&&b.l<=a.h;}
struct Geometry{
    J b,z,u,l,x,c,w,C,a,T,m,k[2],v[2],om[2],X[2],sn,cs;
    Geometry(Box p,bool alt,int j=-1):b(p.b,j==0),z(p.z,j==1),u(p.u,j==2){
        if(alt){l=J(p.t,j==3);x=root(1-sq(l));}
        else{x=J(p.t,j==3);l=root(1-sq(x));if(p.reverse)l=0-l;}
        C=3*b-1;a=2*b-1;w=root(1+sq(z));c=root(1-sq(u));m=c*l;
        T=(C*(1-b)+sq(c*x))*sq(z)-sq(u)-2*C*u*w*z*l;
        sn=2*C*z*m;cs=sq(c)*(1+sq(z*x))-sq(C*z);
        for(int i=0;i<2;i++){
            int h=i?-1:1;
            J s=u*l+h*c*x;
            X[i]=(0-z)*s/w;
            k[i]=a*sq(z)+z*w*s;
            v[i]=z*(m-h*u*x);
            I den=(sq(c)-C*X[i]).x;
            if(den.l>0)om[i]=((C-sq(c)*X[i])*v[i]-c*u*w*(1-sq(X[i])))/(sq(c)-C*X[i]);
        }
    }
    I chi()const{
        if(cs.x.l>0)return at(sn.x/cs.x);
        assert(sn.x.l>0);return Pi/2-at(cs.x/sn.x);
    }
    I dchi()const{return (sn.d*cs.x-cs.d*sn.x)/(sq(sn.x)+sq(cs.x));}
    bool good()const{
        return (cs.x.l>0||sn.x.l>0)&&(sq(c)-C*X[0]).x.l>0&&(sq(c)-C*X[1]).x.l>0;
    }
};
// Physical primitives and their partials in a, K and v.
struct Real{
    I M,t,mk,ma,mv,tk,ta,tv;
    template<int n,bool deriv>void eval(I a,I K,I v){
        assert(mag(v)<=1.6&&K.l>=-.2&&K.h<=1.8&&a.l>.25&&a.h<.29);
        I y=sq(v),B=1-sq(a);

        for(auto s:nodes<n>()){
            I r=inv(1+s.s2*y),H=K*r,q=inv(B+sq(2*H-a)),p=s.w*root(q);
            M=M+p;t=t+2*r*H*p;
            if constexpr(deriv){
                mk=mk-2*r*(2*H-a)*p*q;ma=ma+2*H*p*q;
                I g=2*r*p*q;
                tk=tk+r*(1-2*a*H)*g;
                ta=ta+2*sq(H)*g;
            }
        }
        I eps=err(n==6?3e-7:1e-8);
        M=v*(M+eps);t=v*(t+eps);
        if constexpr(deriv){
            I H=K/(1+y);
            tv=2*H/((1+y)*root(B+sq(2*H-a)));
            mv=inv(root(B+sq(2*H-a)));mk=v*(mk+eps);ma=v*(ma+eps);
            tk=v*(tk+eps);ta=v*(ta+eps);
        }
    }
};
// Enclosures from the separate Hessian certificate.
struct Gamma{
    I val,db,dt,dk;
    Gamma(I b,I t,I k,bool local){
        I a=2*b-1,C=3*b-1,L=C*(1-b),r=a/L;
        bool floor=!local&&k.l<=-a.l;
        if(!local)k=larger(k,-a);
        I d=r*t-k;
        I h=I(39)/1000+.25*sq(t)+err(up(.0025)),line=h+Slope*d;
        I lo=I(38)/1000+.25*sq(t)+I(38)/100*d-I(14)/100*sq(d)+err(up(.006));
        I hi=larger(clip,line);
        I sb=err(up(.6))+Slope*t*(2-r*(3*(1-b)-C))/L;
        I st=I(dn(-.02),up(.11))+Slope*r,sk=-Slope;
        if(line.h<clip.l)sb=st=sk=0;
        else if(line.l<=clip.h){sb=hull(sb,0);st=hull(st,0);sk=hull(sk,0);}
        auto either=[&](I x,I y){return d.l>0?x:d.h<0?y:hull(x,y);};
        val=either(lo,hi);
        db=either(I(-1,1),sb);dt=either(I(dn(.24),up(.45)),st);dk=either(I(dn(-.435),up(-.245)),sk);
        if(floor){db=hull(db,db-2*dk);dk=hull(dk,0);}
    }
};
I exactG(I b,I t,I k,const Base& base){
    I a=2*b-1,L=(3*b-1)*(1-b),r=a/L;
    k=larger(k,-a);
    I d=r*t-k;
    I top=larger(clip,base.h+Slope*d);
    if(d.h<=0)return top;
    I B=L+t;
    I X=2*L*d/(B+root(sq(B)+4*(a+k)*L*d));
    Lower low;
    assert(low.eval(b,t,X,base));
    return d.l<0?hull(top,low.g):low.g;
}
struct Search{
    bool local,alt,verbose=false;
    long checks=0;
    bool verify(Box p,int &j){
        I b=p.b,z=p.z,u=p.u,y=p.t;
        double rad[]={b.rad(),z.rad(),u.rad(),y.rad()};
        double score[]={4*rad[0],rad[1],1.6*rad[2],(alt?.48:.65)*rad[3]};
        auto select=[&](){j=std::max_element(score,score+4)-score;};
        select();
        Geometry e(p,alt,2);
        I a=2*b-1;
        I range=local?extendedT:normalT;
        double minK=local?dn(-.014):0;
        if(!overlap(e.T.x,range)||(e.k[1].x+a).h<minK||e.k[0].x.l>up(.85))return true;
        if(score[j]>.055||!e.good()||mag(e.v[0].x)>1.6||mag(e.v[1].x)>1.6)return false;
        if((e.k[1].x+a).l<-.19||(e.k[0].x+a).h>1.8)return false;
        checks++;
        I t=local?cut(e.T.x,range):clamp(e.T.x,range);
        I lam=target/scale(b);
        Real r[2];I f[2],g[2];
        Gamma gp[]={Gamma(b,t,e.k[0].x,local),Gamma(b,t,e.k[1].x,local)};
        for(int i=0;i<2;i++){
            r[i].eval<6,true>(a,e.k[i].x+a,e.v[i].x);
            f[i]=at(e.om[i].x)-r[i].t;
            g[i]=gp[i].val;
        }

        auto derivative=[&](const Geometry &h,int j){
            I dT=h.T.d;
            if(!local&&(h.T.x.l<range.l||h.T.x.h>range.h))dT=hull(dT,0);
            I grad=-lam*h.dchi();
            if(j==0)grad=grad+2*lam*e.chi()/b;
            for(int i=0;i<2;i++){
                I dk=h.k[i].d;
                I df=h.om[i].d/(1+sq(h.om[i].x))-r[i].tv*h.v[i].d-r[i].tk*(dk+h.a.d)-r[i].ta*h.a.d;
                I dG=gp[i].db*h.b.d+gp[i].dt*dT+gp[i].dk*dk;
                I dm=r[i].mv*h.v[i].d+r[i].mk*(dk+h.a.d)+r[i].ma*h.a.d;
                grad=grad+dm/2-f[i]*(dk+dG)-(e.k[i].x+g[i])*df;
                if(verbose&&j==2){show("f",f[i]);show("g",g[i]);show("dk",dk);show("df",df);show("dG",dG);}
            }
            return grad;
        };
        if(local){
            I w=derivative(e,2);
            if(verbose)show("du",w);
            return w.l>0;
        }
        auto m=center(p);Geometry c(m,alt);
        I tc=clamp(c.T.x,range);
        Base base;base.eval(m.b,tc);
        I w=-target/scale(m.b)*c.chi();
        for(int i=0;i<2;i++){
            I k=c.k[i].x;
            I g0=exactG(m.b,tc,k,base);
            Real h;h.eval<7,false>(c.a.x,c.a.x+k,c.v[i].x);
            w=w+h.M/2-(k+g0)*(at(c.om[i].x)-h.t);
        }
        if(verbose){show("T-1",t);show("k1",e.k[0].x);show("k2",e.k[1].x);show("val",w);}
        for(int i=0;i<4;i++){
            I grad=i==2?derivative(e,i):derivative(Geometry(p,alt,i),i);
            double del=up(mag(grad)*rad[i]);
            w=w+err(del);score[i]=del+.0005*score[i];
            if(verbose)show("gradient",grad);
        }
        if(verbose)show("test",w);
        if(w.l>0)return true;
        select();return false;
    }
};
#ifndef SINGLETON_TEST
int main(int argc,char**argv){
    int start=argc>1?atoi(argv[1]):0,end=argc>1?start:5;
    assert(0<=start&&end<6);
    for(int mode=start;mode<=end;mode++){
        auto then=std::chrono::steady_clock::now();
        bool local=mode<3,alt=mode%3==1,rev=mode%3==2;
        Search s{local,alt};
        Box dom{bRange,I(0,local?up(.68):rev?up(.60):up(1.55)),local?I(0,small):I(small,.50),alt?I(-up(.60),up(.60)):I(0,.80),rev};
        std::vector<Box> pending{dom};
        for(int n=0;n<5000000;n++){
            double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-then).count();
            if(pending.empty()){printf("mode %d certified %d nodes %ld tests %.2fs\n",mode,n,s.checks,sec);fflush(stdout);break;}
            Box p=pending.back();pending.pop_back();
            if(n%200000==199999){printf("mode %d %d %.2fs z%.7f u%.7f t%.7f\n",mode,n,sec,p.z.mid(),p.u.mid(),p.t.mid());fflush(stdout);}
            int j=0;
            if(s.verify(p,j))continue;
            I *q[]={&p.b,&p.z,&p.u,&p.t};I a=*q[j];double m=a.mid();
            if(a.rad()<1e-7){report(p);s.verbose=true;s.verify(p,j);return 1;}
            *q[j]=I(a.l,m);pending.push_back(p);*q[j]=I(m,a.h);pending.push_back(p);
        }
        assert(pending.empty());
    }
}
#endif
END_LID_SOURCE
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG direct.cc -o direct
./direct
