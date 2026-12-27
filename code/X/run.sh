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
cat >domain.cc <<'END_LID_SOURCE'
#include "interval.hpp"
// Scalar boxes use t for the area parameter y in Lemma 2.
I ub(I a){assert(a.h>=0);return I(a.h);}
I lb(I a){assert(a.l>0);return I(a.l);}
double top=0;
struct Param{I b,t;};
int test(Param box){
    auto [b,t]=box;
    I s=I(9)*b/2,m=3*b,j=s-1+2*t,C=3*b-1,D=1-b;
    I J0=I(165257)/1000,W=J0/(2*sq(s)*s);
    I d=s/3-1+2*t;
    I var=(s/3-1)*(s-1)+sq(4*s/3-2)/32-sq(32*t-(4*s/3-2))/32;
    I iso=J0*j/(3*sq(s))-4*Pi*(1+t);
    if(var.h<0||iso.h<0||d.h<0)return 1;
    if(b.l<=wrap(.630).h||b.h>=wrap(.639).l)return 0;
    I Z=root(ub(W*iso/(2*Pi))),p=I(18)/100;
    I angle=J0*j/(12*sq(s)*(1+t))-Pi;
    I mass=((1+sq(p))*j-m-12*p*t)*W;
    if(angle.h>=wrap(.0166).l||mass.h>=wrap(.036).l)return 0;
    if(angle.h>=dn(.0085)&&mass.h>=dn(.021))return 0;
    I J=ub(W*j),Y=ub(W*d),S=ub(W*var/j),B=ub(12*t*W);
    I c=6*t/j,R=lb(2*(1+t)/root(j*m)),H=ub(W*root(j*m)/(2*Pi));
    if(J.h>=8||Z.h>=.25||R.l<=1||c.h>=1./3)return 0;
    I rc=inv(root(1-sq(c)));
    I G=40,N=11000,I0,X,P,e0,b1,er,q;
    for(int it=0;it<10;it++){
        I L4=c*root(Y)+root(S),L3=c*Y+L4*root(S);
        q=root(1+sq(G));I f=q/(1+q);
        I0=ub((sq(G)*N+(1+sq(G))*L3)/(3+sq(G)));
        X=ub(((Y+sq(f*L4))/2+Z*root(I0))/R);
        N=ub((1+q)*X);I V1=N+B;
        P=2*Pi*(1-C*R)+X;
        if(P.h<0)return 2;
        P=ub(P);
        I e=f*sq(rc)*(S+2*c*root(Y*S));
        e0=ub(e+Z*root(V1));
        I b0=(rc*P+e0)/((R+D)*root(2*Pi));
        b1=ub((e+Z*root(V1+N))/(R*root(Pi)));
        G=ub(b0/root(2*Pi)+b1/root(Pi)+root(3*(B+sq(b0))/(4*Pi)));
        er=ub(f*sq(rc)*(root(Y)+c*root(J))*root(S));
    }
    I X1=(er+Z*root(I0+(q-1)*X+2*Pi*sq(rc-1)))/R;
    I Hh=4*C*sq(Z)/3+sq(P+X1)/(Pi*C);
    I H0=sq(e0)/(2*Pi*(2*R+D));
    I H1=D*sq(b1)+2*P*b1/root(Pi);
    I H2=(H/9+I(29)/100*Z)*Y/D;
    I T=C*(W*(s-2+2*C*t)+Hh+H0+H1+H2)/Pi;
    if(T.h>=wrap(1.112).l)return 0;
    top=max(top,T.h);
    return 3;
}
I lower(int k,int extent){
    I a=I(278)/1000,K=a+I(k)/1000,step=I(extent)/50000;
    I sum=0;
    for(int j=0;j<500;j++){
        I v=hull(j*step,(j+1)*step),H=K/(1+sq(v));
        I X=2*(a-H)/(1+root(1-sq(a)+sq(2*H-a)));
        I Y=X+I(18)/100;
        if(Y.h<0)sum=sum+step*sq(Y)/(1-2*a*X+sq(X));
    }
    return sum;
}
#ifndef SINGLETON_TEST
int main(){
    std::vector<Param> stack{{I(.5,(I(2)/3).h),I(0,.125)}};
    int count[4]={};
    for(int n=0;n<3000000&&!stack.empty();n++){
        Param p=stack.back();stack.pop_back();
        int result=test(p);
        count[result]++;
        if(result)continue;
        I *a=p.b.rad()*4>p.t.rad()?&p.b:&p.t;
        if(a->rad()<1e-10){show("b",p.b);show("t",p.t);return 1;}
        I x=*a;double m=x.mid();*a=I(x.l,m);stack.push_back(p);*a=I(m,x.h);stack.push_back(p);
    }
    assert(stack.empty());
    printf("splits %d discarded %d negative P %d certified %d upper %.12f\n",count[0],count[1],count[2],count[3],top);
    I first=2*lower(840,25), second=2*lower(840,18);
    printf("lower checks %.12f %.12f\n",first.l,second.l);
    assert(first.l>up(.036)&&second.l>up(.021));
}
#endif
END_LID_SOURCE
cat >hess.cc <<'END_LID_SOURCE'
#include "correction.hpp"
// Variables in order b, T-1, X. Only the lower Hessian triangle is used.
struct H{
    I x,d[3],h[3][3];
    H(double v=0):x(v){}
    explicit H(I v,int i=-1):x(v){if(i>=0)d[i]=1;}
};
H operator+(const H&a,const H&b){
    H c(a.x+b.x);
    for(int i=0;i<3;i++){
        c.d[i]=a.d[i]+b.d[i];
        for(int j=0;j<=i;j++)c.h[i][j]=a.h[i][j]+b.h[i][j];
    }
    return c;
}
H operator-(const H&a,const H&b){
    H c(a.x-b.x);
    for(int i=0;i<3;i++){
        c.d[i]=a.d[i]-b.d[i];
        for(int j=0;j<=i;j++)c.h[i][j]=a.h[i][j]-b.h[i][j];
    }
    return c;
}
H operator*(const H&a,const H&b){
    H c(a.x*b.x);
    for(int i=0;i<3;i++){
        c.d[i]=a.d[i]*b.x+a.x*b.d[i];
        for(int j=0;j<=i;j++)c.h[i][j]=a.h[i][j]*b.x+a.x*b.h[i][j]+a.d[i]*b.d[j]+b.d[i]*a.d[j];
    }
    return c;
}
H operator*(I a,const H&b){
    H c(a*b.x);
    for(int i=0;i<3;i++){
        c.d[i]=a*b.d[i];for(int j=0;j<=i;j++)c.h[i][j]=a*b.h[i][j];
    }
    return c;
}
H operator*(double a,const H&b){return I(a)*b;}
H unary(const H&a,I y,I p,I q){
    H c(y);
    for(int i=0;i<3;i++){
        c.d[i]=a.d[i]*p;
        for(int j=0;j<=i;j++)c.h[i][j]=a.h[i][j]*p+a.d[i]*a.d[j]*q;
    }
    return c;
}
H inv(const H&a){
    I v=inv(a.x);return unary(a,v,-sq(v),2*sq(v)*v);
}
H rsq(const H&a){
    I v=inv(a.x),p=root(v);return unary(a,p,-.5*p*v,.75*p*sq(v));
}
H sq(const H&a){return unary(a,sq(a.x),2*a.x,2);}
H operator/(const H&a,const H&b){return a*inv(b);}
void inflate(H &a){
    a.x=a.x+err(1e-11);
    for(int i=0;i<3;i++){
        a.d[i]=a.d[i]+err(1e-8);
        for(int j=0;j<=i;j++)a.h[i][j]=a.h[i][j]+err(1e-5);
    }
}
struct Pt{
    H k,f,P;
    bool eval(H a,H C,H L,H t,H X,H lam){
        H w=1+(t-sq(X))/(L+sq(X)),y=(1-sq(X))*w-1,K=(a-X)*w;
        H e=(C-X)/(1-C*X);
        if(y.x.l<-.32||y.x.h>.48||mag(e.x)>1||K.x.l<-.15||K.x.h>1.1)return false;
        k=K-a;
        H M,O,D,B=1-sq(a),E=y*sq(e);
        for(auto n:nodes<5>()){
            H r=inv(1+n.s2*y),h=K*r,q=n.w*rsq(B+sq(2*h-a));
            M=M+q;D=D+2*h*r*q;
            O=O+n.w*(e/(1+n.s2*E));
        }
        inflate(M);inflate(O);inflate(D);
        f=O-D;P=.5*M-lam*O-k*f;
        return true;
    }
};
struct Calc{
    H h,g[2],d,line,k;
    bool eval(I B,I T,I xx){
        H b(B,0),t(T,1),X(xx,2),C=3*b-1,a=2*b-1,L=C*(1-b),lam=H(target/(243*Pi))/sq(b);
        Pt c,p,q;
        if(!c.eval(a,C,L,t,0,lam)||c.f.x.l<=0||!p.eval(a,C,L,t,X,lam)||!q.eval(a,C,L,t,0-X,lam)||p.f.x.l<=0)return false;
        h=c.P/c.f;
        line=h-Slope*(q.k-c.k);
        k=p.k;
        g[0]=(p.P+q.P-line*q.f)/p.f;
        g[1]=(p.P+q.P-clip*q.f)/p.f;
        d=c.k-k;
        return true;
    }
};
struct Box{I b,t,x;};
// Intersect the natural ranges with centered gradient and value ranges.
void center(H &s,const H &m,Box p){
    I r[]={err(p.b.rad()),err(p.t.rad()),err(p.x.rad())};
    for(int i=0;i<3;i++){
        I l=m.d[i];
        for(int j=0;j<3;j++)l=l+r[j]*s.h[max(i,j)][min(i,j)];
        s.d[i]=cut(s.d[i],l);
    }
    I z=m.x;
    for(int i=0;i<3;i++)z=z+r[i]*s.d[i];
    s.x=cut(s.x,z);
}
struct Report{I h,ht,gk,gt,ge;int n=0;
    void add(I &a,I v){a=n?hull(a,v):v;}
    void print(){show("h",h);show("ht",ht);show("gk",gk);show("gt",gt);show("err",ge);}
};
bool verify(Box p,Report &out,bool final){
    auto [b,t,x]=p;
    Calc a,m;
    if(!a.eval(b,t,x))return false;
    assert(m.eval(b.mid(),t.mid(),x.mid()));
    center(a.k,m.k,p);center(a.h,m.h,p);center(a.line,m.line,p);center(a.d,m.d,p);
    if(mag(a.h.d[0])>=dn(.6)||mag(a.h.x-I(39)/1000-.25*sq(t))>=dn(.0025)||a.k.d[2].h>=0||a.h.x.l<=up(.037)||a.h.x.h>=dn(.047)||a.h.d[1].l<=up(-.02)||a.h.d[1].h>=dn(.11))return false;
    for(int i=0;i<2;i++){
        if(i?(a.line.x.l>clip.h):(a.line.x.h<clip.l))continue;
        H &g=a.g[i];center(g,m.g[i],p);
        I gk=g.d[2]/a.k.d[2],gt=g.d[1]-gk*a.k.d[1];
        auto residual=[](Calc &a,int i,H t){
            return a.g[i]-(H(38)+250*sq(t)+380*a.d-140*sq(a.d))/1000;
        };
        H diff=residual(a,i,H(t,1));center(diff,residual(m,i,H(I(t.mid()),1)),p);
        if(final){show("gk",gk);show("gt",gt);show("ge",diff.x);}
        if(mag(g.d[0]-gk*a.k.d[0])>=1||gk.l<=up(-.435)||gk.h>=dn(-.245)||gt.l<=up(.24)||gt.h>=dn(.45)||mag(diff.x)>=dn(.006))return false;
        out.add(out.h,a.h.x);out.add(out.ht,a.h.d[1]);out.add(out.gk,gk);out.add(out.gt,gt);out.add(out.ge,diff.x);out.n++;
    }
    return true;
}
#ifndef SINGLETON_TEST
int main(){
    auto start=std::chrono::steady_clock::now();
    std::vector<Box> pending{{bRange,{0,.143},{0,up(.298)}}};
    Report rep;
    for(int j=0;j<1000000;j++){
        if(pending.empty()){
            printf("certified %d nodes %d smooth tests\n",j,rep.n);rep.print();return 0;
        }
        Box a=pending.back();pending.pop_back();
        auto [b,t,x]=a;
        double weights[]={b.rad()*4,t.rad(),x.rad()};
        int m=std::max_element(weights,weights+3)-weights;
        if(weights[m]<.012&&verify(a,rep,weights[m]<2e-6))continue;
        if(j%10000==9999){
            printf("%d %.2fs %.6f %.6f %.6f\n",j,std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(),b.mid(),t.mid(),x.mid());fflush(stdout);
        }
        if(weights[m]<2e-6){display3(b,t,x);return 1;}
        I *r[]={&a.b,&a.t,&a.x};I old=*r[m];double mid=old.mid();
        *r[m]=I(old.l,mid);pending.push_back(a);*r[m]=I(mid,old.h);pending.push_back(a);
    }
    return 2;
}
#endif
END_LID_SOURCE
cat >faces.cc <<'END_LID_SOURCE'
// Closed face controls with independent midpoint integration and vector angles.
#define SINGLETON_TEST
#include "direct.cc"
#include "domain.cc"
#define Box HBox
#include "hess.cc"
#undef Box
bool zero(I v){return v.l<=0&&v.h>=0;}
struct Other{
    I m,t,o;
    Other(I a,I K,I y,I e){
        constexpr int N=8192;
        for(int j=0;j<N;j++){
            I r=(2*j+1)/(2.*N);
            I v=1+y*sq(r),h=K/v,q=root(1-4*a*h+4*sq(h));
            m=m+1/q;t=t+2*h/(v*q);o=o+e/(1+sq(e*r)*y);
        }
        // Uniform bound 20 on the radius .10 disk about each point of [0,1].
        I error=err(3e-6);
        t=t/N+error;m=m/N+error;o=o/N+error;
    }
};
I independentGamma(I b,I t,I k){
    I C=3*b-1,L=C*(1-b),a=2*b-1,lam=target/scale(b);
    I kc=a*t/L;
    Other start(a,a+kc,t/L,C);
    I h=(start.m/2-lam*start.o)/(start.o-start.t)-kc;
    I top=larger(clip,h+Slope*(kc-k));
    if(k.l>=kc.h)return top;
    // Solve first for the squared distance w-1, using the larger root.
    I B=L-2*a*k-t;
    I z2=(root(sq(B)-4*sq(b)*(sq(k)-t))-B)/(2*sq(b));
    I X=(a*z2-k)/(1+z2),high=2*a*z2-k,y=z2-sq(X)*(1+z2);
    I gh=larger(clip,h+Slope*(kc-high));
    Other lo(a,a+k,y,(C-X)/(1-C*X)),hi(a,a+high,y,(C+X)/(1+C*X));
    I ans=((lo.m+hi.m)/2-lam*(lo.o+hi.o)-(high+gh)*(hi.o-hi.t))/(lo.o-lo.t)-k;
    return k.h>=kc.l?hull(ans,top):ans;
}
struct Vec{I x,y;};
I dot(Vec a,Vec b){return a.x*b.x+a.y*b.y;}
I det(Vec a,Vec b){return a.x*b.y-a.y*b.x;}
int directCount=0,zeroCount=0,testCount=0;
void face(Box p,bool alt,bool wide){
    Geometry r(p,alt,2);int j;
    Search test{!wide,alt};
    if(!test.verify(p,j)||test.checks!=1){report(p);show("T-1",r.T.x);show("k2",r.k[1].x);std::exit(1);}
    testCount++;
    I b=p.b,a=2*b-1,C=3*b-1,z=p.z,u=p.u,l=r.l.x,x=r.x.x;
    I t=clamp(r.T.x,normalT);
    if(!wide&&u.h>0)return;
    Base base;base.eval(b,t);
    I W=root(1+sq(z)),c=root(1-sq(u)),m=c*l;
    Vec n[2];I val(0),angles(0);
    for(int i=0;i<2;i++){
        int h=i?-1:1;
        n[i]={(-c*x-h*u*l)/W,-m+h*u*x};
        Vec q={-W*c*x-h*C*z,-m};
        assert(dot(q,n[i]).l>0);
        I om=h*at(det(q,n[i])/dot(q,n[i]));
        assert(overlap(om,at(r.om[i].x)));
        angles=angles+om;
        I k=r.k[i].x,v=r.v[i].x;
        Other prim(a,a+k,sq(v),0);
        Real ordinary;ordinary.eval<7,false>(a,a+k,v);
        assert(overlap(ordinary.t,v*prim.t)&&overlap(ordinary.M,v*prim.m));
        I g=independentGamma(b,t,k);
        assert(overlap(g,exactG(b,t,k,base)));
        val=val+v*prim.m/2-(k+g)*(om-v*prim.t);
    }
    assert(dot(n[0],n[1]).l>0);
    I gap=at(det(n[0],n[1])/dot(n[0],n[1]));
    assert(overlap(angles+gap,r.chi()));
    val=val-target/scale(b)*(angles+gap);
    if(wide){assert(val.l>0);directCount++;}
    else{assert(zero(val)&&mag(val)<.001);zeroCount++;}
}
int main(){
    int gradientCount=0,scalarCount=0;
    for(double b:{.630,.6345,.639}){
        I a=2*I(b)-1,C=3*I(b)-1,L=C*(1-I(b));
        for(double t:{0.,.055,.112,.1429}){
            Base bas;bas.eval(b,t);
            for(I x:{I(0),I(.14),a,I(.298),t==0?I(0):root(I(t)/(1+L+t))}){
                HBox q{b,t,x};Report r;
                assert(verify(q,r,false));
                Lower low;assert(low.eval(b,t,x,bas));
                Calc c;assert(c.eval(b,t,x));
                assert(overlap(bas.h,c.h.x));
                assert(overlap(low.g,c.g[0].x)||overlap(low.g,c.g[1].x));
                gradientCount++;
            }
            I kink=a*I(t)/L+(bas.h-clip)/Slope;
            assert(overlap(exactG(b,t,kink,bas),clip));
        }
        for(double z:{0.,.20}){
            for(bool rev:{false,true}){
                face({b,z,0.,0.,rev},false,false);
                face({b,z,0.,.80,rev},false,false);
            }
            for(double l:{-.60,0.,.60})face({b,z,0.,l},true,false);
        }
        for(double u:{small,.08}){
            for(bool rev:{false,true}){
                face({b,rev?.20:.54,u,0.,rev},false,true);
                face({b,.2,u,.80,rev},false,true);
            }
            for(double l:{-.60,-u,0.,u,.60})face({b,.2,u,l},true,true);
        }
        for(double l:{-small,0.,small})face({b,.2,small,l},true,false);
        // k1=k2=0 and K2=0 respectively.
        I z=.2,u=a*z/root(1+sq(z));
        face({b,z,u,0.,true},false,true);
        u=.16;
        face({b,a/root(1-sq(u)-sq(a)),u,0.},true,true);
        // t=0 at the symmetric ordinary step.
        z=.83;
        I v=C*z*root(1+sq(z));
        face({b,z,root(sq(v)+L*sq(z))-v,0.},false,true);
        for(double y:{0.,.067,.073,.08,.125}){
            int k=test({b,y});
            assert(k==1||k==3);scalarCount++;
        }
    }
    printf("face tests %d, midpoint positive %d zero %d, coefficient boxes %d scalar boxes %d\n",
           testCount,directCount,zeroCount,gradientCount,scalarCount);
}
END_LID_SOURCE
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG faces.cc -o faces
./faces
