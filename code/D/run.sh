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
cat >regular.hpp <<'END_LID_SOURCE'
#include "interval.hpp"
template<class R>struct Sym {R f,G,F,M,S,z,k,T;};
template<bool all=true,class R>
Sym<R> sym(R b,R t,R u,int n=32){
    R a=2*b-1,C=3*b-1,c=root(1-sq(u)),z=t*c/C,w=root(1+sq(z)),v=z*c;
    R k=a*sq(z)+z*w*u, K=k+a;
    R B=at(t),d=at(u/(c*w));
    auto [tau,A,M]=integrate<all>(a,K,v,n);
    R f=B-d-tau;
    R G=M;
    R T=sq(c)+sq(C*z)-2*C*k;
    R F=2*M-3*b*z*c/C-4*b*A;
    R S=243*Pi*sq(b)*G/(2*B);
    return {f,G,F,M,S,z,k,T};
}
END_LID_SOURCE
cat >gauss <<'END_LID_SOURCE'
"""Bracket nodes of P12 on [-1,1] by exact rational bisection."""
from fractions import Fraction as Q
def p(x):
    a,b=1,x
    for n in range(2,13):
        a,b=b,((2*n-1)*x*b-(n-1)*a)/n
    return b
if __name__=='__main__':
    den=10**30
    N=100
    pos=[]
    for i in range(N):
        lo,hi=i*den//N,(i+1)*den//N
        if p(Q(lo,den))*p(Q(hi,den)) >= 0:continue
        for step in range(120):
            if lo+1==hi:break
            mid=(lo+hi)//2
            if p(Q(lo,den))*p(Q(mid,den))<0:hi=mid
            else:lo=mid
        assert hi==lo+1 and p(Q(lo,den))*p(Q(hi,den))<0
        pos.append(lo)
    assert len(pos)==6
    print(pos)
    # Markov bound |P11 prime|<=121 on [-1,1]
    for i in pos:
        x=Q(i,den);y=Q(i+1,den)
        a,b=1,x
        for n in range(2,12):
            a,b=b,((2*n-1)*x*b-(n-1)*a)/n
        r=Q(121,den)
        low=(1-y*y)/(72*(abs(b)+r)**2)
        high=(1-x*x)/(72*(abs(b)-r)**2)
        assert abs(b)>r and high-low<Q(1,10**21)
        for L,H in [(x,y),(low,high)]:
            f=float(L)
            from math import nextafter,inf
            assert Q(nextafter(f,-inf))<L<=H<Q(nextafter(f,inf))
            print(f.hex(),end=' ')
        print()
END_LID_SOURCE
cat >scalar_checks <<'END_LID_SOURCE'
"""Rational checks for the preliminary multiplier bounds and pi."""
from fractions import Fraction as Q
def atan(x):
    y=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(22))
    return y,y+x**45/45
p,q=atan(Q(1,5))
u,v=atan(Q(1,239))
pi=float.fromhex('0x1.921fb54442d18p+1')
from math import nextafter,inf
P=Q(31415926,10**7)
assert P<Q(nextafter(pi,-inf))<16*p-4*v<16*q-4*u<Q(nextafter(pi,inf))
def G(s,t):
    return (s/3-1-2*t)*(s-1-2*t)-36*t*t
def Gmax(s):
    return G(s,-(4*s/3-2)/32)
def I(s,t):
    return s-1-2*t-12*P*s*s*(1-t)/Q('165.257')
q=Q(9,2)
for b in (Q('.5'),Q('.63')):
    print('Gmax',float(Gmax(q*b)))
    assert Gmax(q*b)<0
s=q*Q('.639')
for i in range(1600):
    x=s+i*(3-s)/1600
    y=s+(i+1)*(3-s)/1600
    # I is decreasing in s. Test the affine bound at both ends.
    if I(x,0)<0 and I(x,-Q(1,8))<0:continue
    assert 2-12*P*x*x/Q("165.257")>0
    t=I(x,0)/(2-12*P*x*x/Q('165.257'))
    # G increases with s, and in t to left of parabola.
    assert t<=-(4*y/3-2)/32 and G(y,t)<0
print('upper endpoint excluded')
END_LID_SOURCE
cat >geometry_checks <<'END_LID_SOURCE'
"""Rational checks for the short scalar estimates used in the proofs."""
from fractions import Fraction as Q
from math import factorial, isqrt

def root(x):
    scale = 10**20
    return Q(isqrt(int(x*scale**2)), scale)

def upper(x):
    return root(x) + Q(1, 10**20)

def taylor(x, offset, count):
    return sum((-1)**j*x**(2*j+offset)/factorial(2*j+offset) for j in range(count))

s = Q('.362')
C, a = Q('.917'), Q('.278')
assert Q('.37')**3/3 > Q('.0166')
assert taylor(Q('.37'), 1, 7) < s
assert taylor(Q('.74'), 0, 8) > Q('.7384')
assert taylor(Q('.74'), 1, 7) < Q('.6744')
assert taylor(Q('.65'), 0, 8) > Q('.796')
assert taylor(Q('.65'), 1, 7) < Q('.606')
assert s/root(1-s*s) < Q('.39')
assert a/root(1-a*a) < Q('.29')
assert Q('.036')/Q('.44')**2 < Q('.186')
assert Q('.036')/(4*Q('.44')) < Q('.021')
assert Q('.26')/s > Q('.71')
assert Q('.71')*Q('.7384')/upper(1+(Q('.71')*Q('.6744'))**2) > Q('.46')
assert 2*Q('.89')*Q('.46') > Q('.39')
assert Q('.32')*Q('.71')**2 > 2*Q('.021')*s*(1+Q('.71')**2)
assert (2*Q('.63')-Q('.16'))*(2-Q('.639'))>Q('1.49')
assert s*s/(Q('.32')-s*s) < Q('.84')**2
assert Q('.29')/Q('.7384') < Q('.4')
assert a*Q('.4')**2+Q('.4')*upper(1+Q('.4')**2) < Q('.478')
assert 2*Q('.26')*Q('1.55')**2 > Q('1.249')
assert Q('.84')-Q('.26')*Q('1.55')**2 < Q('.216')
for z, c2 in [('6.1', '.14'),('2.08', '.55'),('1.55', '.5'),('1.04', '.75'),
              ('.84', '.79'), ('.4', '.8479'),('.81', '.7975')]:
    assert (1-s*s)/(1+s*s*Q(z)**2)>Q(c2)
assert (Q('.84')-Q('.26')*Q('1.04')**2)/(Q('1.04')*root(1+Q('1.04')**2)) < Q('.5')

# Bounds for edges and widths
pi = Q('3.1415926')
s0, s1 = Q('2.835'), Q('2.8755')
Imax = s1-1+Q('.25')
V = Q('3.64')
assert 4*pi/(Imax*2*s1/3)>Q('3.08')
assert Q('165.257')/(2*s0**3)<V
assert 4*pi*Q('3.08')>Q('6.2')**2
assert 2*s1/3*Imax*V**2<Q('7.4')**2
assert Imax*(s1/3-1+Q('.25'))*V**2<Q('2.7')**2
assert Q('.0166')/pi<Q('.073')**2
assert Q('7.4')*Q('1.073')/(2*pi)<Q('1.27')
assert Q('6.2')*Q('.927')/Q('3.142')>Q('1.8')
assert Q('.036')*Q('.74')/Q('1.18')**2<Q('.020')
assert Q('.010')/Q('.14')<Q('.072')
assert 1/Q('.14')+2<10
for c, low in [(Q('.27'),Q('.4')),(Q('.14'),Q('.26'))]:
    # Concave or increasing difference on [low,1].
    assert 1-4*c<=0 or Q('.36')+Q('1.30')*c>0
    for X in [low, Q(1)]:
        assert c*(1-X*X+5*(X-Q('.26'))*X)<(X+Q('.18'))**2
for X, W, u in [('.4','1.128','.409'),('.55','1.24','.44')]:
    X, W, u=Q(X),Q(W),Q(u)
    assert (1+Q('.258')**2)/(1-X**2)<W**2
    assert s*W/root(1+s*s*(W**2-1))<u
W=Q('1.128')
assert a*(W**2-1)+Q('.4')*W**2+2*Q('.409')*W*Q('.258')<Q('.84')
assert (Q('.26')*Q('.55')**2+Q('.55')-Q('.008'))/(1-Q('.55')**2)>Q('.84')
assert Q('.29')*Q('.55')/(2*(1-Q('.55')**2))<Q('.115')
assert (Q('1.16')+Q('.115')/Q('.89'))/Q('.26')<Q('5.2')

# Excursion bounds
for m,k in [('.55','.706'),('.63','.84')]:
    assert Q('.26')*Q(m)**2+Q(m)*root(1+Q(m)**2)>Q(k)
assert (Q('.7384')*root(Q('.55')**2-Q('.29')**2)-Q('.6744')*Q('.29'))/upper(1+Q('.55')**2)>Q('.13')
assert 1+Q('.32')*Q('1.18')**2>Q('1.44')
assert Q('.39')*C*Q('2.08')<1-C*a
h=Q('.65')
assert Q('6.2')/(2*Q('3.142'))*(4*h/3-upper(2*Q('.0166')*8/(3*h)))>Q('.488')
y=Q('.81')*Q('.796')-Q('.606')*Q('.244')
assert Q('.488')*root(1+y*y)*(y/upper(1+y*y)-Q('.18'))**2>Q('.037')
assert Q('.81')/root(1+Q('.81')**2)<Q('.63')
assert (Q('.7384')-Q('.81')*Q('.29'))/Q('1.66')>Q('.30')
assert 1+Q('1.34')*Q('.81')**2+(2*C*Q('.81')*Q('1.29')-1)*Q('.45')**2+Q('.021')*(Q('1.92')*Q('.81')+Q('.45')*Q('1.29'))+Q('.011')**2<Q('2.12')
print('Geometric scalar inequalities verified.')

END_LID_SOURCE
cat >bounds.cc <<'END_LID_SOURCE'
#include "interval.hpp"
int main(){
    // Precondition: .63<b<.639, with cap 165.257.
    I bound=I(165257)/1000, x=I(18)/100;
    for(int j=0;j<9000;j++){
        I b=I(630000+j,630001+j)/1000000,s=4.5*b;
        I f=4*s/3-2,R=sq(f)+32*(s/3-1)*(s-1);
        if(R.h<0)continue;
        double h=root(I(0,R.h)).h;
        I t=(-f+err(h))/32;
        I Q=12*Pi*sq(s)/bound;
        double top=((s-1-Q)/(2-Q)).h;
        if(top<t.l)continue;
        t.h=min(t.h,top);
        I m=bound*(s-1-2*I(t.l))/(12*sq(s)*(1-I(t.l)));
        assert(m.h<(Pi+I(166)/10000).l);
        I V=bound/(2*s*sq(s))*(s/3-1+sq(x)*(s-1)+(12*x-2*(1+sq(x)))*t.h);
        assert(V.h<.036);
    }
    // lower estimates for the contribution per half arc
    auto cost=[](I k,I end){
        I a=I(260,278)/1000;
        I S;
        for(int j=0;j<500;j++){
            I v=end*I(j,j+1)/500;
            // at a=.278, k at its lower bound
            I A=I(278)/1000,H=(A+k)/(1+sq(v));
            I X=2*(A-H)/(1+root(1-sq(A)+sq(2*H-A)));
            double h=(-X-I(18)/100).l;
            if(h<0)continue;
            I y=-X;
            S=S+sq(y-I(18)/100)/(1+2*A*y+sq(y));
        }
        return S*end/500;
    };
    I T=cost(I(84)/100,I(25)/100);
    show("k>.84, one side",T);assert(2*T.l>.036);
    I U=cost(I(84)/100,I(70)/100);show("k>.84, long side",U);assert(U.l>.036);
    I Q1=cost(I(706)/1000,I(85)/100)+cost(I(706)/1000,I(13)/100);show("large smooth extremum",Q1);assert(Q1.l>.036);
    I large=cost(I(77)/100,I(1)); show("large single side",large);assert(large.l>.036);
    for(int j=624;j<=850;j++){
        I L=cost(I(j)/1000,I(73)/100)+cost(I(1249-j-1)/1000,I(73)/100);
        assert(L.l>.036);
    }
    std::puts("bounds verified");
}
END_LID_SOURCE
cat >certify.cc <<'END_LID_SOURCE'
#include "regular.hpp"
I box(double l,double h){return I(dn(l),up(h));}
I side(int m){return m==2?I(1):m==3?1/root(I(3)):root(I(2))-1;}
I bracket(I b,I t,double l=0,double h=.2,int n=32){
    assert(sym<false>(b,t,I(l),n).f.l>0&&sym<false>(b,t,I(h),n).f.h<0);
    double L=l,H=h;
    for(int j=0;j<48;j++){
        double c=(L+H)/2;
        I f=sym<false>(b,t,I(c),n).f;
        if(f.l>0)L=c;
        else H=c;
    }
    l=L;L=l;H=h;
    for(int j=0;j<48;j++){
        double c=(L+H)/2;
        I f=sym<false>(b,t,I(c),n).f;
        if(f.h<0)H=c;
        else L=c;
    }
    return {l,H};
}
void low(int m,double left,double right){
    I t=side(m);
    int steps=20;
    for(int j=0;j<steps;j++){
        I b=wrap(left)+(wrap(right)-wrap(left))*I(j,j+1)/steps;
        for(int i=0;i<81;i++){
            I u=I(i,i+1)/100;
            auto f=sym<false>(J(b),J(t),J(u,1),12).f;
            if (f.d.h>=0 && f.x.h>=0 && f.x.l<=0){
                show("b",b);show("u",u);show("fu",f.d);std::abort();
            }
        }
        I u=bracket(b,t,0,.2,14);
        auto p=sym(J(b,1),J(t),J(u),14),q=sym(J(b),J(t),J(u,1),14);
        assert(q.f.d.h<0);
        I deriv=p.F.d-p.f.d*q.F.d/q.f.d;
        assert(deriv.l>0);
    }
    I l=wrap(m==2?.647007636795:.633461353142);
    I h=wrap(m==2?.647007636797:.633461353144);
    I y=bracket(l,t),z=bracket(h,t);
    auto L=sym(l,t,y),H=sym(h,t,z);
    show("F(left)",L.F);show("F(right)",H.F);assert(L.F.h<0&&H.F.l>0);
    I b=hull(l,h),u=bracket(b,t);
    auto A=sym(b,t,u);
    show("b",b);show("u",u);show("k",A.k);show("z",A.z);show("T",A.T);show("ratio",A.S);
    if(m==3){
        assert(A.S.l>165.2564613401&&A.S.h<165.2564613599);
        assert(A.T.l>.953735563891&&A.T.h<.953735563939);
        assert(u.l>.121577971591&&u.h<.121577971619);
        assert(A.z.l>.63646997303&&A.z.h<.63646997305);
    }
    else assert(A.S.l>167.6498200&&A.S.h<167.6498203);
}
I atc(I x){
    assert(x.l>=-1e-10);
    I L=at(I(x.h))/x.h;
    I H=x.l<1e-7?I(1):at(I(x.l))/x.l;
    return {L.l,H.h};
}
bool excluded(I b,I t,I p){
    I a=2*b-1,C=3*b-1,u=t*p,c=root(1-sq(u)),z=t*c/C,w=root(1+sq(z)),V=sq(c)/C;
    I K=a*sq(w)+z*w*u;
    I h=p/(c*w);
    if(h.l>1)return true;
    auto [tau,A,M]=integrate(a,K,t*V,12,true);
    I f=atc(t)-h*atc(t*h)-V*tau;
    if(f.l>0||f.h<0)return true;
    I F=2*M-3*b/C-4*b*A;
    return F.h<0;
}
void large(){
    struct Box{I b,t,p;};
    std::vector<Box> L{{box(.63,.639),I(0,side(4).h),I(0,1.125)}};
    for(int i=0;i<1000000;i++){
        if(L.empty()){std::printf("n>=4 covered by %d boxes\n",i);return;}
        auto [b,t,p]=L.back(); L.pop_back();
        if(excluded(b,t,p))continue;
        double d=max({10*b.rad(),t.rad(),p.rad()});assert(d>1e-9);
        if(d==p.rad()){L.push_back({b,t,{p.l,p.mid()}});L.push_back({b,t,{p.mid(),p.h}});}
        else if(d==t.rad()){L.push_back({b,{t.l,t.mid()},p});L.push_back({b,{t.mid(),t.h},p});}
        else{L.push_back({{b.l,b.mid()},t,p});L.push_back({{b.mid(),b.h},t,p});}
    }
    std::abort();
}
int main(){
    low(3,.63,.639);low(2,.63,.649);
    large();
}
END_LID_SOURCE
python3 -IB gauss
python3 -IB scalar_checks
python3 -IB geometry_checks
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG bounds.cc -o bounds
./bounds
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG certify.cc -o certify
./certify
