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
cat >arith <<'END_LID_SOURCE'
"""Integer competitor check and rational bounds on all quadrature constants."""
from fractions import Fraction as Q
from math import factorial, inf, isqrt, nextafter
from pathlib import Path
import re

assert __debug__


def competitor():
    n = 128
    scale = 4000 * n**4
    pts = []
    for j in range(3):
        for i in range(-n, n):
            x = 1797*n**4 - 555*i*i*n*n + 31*i**4
            y = 1273*i*n**3
            x, y = 2*x, 2*y
            for _ in range(j):
                assert (x-3*y) % 2 == 0
                x, y = (-x-3*y)//2, (x-y)//2
            pts.append((x, y))
    assert len(set(pts)) == 6*n
    unit = 10**15
    sd = se = lateral = 0
    for p, q in zip(pts, pts[1:]+pts[:1]):
        x, y = q[0]-p[0], q[1]-p[1]
        supports = [z*y-t*x for z, t in pts]
        d, e = max(supports), -min(supports)
        assert d == p[0]*y-p[1]*x > 0 and supports.count(d) == 2
        assert e > 0 and supports.count(-e) == 1
        sd += d
        se += e
        arg = 4*(x*x+3*y*y)*scale**2 + 3*(d-e)**2
        lateral += isqrt(arg*unit**2)+1
    r = isqrt(3*unit**2)
    Fhi = Q((r+1)*sd + lateral, unit*scale**2)
    Vlo = Q(r*(2*sd+se), 3*unit*scale**2)
    assert Fhi**3 < Q(165257, 1000)*Vlo**2
    print('polygon', len(pts), 'ratio below', Q(165257, 1000))


def legendre(x):
    u, v = 1, x
    for n in range(2, 13):
        u, v = v, ((2*n-1)*x*v-(n-1)*u)/n
    return v, u


def neighbors(x):
    return Q(nextafter(x, -inf)), Q(nextafter(x, inf))


def constants():
    src = Path(__file__).with_name('interval.hpp').read_text()
    vals = [float.fromhex(x) for x in re.findall(r'0x1\.[0-9a-f]+p[+-]\d+', src)]
    assert len(vals) == 13
    pl, ph = neighbors(vals[0])
    def atan(x, count):
        return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(count))
    assert pl < 16*atan(Q(1, 5), 16)-4*atan(Q(1, 239), 17)
    assert ph > 16*atan(Q(1, 5), 17)-4*atan(Q(1, 239), 16)
    assert 4*Q(1, 5)**29/29 < Q(1e-20)
    prev = 0
    for x, w in zip(vals[1:7], vals[7:]):
        l, h = neighbors(x)
        assert prev < l < h < 1 and legendre(l)[0]*legendre(h)[0] < 0
        prev = h
        for _ in range(64):
            m = (l+h)/2
            if legendre(l)[0]*legendre(m)[0] < 0:
                h = m
            else:
                l = m
        assert legendre(l)[0]*legendre(h)[0] < 0
        r = 121*(h-l)
        p = abs(legendre(l)[1])
        wl, wh = neighbors(w)
        assert p > r and wl < (1-h*h)/(72*(p+r)**2)
        assert (1-l*l)/(72*(p-r)**2) < wh
    g = Q(factorial(12)**4, 25*factorial(24)**2)
    assert g < Q(55, 10**16)
    assert 20*g/Q('0.6')**24 < Q(3e-7)
    assert 20*g/Q('0.7')**24 < Q(1e-8)
    for j, eps in enumerate([1e-11, 1e-8, 1e-5]):
        assert 6*factorial(j)*g/Q('0.0003')**j < Q(eps)
    print('pi, atan, nodes, weights and quadrature multipliers verified')


if __name__ == '__main__':
    competitor()
    constants()


def elementary():
    """Short rational inequalities for the geometric cuts and quadrature."""
    d = Q
    def sin_hi(x):
        return x-x**3/6+x**5/120-x**7/5040+x**9/362880
    def cos_lo(x):
        return 1-x**2/2+x**4/24-x**6/720
    h = d('.362')
    assert h**3/3+2*h**5/15 > d('.0166')
    assert sin_hi(h) < d('.355') and d('.59')**3/24 > d('.0085')
    assert d('.295')**3/3 < d('.0166')
    for angle, co, si, co1, v in [
        ('.724', '.749', '.663', '.34', '.18'),
        ('.59', '.8309', '.5564', '.47', '.25')
    ]:
        x, c, s, c1, v0 = map(d, (angle, co, si, co1, v))
        assert cos_lo(x) > c and sin_hi(x) < s
        z, p = d('.62'), d('.29')/d('.62')
        assert c**2*(1-p*p) > (c1+s*p)**2
        assert (z*c1)**2 > v0*v0*(1+z*z*(1-c1*c1))
    a = d('.278')
    assert a*a < d('.29')**2*(1-a*a)
    assert a*a < (d('.3865')*d('.749'))**2*(1-a*a)
    assert 1/(2-d('.639'))-a > d('.456')
    for z, top in [(d('.3865'), d('.456')), (d('.62'), d('.84'))]:
        assert top > a*z*z and (top-a*z*z)**2 > z*z*(1+z*z)
    assert d('.355')**2 < d('.127')
    last = (d('.112')+d('.127'))/(d('.32')-d('.127'))
    assert last < d('1.12')**2
    assert 1-d('.127')*(1+d('1.12')**2) > d('.71')
    for c, z2 in [(d('.71'), d('.36')), (d('.82'), d('.296'))]:
        assert d('.239') < (d('.32')+d('.75')*c-d('.127'))*z2
    assert 1-d('.127')*d('1.36') > d('.82')
    assert a*(1+2*d('.296')) < d('.443')
    assert (a*d('.6'))**2 < d('.19')**2*d('.82')
    assert d('.89')*d('.47') > d('.355')
    assert (d('.406')-a*d('.36'))**2 > d('1.17')**2*(d('.112')-d('.32')*d('.47')**2)
    assert d('.355')**2*(1+d('.3865')**2) < d('.39')**2
    assert (d('.773')*d('.917'))**2 < d('.75')*(1-a*a)**2
    assert 2*d('.355')**2 < (1+d('.355')**2)/4
    z = d('1.55')
    assert d('.32')*z*z-d('.25')-d('1.834')*(d('.84')-d('.26')*z*z) > d('.112')
    z, w, u = d('.68'), d('1.21'), d('.016001')
    assert u > Q(.016) and w*w > 1+z*z
    assert u*u*(1+z*z)+2*d('.917')*u*z*w < d('.026')
    assert d('.32')*z*z > d('.112')+u*u+2*d('.917')*u*z*w
    assert z*w*(u+u*u) < d('.014')
    assert 2*a*z*z+2*u*z*w+a+d('.014') < d('.85')
    assert (d('.298')-a)*d('.32')/(d('.32')+d('.298')**2) > d('.014')
    assert sum(Q(1, (k*k-1)**2) for k in range(2,11))+Q(1,3*9**3) < d('.14')
    print('elementary cuts verified')


if __name__ == '__main__':
    elementary()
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
python3 -IB arith
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG domain.cc -o domain
./domain
