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
python3 -IB arith
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG hess.cc -o hess
./hess
