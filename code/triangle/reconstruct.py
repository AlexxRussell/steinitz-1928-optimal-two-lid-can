"""Independent evaluation from the smooth arc and its support measures."""
from mpmath import mp
mp.dps=48
t=mp.pi/6
def data(b,u,hull=False):
 a=2*b-1;C=3*b-1
 c=mp.sqrt(1-u*u); z=mp.tan(t)*c/C
 v=z*c;W=mp.sqrt(1+z*z);K=a*(1+z*z)+z*W*u
 def X(s):
  H=K/(1+s*s)
  return 2*(a-H)/(1+mp.sqrt(1+4*H*(H-a)))
 def r(s):return mp.power(1-X(s)**2,-mp.mpf('0.5'))
 def P(s):return 1-2*a*X(s)+X(s)**2
 def G(s):return X(s)*r(s)
 def measure(s):return 1/(P(s)*r(s))
 def rate(s):return 2*(a-X(s))/((1+s*s)*P(s))
 def integral(f):return mp.quad(f,[0,v],method='gauss-legendre',maxdegree=7)
 length=integral(rate)
 M=12*integral(lambda s:measure(s)/r(s))
 B=6*integral(lambda s:G(s)*measure(s))
 J=12*integral(lambda s:measure(s)*r(s))
 pol=6*z*z/mp.tan(t)
 A=pol+B
 V=2*(A+B/3); F=2*(A+B+J)
 if hull:
  q=z/mp.sin(t)
  def normal(s):
   h=mp.quad(rate,[0,s],method='gauss-legendre',maxdegree=6)
   return mp.exp(1j*h)
  # On the arc with its inactive vertex on the real axis,
  # h+g is the active support and h-g is the vertex support.
  A2=6*integral(lambda s:(q*normal(s).real+G(s))*measure(s))
  right=q+2*normal(v)*r(v)*(X(v)+1j*v)
  assert abs(right-q*mp.exp(2j*t))<mp.mpf('1e-32')
  assert abs(A-A2)<mp.mpf('1e-32')
  assert abs(F-3*M)<mp.mpf('1e-32')
  assert abs(2*F/(9*V)-b)<mp.mpf('1e-32')
  assert mp.mpf('165.25646134') <F**3/V**2<mp.mpf('165.25646136')
  for label,x in [('b',b),('u',u),('z',z),('k',K-a),('radius',q),('end error',abs(right-q*mp.exp(2j*t))),('area residual',abs(A-A2)),('F',F),('V',V),('ratio',F**3/V**2)]:
   print(label,mp.nstr(x,41))
 return (length+mp.atan(u/(W*c))-t,2*F/(9*V)-b)
b,u=mp.findroot(data,(mp.mpf('.63346'),mp.mpf('.12158')),maxsteps=9,tol=mp.mpf('1e-39'))
data(b,u,True)
