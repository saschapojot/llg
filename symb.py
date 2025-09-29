from sympy import *

mix,miy,miz=symbols("mix,miy,miz",cls=Symbol,real=True)

mip1x,mip1y,mip1z=symbols("mip1x,mip1y,mip1z",cls=Symbol,real=True)
mim1x,mim1y,mim1z=symbols("mim1x,mim1y,mim1z",cls=Symbol,real=True)

J,muS,delta=symbols("J,mu_S,delta",cls=Symbol,real=True)

ax,ay,az=symbols("ax,ay,az",cls=Symbol,real=True)
Px,Py,Pz=symbols("Px,Py,Pz",cls=Symbol,real=True)
Bx,By,Bz=symbols("Bx,By,Bz",cls=Symbol,real=True)
#m_{i}
mi=Matrix([mix,miy,miz])

#m_{i+1}
mip1=Matrix([mip1x,mip1y,mip1z])

#m_{i-1}
mim1=Matrix([mim1x,mim1y,mim1z])

a=Matrix([ax,ay,az])
P=Matrix([Px,Py,Pz])
B=Matrix([Bx,By,Bz])

term1_lhs=-J/(2*muS)*mi.cross(mi.cross(mim1+mip1))

term1_rhs=-J/(2*muS)*mi.dot(mim1+mip1)*mi+J/(2*muS)*(mim1+mip1)*mi.dot(mi)

term2_lhs=-2*delta/muS*mi.dot(P)*mi.cross(mi.cross(P))

term2_rhs=-2*delta/muS*(mi.dot(P))**2*mi+2*delta/muS*(mi.dot(P))*P*mi.dot(mi)


term3_lhs=-1/(2*muS)*mi.cross(mi.cross((mip1-mim1).cross(a)))


term3_rhs=-1/(2*muS)*mi.cross(mip1-mim1)*mi.dot(a)+1/(2*muS)*mi.cross(a)*mi.dot(mip1-mim1)

term4_lhs=mi.cross(mi.cross(B))
term4_rhs=mi.dot(B)*mi-B*mi.dot(mi)

rst=term4_lhs-term4_rhs

a11,a12,a13,a21,a22,a23,a31,a32,a33=symbols("a11,a12,a13,a21,a22,a23,a31,a32,a33",cls=Symbol,real=true)

x1,x2,x3=symbols("x1,x2,x3",cls=Symbol,real=True)

y1,y2,y3=symbols("y1,y2,y3",cls=Symbol,real=True)
A=Matrix([[a11,a12,a13],[a21,a22,a23],[a31,a32,a33]])
x=Matrix([x1,x2,x3])
y=Matrix([y1,y2,y3])
lhs=(A*x).cross(y)
rhs=x.cross(A.T*y)

rst=lhs-rhs

pprint(simplify(expand(rst)))
