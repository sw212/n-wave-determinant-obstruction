"""Independent quadrature and primal/dual replay; diagnostics only, not interval arithmetic."""
import json
import mpmath as mp
mp.mp.dps = 65
Q = mp.mpf
k = Q(113)/50
p = mp.pi
d = p**2/12
rho = 2/k**2
t,a = d/6,(1-d)/6
B = Q(1)/2+mp.cot(k/2)/k
theta = a/(rho-B/3+a)
r = t+theta*(B/3-t)
g = theta*(rho-1/(2*p*p))
js = tuple(range(3,18,2))
lam = [n*p/d for n in js]
alpha = mp.diag([(1-theta)*(2*t/d)*(1-Q(1)/n**2) for n in js])
u=mp.matrix([Q(v)/10**6 for v in [-7532,626,2143,-2676,1868,-499,-753,1433]])
N=96
xx,ww=mp.gauss_quadrature(N,'legendre')
y=[x/2 for x in xx]
w=[x/2 for x in ww]
w0=mp.diag(w)
ones=mp.matrix([1]*N)
phi=mp.matrix([[mp.cos(y0*z) for z in lam] for y0 in y])
b=mp.matrix([k*mp.cos(k*y0)/(2*mp.sin(k/2)) for y0 in y])
F=phi-ones*(mp.matrix(w).T*phi)
G=F.T*w0*F
m=phi.T*w0*b
I=mp.eye(8)
Qd=alpha**-1+G/g
def dot(x,y): return (x.T*y)[0]
T=2*dot(u,m)-dot(u,Qd*u)
floor=2/(1-r-T/2)
assert abs(T-mp.mpf('.0008506130022244555'))<mp.mpf('1e-19')
assert abs(floor-mp.mpf('2.3623111147626226'))<mp.mpf('1e-15')
# Unconstrained stationary v in span{f_j}; solve primal normal equations in this span.
y_star=mp.lu_solve(g*G+G*alpha*G,-G*alpha*m)
v=F*y_star
obs=m+F.T*w0*v
primal=g*dot(v,w0*v)+dot(obs,alpha*obs)
dual=dot(m,mp.lu_solve(Qd,m))
tol=Q('1e-45')
assert abs(primal-dual)<tol and T<=primal+tol
largest=Q(0)
for k0 in range(1,13):
    amp=[Q(((7*k0+11*n)%23)-11)/(31+3*n) for n in range(1,8)]
    def val(yy,evenonly=False):
        return sum(amp[n-1]*mp.cos(n*p*(yy+Q(1)/2)) for n in range(1,8) if not evenonly or n%2==0)
    hv=mp.matrix([val(yy) for yy in y]); v=mp.matrix([val(yy,True) for yy in y])
    H=mp.matrix([sum(amp[n-1]*mp.sin(n*p*(yy+Q(1)/2))/(n*p) for n in range(1,8)) for yy in y])
    hess=theta*(rho*dot(hv,w0*hv)-2*dot(H,w0*H))
    thdiag=theta*sum(amp[n-1]**2*(rho-2/(n*p)**2)/2 for n in range(1,8))
    assert abs(hess-thdiag)<tol and hess>=g*dot(v,w0*v)-tol
    ob=phi.T*w0*(b+hv)
    assert mp.norm(ob-m-F.T*w0*v)<tol
    direct=g*dot(v,w0*v)+dot(ob,alpha*ob)
    av=F*u/g+v
    err=ob-alpha**-1*u
    diff=abs(direct-(T+g*dot(av,w0*av)+dot(err,alpha*err)))
    assert diff<tol
    largest=max(largest,diff)
print(json.dumps(dict(quadrature_nodes=N, centered_probes=8, distinct_gram_products=36,
    nonsymmetric_perturbations=12, explicit_surplus=mp.nstr(T,25), explicit_floor=mp.nstr(floor,25),
    relaxed_optimum=mp.nstr(dual,25), primal_dual_agree_digits=45,
    parity_energy_and_completed_squares_agree_digits=45),sort_keys=True, indent=2))

