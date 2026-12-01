"""Symbolic consistency checks between the EKG notes (PDF, eq. numbers) and src/.
Run: python3 scripts/check_pdf_equations.py   (needs sympy). Every printed residual should be 0."""
# ---- Part A: general-D spherical ADM (29)-(34) -> MMIEF forms (85)-(91); code B and Pi RHS
import sympy as sp
t,r,D,k=sp.symbols('t r D kappa',real=True)
f=sp.Function('f')(t)
a=sp.Function('a')(t,r); B=sp.Function('B')(t,r); A=sp.Function('A')(t,r)
be=sp.Function('beta')(t,r); Ph=sp.Function('Phi')(t,r); Pi=sp.Function('Pi')(t,r)
J=r+f; n=D-2
al=a*(1-be)
d=sp.diff
# general spherical eqs (32),(33),(31) of PDF
dtA32 = be*d(A,r) - (d(al,r,2)-d(a,r)/a*d(al,r))/a**2 + al*(-n/(a**2*J)*(d(J,r,2)-d(a,r)/a*d(J,r)) + A*(A+n*B) - k*Ph**2/a**2)
dtB33 = be*d(B,r) - d(J,r)*d(al,r)/(a**2*J) + al*((D-3)/J**2*(1-d(J,r)**2/a**2) - (d(J,r,2)-d(a,r)/a*d(J,r))/(a**2*J) + B*(A+n*B))
dta31 = -al*a*A + d(a*be,r)
# MMIEF forms (85),(86),(87)
dta85 = -a**2*(1-be)*A + d(a*be,r)
dtA86 = be*d(A,r)+a*(1-be)*A*(A+n*B)+(be-1)/a*(d(a,r,2)/a-(d(a,r)/a)**2-n*d(a,r)/(a*J)+k*Ph**2)+d(be,r)*d(a,r)/a**2+d(be,r,2)/a
dtB87 = be*d(B,r)+a*(1-be)*B*(A+n*B)+(D-3)*(1-be)/J**2*(a-1/a)+d(be,r)/(a*J)
print('(85)-(31):',sp.simplify(dta85-dta31))
print('(86)-(32):',sp.simplify(dtA86-dtA32))
print('(87)-(33):',sp.simplify(dtB87-dtB33))
# code B rhs (EinsteinEquations.jl) with D=6
codeB = be*d(B,r)+a*(1-be)*B*(A+4*B)+3*(1-be)*(a-1/a)/J**2+d(be,r)/(a*J)
print('code dtB - (33)|D=6:',sp.simplify(codeB-dtB33.subs(D,6)))
# KG: (90) -> (91) using fdot = beta-(1-beta)Q
fd=sp.Symbol('fd'); Q=a*J*B
F=be*Pi+(1-be)*Ph
dtPi_from90 = (d(J**n*F,r) - n*J**(n-1)*fd*Pi)/J**n
eq91 = d(F,r)+n*(1-be)*(a*B*Pi+Ph/J)
codePi = (d(J**4*F,r))/J**4 - 4*fd*Pi/J
print('code dtPi - (90)|D=6:',sp.simplify(codePi-dtPi_from90.subs(D,6)))
for Dv in [4,5,6,7]:
    print('(91)-(90) D=%d:'%Dv, sp.simplify(((dtPi_from90-eq91).subs(fd,be-(1-be)*Q)).subs(D,Dv)))

# ---- Part B: horizon-locking law (95) derived from dQ/dt|_{Q=1}=0
import sympy as sp
a,J,A,Pi,Ph,fd,k,D=sp.symbols('a J A Pi Phi fd kappa D',positive=True)
n=D-2
B=1/(a*J)
ap=-(D-3)/(2*J)*(a**3-a)-a**3*J/2*B*(2*A+(D-3)*B)+k*a*J/(2*(D-2))*(Pi**2+Ph**2)
Bp=(A-B)/J+k/((D-2)*a)*Pi*Ph
Q=1; Qp=ap*J*B+a*B+a*J*Bp
be=(fd+Q)/(1+Q); bep=(1-fd)*Qp/(1+Q)**2
dta=-a**2*(1-be)*A+bep*a+be*ap
dtB=be*Bp+a*(1-be)*B*(A+n*B)+(D-3)*(1-be)/J**2*(a-1/a)+bep/(a*J)
dtQ=sp.simplify(dta*J*B+a*fd*B+a*J*dtB)
sol=sp.solve(sp.Eq(dtQ,0),fd)
print('fdot solutions:',[sp.factor(sp.simplify(s)) for s in sol])
pdf=k*J**2/((D-2)*(D-3)*a**2)*(Pi+Ph)**2
print('dtQ at PDF fdot:',sp.simplify(dtQ.subs(fd,pdf)))
print('dtQ linear coeff in fd:',sp.factor(sp.diff(dtQ,fd)), ' const:',sp.factor(dtQ.subs(fd,0)))

# ---- Part C: 5+1 code expressions vs PDF (118)-(131) and Tangherlini background
import sympy as sp
J,rh,G=sp.symbols('J r_h G6',positive=True)
k=8*sp.pi*G  # kappa_6
q=(rh/J)**3
a=sp.sqrt(1+q); B=q/(J*a); A=-3*q*(1+q/2)/(J*a**3); beta=q/(1+q)
# PDF (118),(119) vacuum, D=6
print('Ham (118) resid:',sp.simplify(sp.diff(a,J)-(-3/(2*J)*(a**3-a)-a**3*J/2*B*(2*A+3*B))))
print('Mom (119) resid:',sp.simplify(sp.diff(B,J)-(A-B)/J))
print('lapse_shift beta(fd=0):',sp.simplify((a*J*B)/(1+a*J*B)-beta))
print('dta (121):',sp.simplify(-a**2*(1-beta)*A+sp.diff(a*beta,J)))
print('dtB (123):',sp.simplify(beta*sp.diff(B,J)+a*(1-beta)*B*(A+4*B)+3*(1-beta)/J**2*(a-1/a)+sp.diff(beta,J)/(a*J)))
print('Bprime code:',sp.simplify(sp.diff(B,J)-(-q*(4+5*q/2)/(J**2*(1+q)**sp.Rational(3,2)))))
print('MS mu:',sp.simplify(J**3/2*(1-1/a**2+(J*B)**2)), ' expected r_h^3/2')
# mass_rhs from constraints (general fields)
a_,B_,A_,Ph,Pi=sp.symbols('a B A Phi Pi')
ap=-3/(2*J)*(a_**3-a_)-a_**3*J/2*B_*(2*A_+3*B_)+k*a_*J/8*(Pi**2+Ph**2)
Bp=(A_-B_)/J+k/(4*a_)*Pi*Ph
mu=J**3/2*(1-1/a_**2+(J*B_)**2)
mup=sp.diff(mu,J)+sp.diff(mu,a_)*ap+sp.diff(mu,B_)*Bp
code=2*sp.pi*G*J**4*(sp.Rational(1,2)*(Ph**2+Pi**2)/a_**2+J*B_/a_*Ph*Pi)
print('mass_rhs - constraints:',sp.simplify(mup-code))
# hamiltonian_residual (Constraints.jl:15) vs (118)
res=sp.Symbol('ap')+3*(a_**3-a_)/(2*J)+a_**3*J*(A_*B_+3*B_**2/2)-sp.pi*G*a_*J*(Ph**2+Pi**2)
print('ham_residual - [ap-(118)]:',sp.simplify(res-(sp.Symbol('ap')-ap)))
print('reconstruct_A vs (120):',sp.simplify((B_+J*sp.Symbol('Bp')-2*sp.pi*G*J*Ph*Pi/a_)-(B_+J*sp.Symbol('Bp')-k*J/(4*a_)*Pi*Ph)))
print('fdot code vs (131):',sp.simplify(2*sp.pi*G/3*(J/a_)**2*(Ph+Pi)**2 - k*J**2/(12*a_**2)*(Pi+Ph)**2))
# physical mass: 1-2mu/J^3 = 1 - 16 pi G M /((D-2) Omega_4 J^3), Omega_4=8pi^2/3
M=sp.Symbol('M'); Om=8*sp.pi**2/3
print('M(mu):',sp.solve(sp.Eq(2*sp.Symbol('mu'),16*sp.pi*G*M/(4*Om)),M))
