"""Independent checks for issue 3551. No rerun of the four integration programs."""
from pathlib import Path
from datetime import datetime,timezone
from fractions import Fraction as F
import re
import sympy as sy
import flint as fl
R=fl.arb
fl.ctx.prec=168
def now():return datetime.now(timezone.utc).isoformat()
def algebra():
    u,z,q=sy.symbols('u z q')
    h=1+2*u*z+z*z
    N=sy.Matrix([u*h-3*(u+z)*(1+u*z),h-3*z*(u+z)])
    V=sy.Matrix([-2*u,1])
    def check(v):
        if isinstance(v,sy.MatrixBase):
            for x in v: check(x)
            return
        num=sy.cancel(v).as_numer_denom()[0]
        assert sy.rem(sy.expand(num),q*q-h,q)==0,v
    L=5*(u+z)*N-h*N.diff(z)
    C=7*(u+z)*L-h*L.diff(z)
    s=u*u
    P=sy.Matrix([3-9*s,6*u])
    lp=sy.Matrix([-3*u*(s+5)-z*(6*s+12+z*(6*u)),9-3*s-6*z*(u+z)])
    check(L-P-z*lp)
    chkC=sy.Matrix([12*u*(3-5*s)+z*((45-s*(126+15*s))-z*(36*u*(s+3)+z*(36*s+60+24*z*u))),
                       9*(5*s-1)+z*(u*(99-15*s)+z*(72-36*s-z*(36*u+24*z)))])
    check(C-chkC)
    check(V-N.subs(z,0))
    H=(2*u+z)*(q*h+q+1/(q+1))
    check(q**5-1-z*H)
    H7=(2*u+z)*(q*h*h+q*h+q+1/(q+1))
    check(q**7-1-z*H7)
    F0=sy.Matrix([3+s+2*u*(z-H),H+u+2*z])
    check(z*F0-V*q**5+N)
    Q=sy.Rational(5,2)+(2*u+z)**2/(q+1)*(h+q+2-1/(2*(q+1)))
    check(z*Q-H+5*u)
    small=sy.Matrix([2*u*(1-Q),Q+2])-P*H
    check(F0-q**5*P-z*small)
    check(q**2*F0-L-z*(q**2*small-lp+P*H7))
    check((1-u)*(1+u)+u*(u+z)-(1+u*z))
    assert sy.expand(P[0]*V[0]+(1-u*u)*P[1]*V[1])==12*u**3
    assert sy.expand(P[0]**2+(1-u*u)*P[1]**2)==9-18*u**2+45*u**4
    a,k,d,g,s,r=sy.symbols('a k d g s r')
    b=k/d; br=k/(d+36*r)
    left=g*(-b*s+(2*b*s*s)/(2*(s+r))-b*s+b*s+br*r)
    right=-g*b*r*r*(36/(d+36*r)-1/(s+r))
    assert sy.cancel(left-right)==0
    X,Y,A,B,C,D,w=sy.symbols('X Y A B C D w')
    dot=lambda x,y,a,b:x*a+w*y*b
    v2=dot(X,Y,X,Y)
    assert sy.expand(v2*dot(A,B,C,D)-dot(X,Y,A,B)*dot(X,Y,C,D)-w*(X*B-Y*A)*(X*D-Y*C))==0
    print('Symbolic axial derivatives, divided differences, near-plane formula, local tangent and angular Jacobian passed.')
def pi_proof():
    def atan(f):
        partial=sum((-1)**j*f**(2*j+1)/(2*j+1) for j in range(14))
        return partial,partial+f**29/29
    a,b=atan(F(1,5)); c,d=atan(F(1,239))
    assert F(float.fromhex('0x1.921fb54442d18p+1'))<16*a-4*d<16*b-4*c<F(float.fromhex('0x1.921fb54442d19p+1'))
    assert F(1.e33)>F(99,100)*10**33 and 6*F(99,100)*10**33/2**96>70000
    print('Machin enclosure and unresolved cell guard passed.')
D=Path(__file__).parent
def parse(s,err='1e-10'):
    m=re.findall(r'\[([^,]+),([^]]+)\]',s)[0]
    l,h=map(R,m)
    return (l+h)/2+R(0,((h-l)/2+R(err)).abs_upper())
def root():
    text=(D/'verified/root.log').read_text().splitlines()
    z=[parse(line,'1e-11') for line in text if 'width' in line]
    assert len(z)==14
    J=fl.arb_mat(3,3,z[:9]);I0,G,C,D0,H=z[9:]
    center=[R('0.380939343'),R('1.00600314'),R('29.91658')]
    r=[R('1.e-5'),R('4e-6'),R('4e-3')]
    a,k,d=center
    s=(a*d/(2*k)).sqrt();b=k/d
    P=fl.arb_mat([[-247245,-92809,33772],[3615,36738,-220421],[-17827700,-121926100,40449500]])/10**7
    assert not P.det().contains(0)
    disp=P*fl.arb_mat([[C-G/(2*s)],[D0/s-G],[H]])
    prod=P*J
    for i in range(3):
        upper=abs(disp[i,0])+sum(abs(int(i==j)-prod[i,j])*r[j] for j in range(3))
        assert upper<r[i]/16
        print('row',i,'scaled total',float((upper/r[i]).upper()))
    A,K,T=[x+R(0,(y/16).abs_upper()) for x,y in zip(center,r)]
    S=(A*T/(2*K)).sqrt()
    assert S>R('2.3799') and S<R('2.3801')
    B=K/T
    eta=1-a/(2*s)-b*s
    rem=4*R.pi()*(T-d)*(T-d)/((1+T)*(1+T))
    goal=R('8.93279562')
    slack=I0-goal*eta+(A-a)*(goal/(2*s)-C)+(B-b)*(goal*s-D0)-goal*B*(S-s)*(S-s)/s-B*((T-d)*H/d+rem)
    upper=(I0+b*rem)/(eta-b*(S-s)*(S-s)/S)
    print('support slack lower',slack.lower(),'upper',upper.upper())
    assert slack>0 and upper<R('8.93279572') and goal*S>R('21.25')
    t=R(0,'0.021000001')
    margin=goal*(36*B/(T+36*t)-B/(S+t))
    cost=648*R('.004')*K/(T+36*t)
    print('tangent margin lower',margin.lower(),'cost upper',cost.upper())
    assert margin>R('.225') and cost<R('.090') and 1-A/(2*(S+t))-K*(S+t)/(T+36*t)>0
    assert 24*A+12*K*T<380 and (K-1)*(R(36)/5).sqrt()>R('.015')
    assert 12*A*R('.999')*R('.995')*(5*R('.999')**2-3)>9
    assert -6+9-4*B/R('.995')>2 and 6+36*A+K*(1+4/R(29)**3)/29<30
    assert 256*R.pi()/200+24*R.pi()/50<6
    print('root, local and tail constants passed')
if __name__=='__main__':
    print(now(),sy.__version__,fl.__version__)
    algebra();pi_proof();root()
    print(now())
def grid():
    records=(D/'verified/field.log').read_text().splitlines()
    previous=None;cnt=0;upper=0;low=1;coef=0
    spans=[]
    for row in records:
        if row.startswith('PASS'):continue
        kind,i= row.split()[:2];i=int(i)
        v=parse(row,'1e-9')
        if previous is not None and previous[0]==kind:
            _,j,last=previous
            assert j<=i
            if kind=='D':
                error=R.pi()*R(i-j)**2/(j*j)
                u=max(v.upper(),last.upper())+error
                assert u<R('21.25')
                upper=max(upper,float(u.upper()))
            else:
                error=9*R.pi()/(j**4)
                t=min(v.lower(),last.lower())-error
                assert t>0
                low=min(low,float(t.lower()))
                if i in (31,32):
                    u=max(v.upper(),last.upper())+error
                    assert u<R('.004');coef=max(coef,float(u.upper()))
        else:
            spans.append([kind,i,i])
        previous=(kind,i,v)
        spans[-1][2]=i
        cnt+=1
    assert spans==[['D',1,250000],['C',25,40],['D',400000,4*10**9]]
    assert parse(records[0],'1e-9')<7
    print('axis',cnt,'drop upper',upper,'curvature lower',low,'local curvature upper',coef)
    logs=[v for v in (D/'verified/outside.log').read_text().splitlines() if v[0].isdigit()]
    rows=re.findall(r'\{(\d+),(\d+),(\d+),(\d+),(\d+)(?:LL)?\}',(D/'outside.cpp').read_text())
    assert len(rows)==len(logs)==11
    prev=150;slack=100
    for row,z in zip(rows,logs):
        i,j,a,b,d=map(int,row)
        assert (i==prev or (i==2400 and prev==2360)) and (j>i or (j==0 and b==0)) and d>=0
        assert list(map(int,z.split()[:2]))==[i,j]
        prev=j
        for n in [i]+([j] if j else []):
            s=R(n)/1000
            gap=R('8.93276')*(1-R(a)/(2*s*10**8)-R(b)*s/10**8)-parse(z,'1e-10')
            assert gap>0;slack=min(slack,float(gap.lower()))
    assert prev==0
    print('outside gap floor',slack)
    reps=[v.split() for v in (D/'verified/local.log').read_text().splitlines() if v[0].isdigit()]
    assert len(reps)==12 and [int(v[0]) for v in reps]==list(range(12))
    assert max(R(v[-1])+R('1e-10') for v in reps)<R('.105')
    print('local cap below .105')
if __name__=='__main__':
    grid();print('PASS',now())
