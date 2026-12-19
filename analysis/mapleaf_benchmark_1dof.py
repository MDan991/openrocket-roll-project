import sys,numpy as np,csv
d=sys.argv[1]
T=[];F=[];mdot=[]
for line in open(d+"/C6-3.txt"):
    s=line.split()
    if len(s)>=4 and s[0][0].isdigit():
        T.append(float(s[0]));F.append(float(s[1]));mdot.append(float(s[3]))
T=np.array(T);F=np.array(F);mdot=np.array(mdot)
k=1.15; Ts=T*k; Fs=F/k; ms=mdot/k
mprop=np.trapezoid(mdot,T)
mdry=0.007506+0.00952+0.03+0.0531+0.00245
Ix=9.44e-7+3.86e-7+1.1838e-5+2.151e-6+5.0e-7
rb=0.0145; cr=0.05; ct=0.02967; s=0.0302; N=3; delta=np.radians(5)
y=np.linspace(0,s,2001); c=cr+(ct-cr)*y/s; r=rb+y
S1=np.trapezoid(c*r,y); S2=np.trapezoid(c*r*r,y); Sf=np.trapezoid(c,y); reff=S2/S1
A=np.pi*rb**2; AR=(2*s)**2/(2*Sf); a=2*np.pi*AR/(2+np.sqrt(4+AR**2))
def load(f):
    rows=[x for x in list(csv.reader(open(d+"/"+f)))[1:] if len(x)>1 and x[1]]
    return np.array([float(x[0]) for x in rows]), -np.array([float(x[1]) for x in rows])
te,pe=load("RollingExpData.csv"); to,po=load("RollingOriginalOR.csv")
def run(Cd, slope=a, rail=1.0, dt=1e-3, damp_scale=1.0):
    t=0;h=0;v=0;p=0;m=mdry+mprop;out=[]
    while t<4.0:
        Fth=np.interp(t,Ts,Fs,right=0); md=np.interp(t,Ts,ms,right=0)
        q=0.5*1.2*v*v; acc=(Fth-q*Cd*A)/m-9.81
        if h<0.01 and acc<0: acc=0
        if h>rail and v>1: p+=N*q*slope*(delta*S1-damp_scale*(p/v)*S2)/Ix*dt
        v+=acc*dt; h+=v*dt; m-=md*dt; t+=dt; out.append((t,h,v,p))
    return np.array(out)
def at(tt,tv,pv): return pv[np.argmin(abs(tv-tt))]
print(f"helix p/V = {delta/reff:.3f} 1/m; fin slope {a:.2f}/rad; Ix {Ix:.3g}")
for Cd in (0.4,0.6,0.8):
    o=run(Cd); i=np.argmax(o[:,3])
    print(f"Cd {Cd}: Vmax {o[:,2].max():.1f}, h(4s) {o[-1,1]:.0f} m, helix-strip peak {o[i,3]:.0f} rad/s at {o[i,0]:.2f}s | flight {pe.max():.0f} at {te[np.argmax(pe)]:.2f}s | OR-orig {po.max():.0f} at {to[np.argmax(po)]:.2f}s")
    print("   t    V    p_strip  p_flight  p_ORorig   strip/flt  OR/flt")
    for tt in (0.6,1.0,1.5,2.0,2.3,3.0,3.9):
        j=np.argmin(abs(o[:,0]-tt))
        print(f"  {tt:3.1f} {o[j,2]:5.1f} {o[j,3]:7.1f} {at(tt,te,pe):8.1f} {at(tt,to,po):8.1f}   {o[j,3]/at(tt,te,pe):6.2f}  {at(tt,to,po)/at(tt,te,pe):6.2f}")
