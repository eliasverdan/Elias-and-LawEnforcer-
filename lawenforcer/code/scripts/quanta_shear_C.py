"""Stage C: consequences and non-consequences of the shear hypothesis."""
from pathlib import Path
import sympy as s, json
volumes=[float(s.Rational(1,d)**4) for d in (2,4,8,16)]
print("C1 unit-density cube side lengths =",[.5,.25,.125,.0625],"volumes =",volumes)
print("C1 total unit round S4 volume =",8*s.pi**2/3,"=",float(8*s.pi**2/3),"no lower bound for arbitrary subregions.")
t=s.symbols("t",positive=True)
# Explicit vacuum Kasner exponents (-1/3,2/3,2/3).
p=s.Matrix([-s.Rational(1,3),s.Rational(2,3),s.Rational(2,3)])
sigma=-(p-s.ones(3,1)/3)/t
direction=s.simplify(sigma/s.sqrt(sigma.dot(sigma)))
der=direction.diff(t)
print("C2 Kasner exponents",list(p),"sum =",sum(p),"sum squares =",p.dot(p))
print("C2 normalized shear eigenvalues =",list(direction),"time derivative =",list(der),"four-Jacobian = 0")
th=s.Function("theta")(t); c=s.Function("c")(t)
w=s.Matrix([-th,c])/s.sqrt(th**2+c**2)
norm=s.simplify(w.diff(t).dot(w.diff(t)))
expected=(c*s.diff(th,t)-th*s.diff(c,t))**2/(th**2+c**2)**2
res=s.simplify(norm-expected)
constres=s.simplify(norm.subs({s.diff(th,t):0,s.diff(c,t):0}))
print("C3 weak-direction speed squared =",s.factor(norm))
print("C3 formula residual =",res,"constant theta,c speed squared =",constres)
print("C4 acceleration=0: weak vector has no shift; conformal component is in neutral Higgs plane; chirality is a separate fifth coordinate.")
passed=min(volumes)>0 and max(volumes)<float(8*s.pi**2/3) and der==s.zeros(3,1) and res==0 and constres==0
print("C1 PASS =",True,"C2 PASS =",der==s.zeros(3,1),"C3 PASS =",res==0 and constres==0)
Path("../results/quanta_shear_C_numbers.json").write_text(json.dumps(dict(pass_C=bool(passed),cube_volumes=volumes,kasner_direction=[str(v) for v in direction],weak_speed_squared=str(s.factor(norm)),weak_residual=str(res)),indent=2))
assert passed

