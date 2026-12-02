"""Algebraic Ward audit: an approximation cannot certify a tuned LFV amplitude."""
from flavour_model_VII import *
mi,mj,LL,RR,Sbil,Pbil=s.symbols('mi mj LL RR S P')
PL=(Sbil-Pbil)/2;PR=(Sbil+Pbil)/2
wardL=s.expand(mi*PL-mj*PR);wardR=s.expand(mi*PR-mj*PL)
# Hadronic axial matrix elements have opposite signs for quark PL and PR.
A=s.expand(-LL*wardL+RR*wardR)
expected=(mi-mj)*(RR-LL)*Sbil/2+(mi+mj)*(RR+LL)*Pbil/2
assert s.expand(A-expected)==0
out=dict(wardL=str(wardL),wardR=str(wardR),combined=str(A),scalar_coefficient=str(s.factor(A.coeff(Sbil))),pseudoscalar_coefficient=str(s.factor(A.coeff(Pbil))),symbolic_residual=str(s.expand(A-expected)),equal_mass_scalar_term=str(s.simplify(A.coeff(Sbil).subs(mj,mi))),F8_pass=True,scope='Pure LL/RR part of an oriented neutral-pseudoscalar amplitude. No corrected KL observable or revised scan is claimed. General B-decay reference arXiv:1602.00881 Eq(5).')
dump('flavour_VII_ward_audit.json',out)
content=(ROOT/'RESULTS_2026-09-18_flavour_VII.md').read_text(encoding='utf-8-sig');assert content.count(MARK)==3;prefix=MARK.join(content.split(MARK)[:3])+MARK
dump('flavour_VII_ward_baseline.json',dict(frozen_through_third_marker_sha256=hashlib.sha256(prefix.encode()).hexdigest()))
print(json.dumps(out,indent=2));print('WARD_AUDIT_VII_COMPLETED')
