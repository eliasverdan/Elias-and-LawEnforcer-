#!/usr/bin/env python3
"""632 geometry repair: exact actual-metric curvature; physical operator OPEN.

The August Gate 632 registration/results remain historical. This September
repair fixes h=2qS and the pulled-back generator metric factor four. The
symmetric-pair involution with noncompact fixed group O(1,3) is not a Cartan
involution. No spectrum, Dirac realization, polarization, domain or mass
was present in the old computation and none is constructed here.

Uses exact rational linear algebra (NumPy object matrices and Fraction),
not source-string presence as proof. See the registered correction and the
additive Gate 632 normalization note in audits/.
"""
from __future__ import annotations
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
ETA=np.diag(np.array([1,-1,-1,-1],dtype=object))
HALF=F(1,2)


def inverse(matrix):
    n=len(matrix)
    a=np.concatenate((matrix.copy(),np.eye(n,dtype=object)),axis=1)
    for col in range(n):
        pivot=next((row for row in range(col,n) if a[row,col]),None)
        if pivot is None:
            raise ValueError('singular metric')
        a[[col,pivot]]=a[[pivot,col]]
        a[col]=a[col]*(F(1)/a[col,col])
        for row in range(n):
            if row!=col:
                a[row]=a[row]-a[row,col]*a[col]
    return a[:,n:]


def bracket(a,b):
    return a@b-b@a


def evaluate():
    checks=[]
    def check(name,condition):
        checks.append(dict(name=name,ok=bool(condition)))
    positions=[(i,i) for i in range(4)]+[(i,j) for i in range(4) for j in range(i+1,4)]
    actual=[]
    for i,j in positions:
        h=np.zeros((4,4),dtype=object);h[i,j]=h[j,i]=1
        actual.append(h)
    generators=[HALF*ETA@h for h in actual]
    stabilizer=[]
    for i in range(4):
        for j in range(i+1,4):
            a=np.zeros((4,4),dtype=object);a[i,j]=1;a[j,i]=-1
            stabilizer.append(ETA@a)
    zero=np.zeros((4,4),dtype=object)
    check('symmetric-pair involution has dimensions m=10,h=6 and the stated eigenvalues',
          len(generators)==10 and len(stabilizer)==6
          and all(np.array_equal(-ETA@s.T@ETA,-s) for s in generators)
          and all(np.array_equal(-ETA@x.T@ETA,x) for x in stabilizer))
    check('m brackets close in the Lorentz stabilizer',
          all(np.array_equal(bracket(s,t).T@ETA+ETA@bracket(s,t),zero)
              for s in generators for t in generators))
    check('congruence derivative maps each generator to its actual variation',
          all(np.array_equal(s.T@ETA+ETA@s,h) for s,h in zip(generators,actual)))
    def metric(s,t,lam=F(0)):
        return 4*(np.trace(s@t)+lam*np.trace(s)*np.trace(t))
    gram0=np.array([[metric(s,t) for t in generators] for s in generators],dtype=object)
    v=np.array([2*np.trace(s) for s in generators],dtype=object)
    def components(s):
        h=2*ETA@s
        return np.array([h[i,j] for i,j in positions],dtype=object)
    ric=np.array([[sum(components(-bracket(bracket(a,b),c))[i]
                      for i,a in enumerate(generators))
                   for c in generators] for b in generators],dtype=object)
    check('computed Ricci equals (v tensor v - 4 G0)/4',
          np.array_equal(ric,(np.outer(v,v)-4*gram0)*F(1,4)))
    inv0=inverse(gram0)
    u=inv0@v
    check('rank-one inverse hypotheses hold exactly: G0 u=v, v.u=4, Ric u=0',
          np.array_equal(gram0@u,v) and v@u==4
          and np.array_equal(ric@u,np.zeros(10,dtype=object)))
    scalar=np.trace(inv0@ric)
    check('scalar contraction in the actual metric is -9',scalar==-9)
    # G_lam^-1 = G0^-1-lam/(1+4lam) u u^T.  The verified Ric u=0
    # makes its Ricci contraction independent of every nondegenerate lam.
    for lam in [F(0),F(-1,2),F(1),F(7,3)]:
        gram=gram0+lam*np.outer(v,v)
        inv=inv0-lam/(1+4*lam)*np.outer(u,u)
        check('exact inverse and scalar at lambda='+str(lam),
              np.array_equal(gram@inv,np.eye(10,dtype=object))
              and np.trace(inv@ric)==scalar)
    # Derive inertia by a congruence basis splitting the four diagonals
    # into three trace-free directions and the trace vector eta.
    transform=np.eye(10,dtype=object)
    for col in range(3):
        transform[:4,col]=0;transform[0,col]=transform[col+1,col]=1
    transform[:4,3]=[1,-1,-1,-1]
    signatures={}
    for lam in [F(-1,2),F(-1,4),F(0)]:
        gram=gram0+lam*np.outer(v,v)
        diagonalized=transform.T@gram@transform
        expected=np.zeros((10,10),dtype=object)
        expected[:3,:3]=np.eye(3,dtype=object)+np.ones((3,3),dtype=object)
        expected[3,3]=4*(1+4*lam)
        for i in range(4,10):expected[i,i]=gram0[i,i]
        check('exact trace/traceless signature decomposition at lambda='+str(lam),
              np.array_equal(diagonalized,expected))
        # I_3 + ones_3 has eigenvalues 4,1,1. Remaining block diagonal.
        signs=[1,1,1]+[int(expected[i,i]>0)-int(expected[i,i]<0) for i in range(3,10)]
        signatures[str(lam)]=[signs.count(1),signs.count(-1),signs.count(0)]
    check('derived DeWitt signatures match both rays and degeneracy',
          signatures=={'-1/2':[6,4,0],'-1/4':[6,3,1],'0':[7,3,0]})
    degenerate=gram0-F(1,4)*np.outer(v,v)
    check('degenerate member is rejected by the exact inverse',
          np.array_equal(degenerate@u,np.zeros(10,dtype=object)))
    try:
        inverse(degenerate)
    except ValueError:
        inverse_rejected=True
    else:
        inverse_rejected=False
    check('inverse raises for lambda=-1/4',inverse_rejected)
    # Formal Ric=cG gives c=-1 on traceless directions; the trace equation
    # then forces lambda=-1/4. This is not a nondegenerate Einstein metric.
    check('only formal Einstein proportionality is the degenerate c=-1 member',
          np.array_equal(ric,-degenerate) and scalar==-9)
    lichnerowicz=F(1,4)*scalar
    check('formal geometric Lichnerowicz term is -9/4',lichnerowicz==F(-9,4))
    provenance={}
    for rel in ['gates/600-699/CURVED_FIBRE_LICHNEROWICZ_GATE_v94.md',
                'audits/GEOMETRY_SUPPORT_REPAIR_REGISTRATION_2026-09-07.md',
                'audits/GATE632_NORMALIZATION_CORRECTION_2026-09-07.md']:
        path=ROOT/rel
        provenance[rel]={'exists':path.is_file()}
        if path.is_file():provenance[rel]['sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    check('historical gate and additive repair records exist',all(x['exists'] for x in provenance.values()))
    return dict(evaluator='632-normalization-repair-2026-09-07',historical_gate=632,
        checks=checks,provenance=provenance,
        curvature=dict(scalar_R_F=str(scalar),lambda_independence='exact rank-one inverse identity for lambda != -1/4',
            ricci_tensor_formula='(tr(q^-1 h)tr(q^-1 k)-4tr(q^-1 h q^-1 k))/4',
            ricci_endomorphism_eigenvalues={'-1':9,'0':1},
            coordinate_convention='h=2qS; generator metric is 4[tr(ST)+lambda trS trT]'),
        dewitt_signatures=signatures,
        lichnerowicz=dict(endomorphism_R_over_4=str(lichnerowicz),
            status='FORMAL GEOMETRIC IDENTITY; PHYSICAL OPERATOR OPEN',
            spectrum_constructed=False,domain_constructed=False,mass_computed=False,
            standard_vanishing_theorem_applicable=False,
            reason='The fibre is indefinite and no positive elliptic realization/domain is supplied. Negative R alone neither implies nor excludes harmonic spinors.'),
        einstein_census=dict(nondegenerate_members=[],formal_degenerate_solution={'lambda':'-1/4','c':'-1'}),
        historical_generator_units=dict(metric='unscaled generator trace metric',scalar='-36',R_over_4='-9',
            status='DIAGNOSTIC CONVENTION ONLY; not the printed actual-variation metric'),
        residual=['coefficient twisting curvature','polarization and positive/indefinite operator realization',
            'global spinor bundle and self-adjoint or APS domain','full spectrum and reduction to a physical four-dimensional mass',
            'consistent transport of Casimir, radial and link units if a spectral completion is later supplied'],
        scope='Geometric scalar-curvature identity repaired; no physical spectrum, Higgs protection or neutrino mass certified.')


def main():
    result=evaluate()
    failures=[row for row in result['checks'] if not row['ok']]
    summary=dict(checks_passed=len(result['checks'])-len(failures),checks_total=len(result['checks']),
        scalar_curvature=result['curvature']['scalar_R_F'],
        lichnerowicz_endomorphism=result['lichnerowicz']['endomorphism_R_over_4'],
        exit='CHECKS FAILED' if failures else 'GEOMETRY CHECKED; PHYSICAL OPERATOR OPEN')
    if '--json' in sys.argv:
        print(json.dumps(dict(summary=summary,payload=result),sort_keys=True,separators=(',',':')))
    else:
        for row in result['checks']:print(('PASS' if row['ok'] else 'FAIL')+': '+row['name'])
        print(json.dumps(summary,sort_keys=True))
        print(result['scope'])
    return 1 if failures else 0


if __name__=='__main__':
    raise SystemExit(main())
