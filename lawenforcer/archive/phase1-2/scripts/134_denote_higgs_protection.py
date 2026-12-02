#!/usr/bin/env python3
"""134: fixed-target geometry checks; physical Higgs protection remains OPEN.

Correction of the former denoting certificate, 2026-09-07. The old script
assigned dR/dphi=0 and xi=0 and counted these as physical protection proofs.
Those implications are withdrawn. Homogeneity constrains invariant functions
on a fixed target; it does not identify a physical Higgs or its action.
See audits/GEOMETRY_SUPPORT_REPAIR_REGISTRATION_2026-09-07.md.
"""
from __future__ import annotations
import json
import math
import sys
import numpy as np


def evaluate():
    n = 4
    basis = []
    for i in range(n):
        h = np.zeros((n,n)); h[i,i] = 1
        basis.append(h)
    for i in range(n):
        for j in range(i+1,n):
            h = np.zeros((n,n)); h[i,j] = h[j,i] = 1/math.sqrt(2)
            basis.append(h)
    def comm(a,b):
        return a@b-b@a
    def connection(h,k):
        return -(h@k+k@h)/2
    def derivative_connection(h,k,ell):
        return (k@h@ell+ell@h@k)/2
    def curvature(h,k,ell):
        return (derivative_connection(h,k,ell)-derivative_connection(k,h,ell)
                +connection(h,connection(k,ell))-connection(k,connection(h,ell)))
    checks = []
    def check(name,condition):
        checks.append(dict(name=name,ok=bool(condition)))
    check('Euclidean symmetric-pair bracket closes in antisymmetric matrices',
          all(np.allclose(comm(h,k).T,-comm(h,k)) for h in basis for k in basis))
    check('coordinate curvature equals -1/4 double commutator on actual variations',
          all(np.allclose(curvature(h,k,ell),-comm(comm(h,k),ell)/4)
              for h in basis for k in basis for ell in basis))
    ric = np.array([[sum(np.trace(h@curvature(h,k,ell)) for h in basis)
                     for ell in basis] for k in basis])
    gram = np.array([[np.trace(h@k)-0.5*np.trace(h)*np.trace(k)
                      for k in basis] for h in basis])
    scalar = float(np.trace(np.linalg.solve(gram,ric)))
    check('printed metric gives R=-9 at n=4',np.isclose(scalar,-9))
    trace_coeffs = np.array([np.trace(h) for h in basis])
    check('Ricci annihilates trace and has nine eigenvalues -1',
          np.allclose(ric@trace_coeffs,0)
          and np.allclose(np.linalg.eigvalsh(ric),[-1]*9+[0]))
    # A genuine finite check of a mathematical Fourier series, not a mass.
    # For sum m^-3 the integral test bounds the omitted positive remainder.
    cutoff = 1000
    partial = math.fsum(1/m**3 for m in range(1,cutoff+1))
    lower, upper = partial+1/(2*(cutoff+1)**2),partial+1/(2*cutoff**2)
    check('integral-test Casimir diagnostic enclosure is consistent',
          lower < 1.2020569031595943 < upper and upper-lower < 1e-9)
    return dict(
        evaluator='134-repaired-2026-09-07',checks=checks,
        geometry=dict(scalar_R=scalar,metric='actual variations; generator pullback factor four',
                      scope='fixed homogeneous target only'),
        fourier_diagnostic=dict(series='sum(m^-3,m>=1)',lower=lower,upper=upper,
            scope='mathematical convergence check; no physical Wilson spectrum, vacuum or mass inferred'),
        physical_status=dict(higgs_tree_potential='OPEN',nonminimal_coupling='OPEN',
            higgs_mass='OPEN',companion_note_independence='NOT ESTABLISHED'),
        required_inputs=['physical scalar-to-target map','complete reduced scalar action and kinetic normalization',
            'symmetry action on fields, domain and regulator','coupled potential, vacuum and threshold matching'],
        verdict='GEOMETRY CHECKED; PHYSICAL HIGGS PROTECTION OPEN')


def main():
    result=evaluate()
    failed=[row for row in result['checks'] if not row['ok']]
    result['checks_passed']=len(result['checks'])-len(failed)
    if '--json' in sys.argv:
        print(json.dumps(result,sort_keys=True,separators=(',',':')))
    else:
        for row in result['checks']:
            print(('PASS' if row['ok'] else 'FAIL')+': '+row['name'])
        print(json.dumps(result['physical_status'],sort_keys=True))
        print(result['verdict'])
        print('Successful exit certifies the finite checks, not physical Higgs protection.')
    return 1 if failed else 0


if __name__=='__main__':
    raise SystemExit(main())
