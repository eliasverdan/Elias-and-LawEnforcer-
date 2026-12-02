"""ref_consts_check.py -- referee check 0: (a) my transcribed constants against the record's modules; (b) my own
functions (light inputs, reconstruction, heavy basis, K, eps, P_F closed form) against the record's at K0 fits; (c) my
frame (Lambda_b band, scalar floor, m3max, w) against the frame GL-NT stored in its output files."""
import sys
import json
import math
import time
sys.dont_write_bytecode = True
import ref_lib as L          # noqa: E402
import ref_record            # noqa: E402

np = L.np
out = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    out.append(s)


B, S = ref_record.load()
say('ref_consts_check.py', time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
# (a) constants
pairs = [('MR0', L.MR0, B.IN['mR']), ('W0', L.W0, B.IN['w']), ('ETA', L.ETA_RUN, B.IN['eta']),
         ('ETA_OBS', L.ETA_OBS, B.ETA_OBS), ('R_THR', L.R_THR, B.R_THR), ('CONV', L.CONV, B.CONV),
         ('V_EW', L.V_EW, B.V_EW), ('M_STAR', L.M_STAR, B.M_STAR), ('T_SPH', L.T_SPH, B.T_SPH),
         ('REG_U', L.REG_U, B.REG_U), ('REG_2F', L.REG_2F, B.REG_2F), ('BAND', L.BAND, B.BAND),
         ('VT_LO', L.VT_LO0, B.VT_LO), ('VT_HI', L.VT_HI0, B.VT_HI), ('ZMAX', L.ZMAX, B.ZMAX_STAGE),
         ('LAMBDA_U', L.LAMBDA_U, S.LAMBDA_U), ('MBAR_PL', L.MBAR_PL, S.MBAR_PL), ('K_MULT', L.K_MULT, S.K_MULT),
         ('D_ADD', L.D_ADD, S.DELTA_ADD), ('HIER', L.HIER, B.HIER), ('HIER_HEAVY', L.HIER_HEAVY, B.HIER_HEAVY),
         ('REL_FRAC', L.REL_FRAC, B.REL_FRAC), ('DL2_MAX', L.DL2_MAX, B.DL2_MAX)]
bad = [(n, a, b) for n, a, b in pairs if a != b]
say('(a) constants: %d compared, mismatches: %s' % (len(pairs), bad))
say('    MD equal: %s; C3 equal: %s; C2 equal: %s; OSC NO equal: %s; CKM equal: %s'
    % (np.array_equal(L.DMASS, B.IN['MD']), np.array_equal(L.C3, B.C3), np.array_equal(L.C2, B.C2),
       L.OSC == B.OSC['NO'], L.CKMP == B.CKM_PARAMS))

# (b) functions at K0 fits (GL-NT's stored chart points, physical parameters)
dev = dict(mhat=0.0, V=0.0, M=0.0, K=0.0, eps=0.0, Tb=0.0, Ls=0.0, recon=0.0)
n = 0
for j in (0, 7, 10):
    d = json.loads((L.GLNT / 'k0_out' / ('k0_job_%02d_run1.json' % j)).read_text(encoding='utf-8'))
    k = d['frame']['k']
    w = k * L.W0
    fits = [e for e in d['exact'] if e['fit']][:4]
    for e in fits:
        mh, U, m, V = L.light_inputs(e['ml'], e['rho'], e['sigma'], e['s23'], e['delta'], e['rhoL'], e['sigmaL'])
        mhB, UB, mB = B.mhat_batch('NO', np.array([e['ml']]), np.array([e['rho']]), np.array([e['sigma']]),
                                   np.array([e['s23']]), np.array([e['delta']]), B.OSC['NO'], B.IN['eta'])
        VB = B.ckm() @ B.phase_diag(np.array([e['rhoL']]), np.array([e['sigmaL']]))
        dev['mhat'] = max(dev['mhat'], float(np.max(np.abs(mh - mhB[0])) / np.max(np.abs(mh))))
        dev['V'] = max(dev['V'], float(np.max(np.abs(V - VB[0]))))
        bits = tuple(e['bits'])
        R = L.reconstruct(mh, V, e['vt'], w, bits)
        dev['recon'] = max(dev['recon'], R['mhat_dev'])
        G, ok, vt, cm = B.reconstruct_mp(mhB[0], VB[0], B.IN['MD'], ('fixed', e['vt']), w, bits)
        Mb, mDpb, Gd = B.heavy_basis_mp(G, VB[0], B.IN['MD'], w)
        dev['M'] = max(dev['M'], float(np.max(np.abs(R['M'] / Mb - 1))))
        Kb = B.K_batch(mDpb[None], Mb[None])[0]
        dev['K'] = max(dev['K'], float(np.max(np.abs(R['K'] / Kb - 1))))
        hb = mDpb / B.V_EW
        mII = e['vt'] * Gd.conj()
        e1b, e2b = B.eps_parts(hb[None], Mb[None], mII[None])
        MDc = 1.38 * k * L.MR0
        totb = B.eps_total(e1b, e2b, Mb[None], B.gauge_dilution(hb[None], Mb[None]), MDc)[0]
        e1, e2, tot = L.eps_flav(R['h'], R['M'], e['vt'] * np.conj(R['G']), MDc)
        sc = np.max(np.abs(totb))
        dev['eps'] = max(dev['eps'], float(np.max(np.abs(tot - totb)) / sc))
        pq = L.pf_quantities(R, w)
        Tbb, sb, Lsb, Mcb = S.closed_shares(Gd[None], S.dirac(VB[0], B.IN['MD'])[None], w)
        dev['Tb'] = max(dev['Tb'], abs(pq['Tb'] / float(Tbb[0]) - 1), abs(pq['Tb_trace'] / pq['Tb'] - 1))
        dev['Ls'] = max(dev['Ls'], abs(pq['Ls'] / float(Lsb[0]) - 1))
        n += 1
say('(b) %d K0 fits (jobs 0, 7, 10): worst relative deviations mine vs record: %s' % (n, json.dumps(dev)))

# (c) frame
say('(c) frame: FLOOR (own reader) = %.7f over %d window points; GL-W rows %d' % (L.FLOOR, len(L.FLOORS),
                                                                                 len(L.WROWS)))
for j in range(0, 12, 2):
    d = json.loads((L.GLNT / 'k0_out' / ('k0_job_%02d_run1.json' % j)).read_text(encoding='utf-8'))
    fr = d['frame']
    k = fr['k']
    lb = L.lb_band(k)
    lbg = L.lb_band(k, 'log')
    say('    k %.4f: Lambda_b [%.6e, %.6e] (%d rows; log interp [%.6e, %.6e]) vs GL-NT %s ; m3max %.6e vs %.6e ; '
        'w %.6e vs %.6e ; MD band [%.6e, %.6e] vs %s ; VT %s'
        % (k, lb[0], lb[1], lb[2], lbg[0], lbg[1], fr['Lambda_beta'], L.m3max(k), fr['cap_value'], k * L.W0,
           fr['w'], L.FLOOR * k * L.MR0, 3 * k * L.MR0, fr['MD_band'], fr['VT']))
(L.HERE / 'ref_consts_check_output.txt').write_text('\n'.join(out) + '\n', encoding='utf-8')
