def d6():
    say('\n=== D6 the P-type singlet-fermion completion ===')
    # holomorphic couplings: y (F^c X_R) S + y^* (F X_L^*) S + (1/2) M_S S S, M_S real symmetric (P: S -> S^dag)
    # physical-regime proportions in O(1) units: w = 1, eps = w_L/w = 1e-3, y ~ 1, M_S ~ 30 (so M_S >> y w), m_D ~ 1e-4:
    # then type I (m_D^2/A), linear (eps m_D) and eps^2 A are all comparable, as at the physical point
    w, wL = 1.0, 1e-3
    eps = np.conj(wL) / w
    worst_id, worst_herm, worst_cancel, worst_omega, worst_s1_real, s1_cplx, worst_full = 0., 0., 0., 0., 0., [], 0.
    for t in range(300):
        y = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
        yr = rng.standard_normal((3, 3)) + 0j
        X = rng.standard_normal((3, 3))
        MS = 10.0 * (X + X.T) / 2 + 30.0 * np.eye(3) * np.sign(rng.standard_normal())
        mDW = (lambda A: (A + A.conj().T) / 2)(1e-4 * (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))))
        for yy, tag in ((y, 'complex'), (yr, 'real')):
            a = yy.conj() * np.conj(wL)          # nu-S coupling y^* times <X_L^*> (P-type)
            b = yy * w                           # nu^c-S coupling y times <X_R>
            M9 = np.block([[np.zeros((3, 3)), mDW, a], [mDW.T, np.zeros((3, 3)), b], [a.T, b.T, MS]])
            MSi = np.linalg.inv(MS)
            A = -w ** 2 * yy @ MSi @ yy.T
            Bm = -w ** 2 * yy.conj() @ MSi @ yy.T
            eff = np.block([[np.zeros((3, 3)), mDW], [mDW.T, np.zeros((3, 3))]]) - np.vstack([a, b]) @ MSi @ \
                np.hstack([a.T, b.T])
            d_id = max(np.max(np.abs(eff[3:, 3:] - A)) / np.max(np.abs(A)),
                       np.max(np.abs(eff[:3, 3:] - (mDW + eps * Bm))) / np.max(np.abs(eff[:3, 3:])),
                       np.max(np.abs(eff[:3, :3] - eps ** 2 * A.conj())) / np.max(np.abs(eff[:3, :3])))
            worst_id = max(worst_id, d_id)
            worst_herm = max(worst_herm, np.max(np.abs(Bm - Bm.conj().T)) / np.max(np.abs(Bm)))
            Ai = np.linalg.inv(A)
            # three singlets: B A^-1 B^T = A^* exactly (the eps^2 type-II piece cancels for every complex y)
            worst_cancel = max(worst_cancel, np.max(np.abs(Bm @ Ai @ Bm.T - A.conj())) / np.max(np.abs(A)))
            Om = yy.conj() @ np.linalg.inv(yy)
            worst_omega = max(worst_omega, np.max(np.abs(Bm @ Ai - Om)) / np.max(np.abs(Om)),
                              np.max(np.abs(Om @ Om.conj() - np.eye(3))))
            light = eff[:3, :3] - eff[:3, 3:] @ np.linalg.inv(eff[3:, 3:]) @ eff[:3, 3:].T
            formula = -mDW @ Ai @ mDW.T - eps * (mDW @ Om.T + Om @ mDW.T)
            worst_id = max(worst_id, np.max(np.abs(light - formula)) / np.max(np.abs(light)))
            s1 = -mDW @ Ai @ mDW.T - eps * (mDW + mDW.T)
            rel = np.max(np.abs(light - s1)) / np.max(np.abs(light))
            if tag == 'real':
                worst_s1_real = max(worst_s1_real, rel)
            else:
                s1_cplx.append(rel)
            if t < 20:
                ph = light_svals_mp(M9, 3, dps=80)
                worst_full = max(worst_full, float(np.max(np.abs(np.array(ph) - svals(light)) / svals(light))))
    say('  integrating S out exactly: M_cc = A = -w^2 y M_S^-1 y^T, M_Lc = m_D + eps B, M_LL = eps^2 A^*, and the light '
        'matrix = -m_D A^-1 m_D^T - eps (m_D Om^T + Om m_D^T), Om = y^* y^-1: max rel dev %.1e' % worst_id)
    say('  B = -w^2 y^* M_S^-1 y^T Hermitian: max |B - B^dag|/|B| %.1e' % worst_herm)
    say('  three singlets: B A^-1 B^T = A^* (the eps^2 type-II piece cancels for EVERY complex y): max rel dev %.1e'
        % worst_cancel)
    say('  B A^-1 = Om = y^* y^-1 with Om Om^* = 1: max dev %.1e' % worst_omega)
    say('  S1 form -m_D A^-1 m_D^T - eps (m_D + m_D^T) (Om = 1): real y max rel dev %.1e ; complex y min/median rel dev '
        '%.3f / %.3f' % (worst_s1_real, min(s1_cplx), float(np.median(s1_cplx))))
    say('  full 9x9 light singular values vs the light formula (20 draws): max rel dev %.1e (seesaw corrections)'
        % worst_full)

    # parameter counting: rank of (y, M_S) -> (A, B) for n_S singlets; GL(3,R) redundancy for n_S = 3
    def outputs(p, nS):
        ny = 3 * nS
        y = (p[:ny] + 1j * p[ny:2 * ny]).reshape(3, nS)
        ius = np.triu_indices(nS)
        MS = np.zeros((nS, nS))
        MS[ius] = p[2 * ny:]
        MS = MS + MS.T - np.diag(np.diag(MS))
        MSi = np.linalg.inv(MS)
        A = -y @ MSi @ y.T
        Bm = -y.conj() @ MSi @ y.T
        iu, iu1 = np.triu_indices(3), np.triu_indices(3, 1)
        return np.concatenate([A[iu].real, A[iu].imag, Bm[iu].real, Bm[iu1].imag])

    def jac(p, nS, nout=21):
        J = np.zeros((nout, len(p)))
        h = 1e-6
        for k in range(len(p)):
            e = np.zeros(len(p))
            e[k] = h
            J[:, k] = (outputs(p + e, nS)[:nout] - outputs(p - e, nS)[:nout]) / (2 * h)
        return J

    for nS in (3, 4, 5, 6):
        ranks, ranksA = [], []
        npar = 6 * nS + nS * (nS + 1) // 2
        for t in range(30):
            p = rng.standard_normal(npar)
            diag_idx = [k for k, (i, j) in enumerate(zip(*np.triu_indices(nS))) if i == j]
            p[6 * nS + np.array(diag_idx)] += 3.0
            s = np.linalg.svd(jac(p, nS), compute_uv=False)
            ranks.append(int(np.sum(s > 1e-7 * s[0])))
            sA = np.linalg.svd(jac(p, nS, 12), compute_uv=False)
            ranksA.append(int(np.sum(sA > 1e-7 * sA[0])))
        say('  n_S = %d singlets: %2d parameters ; rank of (y, M_S) -> (A, B): %s ; rank of -> A alone: %s ; fibre over A: %s'
            % (nS, npar, sorted(set(ranks)), sorted(set(ranksA)), sorted(set(r - ra for r, ra in zip(ranks, ranksA)))))
    # GL(3,R) redundancy: y -> y T, M_S -> T^T M_S T leaves A and B unchanged (not only T in O(3))
    y = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    X = rng.standard_normal((3, 3))
    MS = X + X.T + 5 * np.eye(3)
    T = rng.standard_normal((3, 3)) + 2 * np.eye(3)
    A0, B0 = -y @ np.linalg.inv(MS) @ y.T, -y.conj() @ np.linalg.inv(MS) @ y.T
    y2, MS2 = y @ T, T.T @ MS @ T
    A1, B1 = -y2 @ np.linalg.inv(MS2) @ y2.T, -y2.conj() @ np.linalg.inv(MS2) @ y2.T
    say('  GL(3,R) redundancy (T generic real, not orthogonal): |dA|/|A| %.1e, |dB|/|B| %.1e -> the light sector sees '
        '24 - 9 = 15 combinations, not 24 - 3 = 21' % (np.max(np.abs(A1 - A0)) / np.max(np.abs(A0)),
                                                       np.max(np.abs(B1 - B0)) / np.max(np.abs(B0))))
    # n_S = 4: the type-II piece no longer cancels
    y = rng.standard_normal((3, 4)) + 1j * rng.standard_normal((3, 4))
    X = rng.standard_normal((4, 4))
    MS = X + X.T + 6 * np.eye(4)
    A = -y @ np.linalg.inv(MS) @ y.T
    Bm = -y.conj() @ np.linalg.inv(MS) @ y.T
    say('  n_S = 4: |B A^-1 B^T - A^*|/|A| = %.3f (the eps^2 piece survives)'
        % (np.max(np.abs(Bm @ np.linalg.inv(A) @ Bm.T - A.conj())) / np.max(np.abs(A))))
    say('  C-type (same holomorphic y for nu^c-S and nu-S): B = A identically, Om = 1: S1 one-parameter card')


