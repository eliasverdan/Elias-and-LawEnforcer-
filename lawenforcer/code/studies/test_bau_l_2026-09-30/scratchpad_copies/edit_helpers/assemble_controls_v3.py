"""Assemble baul_controls.py (round-1 fixes) from the current file and the new parts."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib

here = pathlib.Path(__file__).resolve().parent
p = pathlib.Path(str(_REPO / "code/scripts/baul_controls.py"))
s = p.read_text(encoding='utf-8')


def cut(a, b):
    i = s.index(a)
    j = s.index(b, i)
    return s[i:j]


header_old = s[:s.index('# ' + '-' * 109 + ' C1')]
c1_block = cut('# ' + '-' * 109 + ' C1', '# ' + '-' * 109 + ' C2')
c2_block = cut('# ' + '-' * 109 + ' C2', '# ' + '-' * 109 + ' C3')
c4_block = cut('# ' + '-' * 109 + ' C4', '# ' + '-' * 109 + ' C5')

header = header_old.replace(
    '"""baul_controls.py -- controls C0-C5 of Test BAU-L (protocol SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md,\n'
    'sec. 4).  Run first: python baul_controls.py --run N (pre-freeze development: BAUL_DRY=1, output in\n'
    'SR/notes/test_bau_l_2026-09-30/dry/).  Synthetic inputs only, except C4, which re-evaluates recorded Test BAU run-1 points\n'
    'with the frozen M_Delta band and chart (it reproduces recorded numbers and computes no doublet quantity)."""',
    '"""baul_controls.py -- controls C0-C5 of Test BAU-L (protocol SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md,\n'
    'sec. 4).  Run first: python baul_controls.py --run N (pre-freeze development: BAUL_DRY=1, output in\n'
    'SR/notes/test_bau_l_2026-09-30/dry/).  Synthetic or unit-free inputs only, except C4, which re-evaluates recorded Test\n'
    'BAU run-1 points with the frozen M_Delta band and chart (it reproduces recorded numbers and computes no doublet\n'
    'quantity)."""')
assert header != header_old
header = header.replace("""    "IN['cap']": (223, 1552, 1606),
}""", """    "IN['cap']": (223, 1552, 1606),
    'vt_chart(': (601, 1525),
    '_vt_mp(': (622, 656),
}""")

# C1: add (d)
c1_block = c1_block.replace("""    out['c'] = dict(pass_=bool(okc), rephasing=w_rep, conjugation=w_conj, tadpole_im=tp_im, tadpole_positive=bool(tp_pos),
                    spontaneous_complex=sp_cplx)
    return dict(pass_=all(v['pass_'] for v in out.values()), parts=out)""",
                            """    out['c'] = dict(pass_=bool(okc), rephasing=w_rep, conjugation=w_conj, tadpole_im=tp_im, tadpole_positive=bool(tp_pos),
                    spontaneous_complex=sp_cplx)
    say('C1 (a)-(c) check the block algebra, the charts of the sign and the tadpole GIVEN the declared relations (c_L = '
        'c_R^* e^{2 i beta}, mu e^{-i beta} real); (d) checks the two discrete properties behind them')
    out['d'] = c1d()
    return dict(pass_=all(v['pass_'] for v in out.values()), parts=out)""")
assert "out['d'] = c1d()" in c1_block

# C2 (d): a sanity run
c2_block = c2_block.replace("""    # (d) Test BAU's K3 with the doublet overrides installed""",
                            """    # (d) sanity run: Test BAU's K3 with the doublet overrides installed (K3 uses none of the overridden names)""")
c2_block = c2_block.replace("""    say('C2 (d) Test BAU K3 (asymmetries, f_AK, dilution) with the overrides installed -> %s'
        % ('PASS' if k3['pass_'] else 'FAIL'))""",
                            """    say('C2 (d) sanity run: Test BAU K3 (asymmetries, f_AK, dilution) with the overrides installed; K3 uses none of the '
        'overridden names, so this only shows that installing them breaks nothing -> %s' % ('PASS' if k3['pass_'] else 'FAIL'))""")
c2_block = c2_block.replace("""    say('C2 (c) static audit of bau_common.py (pinned): the lines mentioning M_DELTA, MDelta, eps_total(, f_ak(, VT_HI and '
        "IN['cap'] are exactly the expected ones %s -> %s" % (found, 'PASS' if okc else 'FAIL'))""",
                            """    say('C2 (c) static audit of bau_common.py (pinned): the lines mentioning M_DELTA, MDelta, eps_total(, f_ak(, VT_HI, '
        "IN['cap'], vt_chart( and _vt_mp( are exactly the expected ones %s -> %s" % (found, 'PASS' if okc else 'FAIL'))""")
assert 'sanity run' in c2_block and 'vt_chart(' in c2_block

parts = (here / 'new_controls_parts.py').read_text(encoding='utf-8')
c1d_part = parts[:parts.index('# ' + '-' * 109 + ' C3')]
c3_part = parts[parts.index('# ' + '-' * 109 + ' C3'):parts.index('# ' + '-' * 109 + ' C5 (b)')]
c5b_part = parts[parts.index('# ' + '-' * 109 + ' C5 (b)'):]
c5_main = (here / 'new_c5.py').read_text(encoding='utf-8')

new = header + c1d_part + c1_block + c2_block + c3_part + c4_block + c5b_part + '\n\n' + c5_main
p.write_bytes(new.encode('utf-8'))
print('assembled', len(new))
