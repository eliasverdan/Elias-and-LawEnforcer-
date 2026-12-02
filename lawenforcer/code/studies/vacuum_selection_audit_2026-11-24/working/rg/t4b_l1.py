src = open('t4b.py').read()
exec(src[:src.index("VER = [")])
KEY = [('P9', -1), ('P6', +1), ('P8', -1), ('P7', +1), ('P5', +1), ('P5', -1), ('P12', -1), ('P13', -1)]
f0 = pattern('D', 0.3)
for Lb, lam in [(1e16, 1.0)]:
    print("=== Lambda_b=%.3e lamN=%g (pattern D f=0.3) library-based (upper bound on |eps_crit|)" % (Lb, lam), flush=True)
    for tag, sign in KEY:
        k = [kk for kk in PERT if kk.split()[0] == tag][0]; cP = PERT[k]
        o = crit(Lb, lam, f0, cP, sign, tag == 'P9')
        if o['hi'] is None: print("  %-45s sign %+d: %s" % (k, sign, o['note']), flush=True)
        else: print("  %-45s sign %+d: |eps_crit|/lamN in [%.4f, %.4f]  cause: %s / %s  %s" % (k, sign, o['lo'], o['hi'], o['why'], o['who'], o.get('desc', '')), flush=True)
print("DONE")
