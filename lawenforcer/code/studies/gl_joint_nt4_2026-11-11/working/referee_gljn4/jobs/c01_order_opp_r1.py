# Referee job Q9 (post hoc, indicative): a reduced ORDER search at the opposite-sign point (the rule's opposite-sign
# direction, my completion, the amplitude solved at the tied K1's iteration-1 Majorana couplings; job a02 part C).
# The search code is job b02's, run on another source with the parity of the opposite-sign completion.
import pathlib, json, time
import rf4_lib as F4
t_wait = time.time()
while not (OUT / 'a02_construction_run1.json').exists():      # written by the other worker at the end of job a02
    if time.time() - t_wait > 3600:
        raise SystemExit('a02_construction_run1.json did not appear within an hour')
    time.sleep(10)
log(f'waited {time.time() - t_wait:.0f} s for job a02')
a02 = F4.load(OUT / 'a02_construction_run1.json')
c1 = a02['C']['it1 couplings of the tied K1']
CTX['order_source'] = dict(p=dict(HE.P134), b108=c1['b108'], y=c1['x'][1], s=c1['x'][2], f=c1['f'], sign=-1.0,
                           tag="opposite-sign rule point at the tied K1's iteration-1 couplings")
CTX['order_prefix'] = 'c01_order_opp'
CTX['order_reduced'] = True
try:
    code = (HERE / 'jobs' / 'b02_order_r1.py').read_text(encoding='utf-8')
    exec(compile(code, 'b02_order_r1.py (as c01)', 'exec'), globals())
finally:
    for k_ in ('order_source', 'order_prefix', 'order_reduced'):
        CTX.pop(k_, None)
