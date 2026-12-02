# Referee, 19 Nov 2026. Arithmetic on the family counts (task 4b), read from ref_family_output.txt and
# ref_family2_output.txt. Run AFTER those: py -3.11 ref_rate.py > ref_rate_output.txt
import re
def grab(fn, tag):
    txt = open(fn).read(); i = txt.index(tag); seg = txt[i:i + 900]
    m = re.search(r'(?:all )?(\d+) solutions: fraction (?:with )?s13\^2 (?:in strict window|strict) ([\d.]+), s23\^2 (?:in strict window|strict) ([\d.]+), both ([\d.]+)', seg)
    return int(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4))
F = grab('ref_family_output.txt', 'SUMMARY F'); G = grab('ref_family_output.txt', 'SUMMARY G'); H = grab('ref_family2_output.txt', 'SUMMARY H (one zero')
print('normal ordering, exact solutions (r and s12^2 fitted), strict window = NuFIT 6.0 3-sigma ranges of s13^2 and s23^2')
tot = 0; exp = 0; hits = 0
for name, (n, f13, f23, fb) in (('F', F), ('G', G), ('H', H)):
    print('  family %s: %4d solutions; in s13^2 window %.4f; in s23^2 window %.4f; in both %.4f (= %d); product of marginals %.5f -> expected %.2f'
          % (name, n, f13, f23, fb, round(fb * n), f13 * f23, f13 * f23 * n))
    tot += n; exp += f13 * f23 * n; hits += round(fb * n)
print('  all: %d solutions, %d strict hit(s), %.2f expected if the two predictions were independent' % (tot, hits, exp))
for lab, rate in (('observed rate (1 hit, the ring texture itself)', hits / tot), ('rate from the product of marginals', exp / tot)):
    print('  %s: %.4f per solution -> chance that a texture with 6 solutions has at least one hit: %.3f' % (lab, rate, 1 - (1 - rate)**6))
print('  classes: F 22, G 6, H 47 = 75; with a strict hit: 1 (the ring texture) = %.3f of all classes' % (1 / 75))
