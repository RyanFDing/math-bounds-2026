#!/usr/bin/env python3
"""Build tampered copies of the chi14 certificate in verify14/tests/<name>/.
Untouched centres files are symlinked to the originals (read only)."""
import os
import sys
import json
import copy
import lzma
import shutil
from fractions import Fraction

SRC = '/home/user/idea-loop/r12/records/chi14'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tests')


def load(n):
    with open(os.path.join(SRC, n)) as f:
        return json.load(f)


BASE = {n: load(n) for n in ('claim14.json', 'lattice14.json', 'dcert14.json', 'k12_holes.json')}


def centres_files():
    return [t['centres_file'] for t in BASE['k12_holes.json']['types'] if 'centres_file' in t]


def write_case(name, files, extra=None, checks='0,1,2,3,4', expect=''):
    d = os.path.join(OUT, name)
    if os.path.isdir(d):
        shutil.rmtree(d)
    os.makedirs(d)
    for n, obj in files.items():
        with open(os.path.join(d, n), 'w') as f:
            json.dump(obj, f)
    for cf in centres_files():
        p = os.path.join(d, cf)
        if extra and cf in extra:
            with lzma.open(p, 'wt') as f:
                f.write(extra[cf])
        elif os.path.exists(os.path.join(SRC, cf)):
            os.symlink(os.path.join(SRC, cf), p)
    with open(os.path.join(d, 'TEST.txt'), 'w') as f:
        f.write('checks=%s\nexpect=%s\n' % (checks, expect))


def fresh():
    return copy.deepcopy(BASE)


def fs(x):
    x = Fraction(x)
    return str(x.numerator) if x.denominator == 1 else '%d/%d' % (x.numerator, x.denominator)


def main():
    os.makedirs(OUT, exist_ok=True)
    have_simplex = all(os.path.exists(os.path.join(SRC, cf)) for cf in centres_files())

    # 1 perturbed gram entry (symmetric, in the K12 block of lattice14 and of dcert)
    b = fresh()
    for o in (b['lattice14.json'], b['dcert14.json']):
        o['gram'][0][1] = o['gram'][1][0] = '-1'
    write_case('01_gram_perturbed', b, checks='0,1', expect='1.3 K12 block mismatch')

    # 2 wrong colours
    b = fresh()
    b['claim14.json']['colours'] = 3720088
    b['lattice14.json']['colours'] = 3720088
    write_case('02_wrong_colours', b, checks='0,1', expect='1.7 / 0.0')

    # 3 sub with a row changed (lattice and dcert consistently)
    b = fresh()
    for o in (b['lattice14.json'], b['dcert14.json']):
        o['sub'][13] = [0] * 12 + [-1, 3]
    write_case('03_sub_row_changed', b, checks='0,1,3,4', expect='1.7 |det sub| != colours, 4.1 index')

    # 4 a removed certificate
    b = fresh()
    del b['dcert14.json']['certs'][len(b['dcert14.json']['certs']) // 2]
    write_case('04_cert_removed', b, checks='0,1,3,4', expect='4.3 completeness')

    # 5 a mu made negative
    b = fresh()
    c = b['dcert14.json']['certs'][7]
    c['mu'][0][1] = fs(-Fraction(c['mu'][0][1]))
    write_case('05_mu_negative', b, checks='0,1,3,4', expect='4.2 certificate validity')

    # 6 a (shallow) centre moved by 1/3 of a basis vector
    b = fresh()
    t = next(t for t in b['k12_holes.json']['types'] if t['name'] == 'shallow')
    t['centres'][5][0] += 1
    write_case('06_centre_moved', b, checks='0,1,2', expect='2.4 (i)')

    # 7 a deep centre duplicated modulo K12 (translate by a lattice vector, appended)
    b = fresh()
    t = next(t for t in b['k12_holes.json']['types'] if t['name'] == 'deep')
    z = list(t['centres'][3])
    z[0] += 3 * 2
    z[5] -= 3
    t['centres'].append(z)
    write_case('07_centre_duplicated', b, checks='0,1,2', expect='2.7 distinct mod K12 (and 2.8)')

    # 8 a shallow centre removed (volume sum must fail)
    b = fresh()
    t = next(t for t in b['k12_holes.json']['types'] if t['name'] == 'shallow')
    del t['centres'][10]
    write_case('08_shallow_centre_removed', b, checks='0,1,2', expect='2.8 volume sum')

    # 9 Lw lowered below U
    b = fresh()
    b['dcert14.json']['Lw'] = '149/10'
    b['claim14.json']['Lw'] = '149/10'
    write_case('09_Lw_below_U', b, checks='0,1,3,4', expect='3.2 Lw > U')

    # 10 cutoff too small ((sqrt 15.4 + sqrt 14.9)^2 ~ 60.596)
    b = fresh()
    b['dcert14.json']['cutoff'] = '60'
    b['claim14.json']['cutoff'] = '60'
    write_case('10_cutoff_too_small', b, checks='0,1,3,4', expect='3.3 cutoff')

    # 11 tau2 changed (claim + lattice tau2 field only)
    b = fresh()
    b['claim14.json']['tau2'] = '37/10'
    b['lattice14.json']['tau2'] = '37/10'
    write_case('11_tau2_changed', b, checks='0,1,3', expect='1.5 tau2 mismatch')

    # 12 a deep centre outside K12* (numerator +1 in first coordinate)
    b = fresh()
    t = next(t for t in b['k12_holes.json']['types'] if t['name'] == 'deep')
    t['centres'][0][0] += 1
    write_case('12_deep_centre_outside_dual', b, checks='0,1,2', expect='2.9 deep in K12* (and 2.4)')

    # 13 certificate v not in Gamma
    b = fresh()
    b['dcert14.json']['certs'][11]['v'][0] += 1
    write_case('13_cert_v_not_in_Gamma', b, checks='0,1,3,4', expect='4.2 v in Gamma')

    # 14 U lowered below the diameter bound U0
    b = fresh()
    b['dcert14.json']['U'] = '14'
    b['claim14.json']['U_used'] = '14'
    write_case('14_U_below_U0', b, checks='0,1,3', expect='3.1 U0 <= U')

    # 15 layer Gram changed (Schur complement no longer tau2*[[1,-1/2],[-1/2,1]])
    b = fresh()
    for o in (b['lattice14.json'], b['dcert14.json']):
        o['gram'][12][12] = fs(Fraction(o['gram'][12][12]) + Fraction(1, 100))
    write_case('15_layer_gram_changed', b, checks='0,1,4', expect='1.4 Schur complement, 4.0')

    # 16 deep r2 declared smaller (deep holes then have lattice points "strictly inside")
    b = fresh()
    t = next(t for t in b['k12_holes.json']['types'] if t['name'] == 'deep')
    t['r2'] = '5/2'
    write_case('16_deep_r2_wrong', b, checks='0,1,2', expect='2.4 (point counts / no exact points)')

    if have_simplex:
        # 17 one simplex centre removed (volume sum must fail)
        cf = centres_files()[0]
        with lzma.open(os.path.join(SRC, cf), 'rt') as f:
            lines = f.read().splitlines()
        del lines[len(lines) // 3]
        write_case('17_simplex_centre_removed', fresh(), extra={cf: '\n'.join(lines) + '\n'},
                   checks='0,1,2', expect='2.8 volume sum')
    else:
        print('simplex centres file(s) missing: test 17 not built', file=sys.stderr)
    print('built tests in', OUT)


if __name__ == '__main__':
    main()
