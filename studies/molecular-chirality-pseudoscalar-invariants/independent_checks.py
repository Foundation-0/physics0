"""Independent replay from coordinates, ordered triples and interpolation."""
import json
import sys
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod, lcm
from pathlib import Path


def check(condition, tag):
    if not condition:
        sys.exit('reject replay-' + tag)


def as_text(n):
    a,b = n.as_integer_ratio()
    return '%d/%d' % (a,b)


def parse(row):
    return tuple(map(F,row))


def fixtures():
    # Independent specifications include order, since weights travel with atoms.
    fixed = {
        'labelled': [(4,1,-1),(0,0,0),(-2,4,0),(-1,-2,5)],
        'irregular': [(0,0,0),(3,1,0),(0,4,1),(1,0,2)],
        'origin': [(1,1,0),(2,-1,3),(0,2,1),(-2,0,4)],
        'centroid': [(-2,-3,5),(-2,3,-5),(2,-3,-5),(2,3,5)],
        'triangle': [(1,2,0),(0,2,1),(-1,-4,-1)],
        'plane': [(2,1,0),(0,0,0),(-3,1,0),(0,-4,0)],
        'reflection': [(1,0,2),(1,0,-2),(0,3,0),(-2,-1,0)]}
    for length in [6,8,12]:
        helix = []
        for t in range(length):
            from math import comb
            terms = [2*comb(t,i)*(-11)**(t-i)*60**i*(-1)**(i//2) for i in range(t+1)]
            helix.append((F(sum(terms[::2]),61**t),F(sum(terms[1::2]),61**t),F(3*t,2)))
        fixed['helix%d'%length] = helix
        fixed['ribbon%d'%length] = [(t,1-2*(t%2),0) for t in range(length)]
    orbits = dict(zip(['123','124','125','half','wide','narrow','mixed'],
                       [(1,2,3),(1,2,4),(1,2,5),(F(1,2),1,F(3,2)),
                        (1,2,F(17,4)),(1,2,F(31,8)),(F(3,2),2,F(9,2))]))
    for label,(x,y,z) in orbits.items():
        fixed[label] = [p for i,j,k in [(x,y,z),(y,z,x),(z,x,y)]
                        for p in [(i,j,k),(i,-j,-k),(-i,j,-k),(-i,-j,k)]]
    return fixed,orbits


def volume(a,b,c):
    x,y,z = a
    i,j,k = b
    r,s,t = c
    return x*(j*t-k*s)+y*(k*r-i*t)+z*(i*s-j*r)


def scalars(X, marked):
    n = len(X)
    m = lcm(*(u.denominator for p in X for u in p))
    pts = [tuple(int(m*v) for v in p) for p in X]
    sums = list(map(sum,zip(*pts)))
    shifted = [(n*x-sums[0],n*y-sums[1],n*z-sums[2]) for x,y,z in pts]
    def gram(cloud):
        return [[x*a+y*b+z*c for a,b,c in cloud] for x,y,z in cloud]
    g,h = gram(pts),gram(shifted)
    speed = sum((g[i][i]+g[j][j]-2*g[i][j])**2 for i,j in combinations(range(n),2))
    seven = nine = high = 0
    # Combine the two opposite orderings of each pair with z held fixed.
    for i,j in combinations(range(n),2):
        for k in range(n):
            seven += volume(pts[i],pts[j],pts[k])*(g[j][k]-g[i][k])*g[k][k]
            a,b = h[i][k],h[j][k]
            term = volume(shifted[i],shifted[j],shifted[k])*a*b*(b-a)
            nine += term
            high -= term*a*b
    labelled = 0
    if marked:
        # Cauchy-Binet expansion, weights 1,2,4,7.
        for i,j,k in combinations(range(4),3):
            a,b,c = [(1,2,4,7)[s] for s in (i,j,k)]
            labelled += volume(shifted[i],shifted[j],shifted[k])*a*b*c*(b-a)*(c-a)*(c-b)
    return dict(seven=F(seven,m**7),nine=F(nine,(n*m)**9),
                thirteen=F(high,1152*(n*m)**13),weighted=F(labelled,(n*m)**3),
                velocity=F(speed,5*m**4))


def harmonic_values(l, v):
    # Explicit binomial expansion of the repeated transverse Laplacian.
    x,y,z = v
    from math import comb
    for c in [0,1]:
        for b in range(l-c+1):
            a = l-c-b
            total = 0
            for i in range(a//2+1):
                for j in range(b//2+1):
                    powers = (a-2*i,b-2*j,c+2*(i+j))
                    factor = F((-1)**(i+j)*comb(i+j,i)*factorial(a)*factorial(b),
                               prod(map(factorial,powers)))
                    total += factor*x**powers[0]*y**powers[1]*z**powers[2]
            yield total


def transforms(items):
    specs = [(1,0,0,0,1),(1,2,2,4,5),(1,4,4,4,7),(2,2,3,8,9),
             (2,2,16,19,25),(1,4,28,40,49),(1,4,12,80,81)]
    check(len(items) == len(specs), 'lifts')
    for entry,(a,b,c,d,s) in zip(items,specs):
        check(parse(entry['q']) == tuple(F(x,s) for x in (a,b,c,d)), 'spin')
        check(parse(entry['cayley']) == (F(b,a),F(c,a),F(d,a)), 'chart')
        scale = s*s
        mat = ((scale-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c)),
               (2*(b*c+a*d),scale-2*(b*b+d*d),2*(c*d-a*b)),
               (2*(b*d-a*c),2*(a*b+c*d),scale-2*(b*b+c*c)))
        check(volume(*mat) == scale**3 and entry['denominator'] == scale, 'orientation')
        def move(v, mat=mat, scale=scale):
            x,y,z = v
            return tuple(F(i*x+j*y+k*z,scale) for i,j,k in mat)
        check(list(map(parse,entry['R'])) == [tuple(F(i,scale) for i in r) for r in mat],
              'matrix')
        check(len(entry['D']) == 4, 'bands')
        for l,dmat in enumerate(entry['D'],1):
            rows = list(map(parse,dmat))
            check(len(rows) == 2*l+1 and all(len(row) == len(rows) for row in rows), 'shape')
            for x in range(l+1):
                for y in range(l+1-x):
                    p = (x,y,1)
                    h = list(harmonic_values(l,p))
                    expected = list(harmonic_values(l,move(p)))
                    check([sum(map(prod,zip(line,h))) for line in rows] == expected,
                          'interpolation')
        yield move


def dimensions(first):
    # Logarithmic derivative of the symmetric-algebra product.
    from collections import Counter
    deriv = [Counter() for _ in range(10)]
    for d in range(first,10):
        for spin in range(d,-1,-2):
            for m in range(-spin,spin+1):
                for j in range(1,10//d+1):
                    if j*d < 10:
                        deriv[j*d][m*j] += d
    series = [Counter({0:1})]
    for k in range(1,10):
        acc = Counter()
        for j in range(1,k+1):
            for u,r in deriv[j].items():
                for v,t in series[k-j].items():
                    acc[u+v] += r*t
        check(all(v%k == 0 for v in acc.values()), 'characters')
        series.append(Counter({m:v//k for m,v in acc.items()}))
    return [row[0]-row[1] for row in series]


def replay(doc):
    record = doc['exact']
    check(record['dimensions'] == list(map(dimensions,[1,2])), 'threshold')
    check(record['weights'] == [1,2,4,7], 'weights')
    check(len(record['pade']) == 2, 'approximants')
    for order,item in enumerate(record['pade'],1):
        p,q = parse(item['p']),parse(item['q'])
        check(q[0] == 1 and len(p) == len(q) == order+1, 'order')
        def term(t):
            return F(4**t*factorial(t)**2,factorial(2*t+1))
        for j in range(2*order+2):
            v = sum(q[i]*term(j-i) for i in range(min(j,order)+1))
            expected = (p+(0,)*order+(F(item['residual']),))[j]
            check(v == expected, 'series')
        check(q[1] < 0 and (order == 1 or 2*q[1]+3*q[2] < 0)
              and sum(b*F(3,4)**j for j,b in enumerate(q)) == F(item['minimum'])
              == [F(2,5),F(3,14)][order-1], 'denominator')
    motions = list(transforms(record['rotations']))
    frames,orbits = fixtures()
    check(frames.keys() == record['clouds'].keys() and orbits.keys() == record['factors'].keys(),
          'families')
    ties = separated = controls = tests = flips = components = 0
    rotation_error = mirror_leak = F(0)
    for name,coords in frames.items():
        entry = record['clouds'][name]
        check(list(map(parse,entry['points'])) == coords, 'coordinates')
        control = name in ('plane','reflection','triangle') or name.startswith('ribbon')
        channel = ('zero' if control else 'weighted' if name == 'labelled' else
                   'thirteen' if name in orbits else 'nine')
        check(entry['channel'] == channel, 'channel')
        values = []
        for side,sign in [('original',1),('mirror',-1)]:
            points = [tuple(sign*t for t in p) for p in coords]
            raw = scalars(points,channel == 'weighted')
            check({key:as_text(v) for key,v in raw.items()} == entry[side], 'scores')
            for idx,move in enumerate(motions):
                moved = scalars(list(map(move,points)),channel == 'weighted')
                rotation_error = max(rotation_error,
                                     max(abs(moved[k]-raw[k]) for k in raw))
                check(moved == raw, 'rotation')
                tests += 1
                if sign > 0:
                    for l,mat in enumerate(record['rotations'][idx]['D'],1):
                        hv = list(harmonic_values(l,points[0]))
                        got = [sum(map(prod,zip(parse(row),hv))) for row in mat]
                        check(got == list(harmonic_values(l,move(points[0]))), 'features')
                        components += len(got)
            values.append(raw)
        f,g = values
        check(all(f[k] == (g[k] if k == 'velocity' else -g[k]) for k in f), 'parity')
        mirror_leak = max(mirror_leak, abs(f['velocity'] - g['velocity']))
        if control:
            check(sum(abs(v) for k,v in f.items() if k != 'velocity') == 0, 'control')
            mirror_leak = max(mirror_leak,
                              max(abs(v) for k,v in f.items() if k != 'velocity'))
            controls += 1
        else:
            ties += int(f['velocity'] == g['velocity'])
            separated += int(f[channel]*g[channel] < 0)
        if name in orbits:
            a,b,c = orbits[name]
            sq = [u*u for u in (a,b,c)]
            P = sum(map(prod,combinations(sq,2)))
            U = sum(sq)**2-2*P
            v = a*b*c*volume((1,1,1),sq,[w*w for w in sq])
            measured = f['thirteen']/v
            printed = sum(sq)**2-6*P
            check(measured == sum(sq)**2-5*P and f['nine'] == 0, 'quartic')
            flip = int(measured*printed < 0)
            flips += flip
            check(record['factors'][name] == dict(abc=list(map(as_text,(a,b,c))),
                  U=as_text(U),P=as_text(P),prefactor=as_text(v),measured=as_text(measured),
                  printed=as_text(printed),opposite=flip), 'factor')
    left,right = (record['factors'][t] for t in ['123','124'])
    check((left['measured'],left['printed'],right['measured'],right['printed'])
          == ('-49/1','-98/1','21/1','-63/1') and F(record['determinant']) == 5145, 'sign')
    n = len(frames)-controls
    check(n == ties == separated == 14 and controls == 6 and flips == 4, 'counts')
    check(record['summary'] == dict(pairs=n, controls=controls, A_ties=ties,
          B_separated=separated, A_accuracy='1/2', B_rate='1/1', opposite=flips,
          trials=tests, components=components,
          rotation_error=as_text(rotation_error), mirror_leak=as_text(mirror_leak)), 'summary')
    print(f'independent pairs={n} ties={ties} separated={separated} controls={controls} '
          f'rotations={tests} components={components} flips={flips} anchor=+21/-63')


if __name__ == '__main__':
    source = Path(__file__).with_name('bio_chirality_certificates.json')
    replay(json.loads(source.read_bytes()))
