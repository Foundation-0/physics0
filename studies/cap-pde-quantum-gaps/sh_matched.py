"""Strict inclusion in the printed Day–Lessard–Mischaikow SH enclosure."""
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import pde_1d as p

FILE = p.DIRECTORY / 'dlm.json'
MU, WAVE = Q('0.6674701641462312'), Q(13,20)
# Figure 5.4, odd indices beginning at one. All other centers vanish.
OLD = list(map(Q, (
    '-3.359998711939212e-1', '4.824376413178060e-3', '-1.761066797314072e-5',
    '7.535865329757206e-8', '-2.790895103063484e-10', '9.411109491227775e-13',
    '-3.113936321690645e-15', '1.007016979585499e-17', '-3.200410295859874e-20',
    '1.003878817132397e-22', '-3.114244522738206e-25', '9.573156964813860e-28',
    '-2.920394630491221e-30')))
OLD_R = Q('3.373873850437415e-9')  # interval calculation following Theorem 5.3
TAIL = Q(1,500)
N = 50

def refine():
    # Start from a single cosine, independently of the printed answer.
    c = [0, -336*p.S//1000] + [0]*(N-1)
    for _ in range(6):
        f,h,d,s = p.terms(False,MU,Q(0),c,wave=WAVE)
        rows = [[p.nearest(p.jac(False,h,d,s,k,j)*p.S,s) for j in range(N+1)]
                + [-p.nearest(f.get(k,0)+p.integral(s*d(k))*x,s)] for k,x in enumerate(c)]
        c = [x+y for x,(y,) in zip(c,p.solve(rows,N+1),strict=True)]
    return c

def compare(cert):
    c = [Q(x,p.S) for x in cert['center_numerators']]
    r,w = Q(cert['r']),p.WEIGHT
    def ratio(k):
        prev = OLD[k//2] if k%2 and k<26 else 0
        err = abs((c[k] if k<=N else 0)-prev)+r/(w**k*(2 if k else 1))
        return err/(OLD_R if k<27 else TAIL/k**4)
    # For k>=200, k^4 / w^k decreases by a geometric factor bounded away from 1.
    p.require(N<200 and Q(201,200)**4<w,'tail ratio monotonicity')
    p.require(max(map(ratio,range(201)))<Q(1,5500),'strict box inclusion')

    # Uniqueness also in the entire original product box, in unweighted ell^1.
    # Convert finite-output column bounds using the maximum INPUT weight.
    # The high-output convolution bound already works in unweighted norm.
    R = Q(1,10**5)
    p.require(2*(53*OLD_R+2*TAIL/(3*26**3)) < R, 'box diameter')
    y = Q(cert['Y0'])
    z0 = w**N*Q(cert['Z0'])
    z1 = w**(3*N)*Q(cert['spill_upper']) + Q(cert['tail_inverse'])*Q(cert['kernel_upper'])
    z2 = w**N*Q(cert['inverse_upper'])*(3*sum(2*abs(x) for x in c)+3*R)
    poly,lip = p.check_radii(y,z0,z1,z2,R)
    return dict(old_r=str(OLD_R),old_tail_factor=str(TAIL),relative_width_cap='1/5500',
                unweighted_r=str(R),unweighted_p=str(poly),unweighted_kappa=str(lip))

def build():
    cert=p.enclose(False,MU,Q(0),refine(),wave=WAVE)
    cert['comparison']=compare(cert)
    return cert

def verify(mutations=False):
    cert=build()
    data=p.decode(FILE.read_text(encoding='ascii'))
    p.match(data,cert)
    if mutations:
        n=sum(p.must_fail(p.match,data,cert) for _ in p.perturb(data))
        p.match(data,cert)
        n+=p.must_fail(compare,{**cert,'r':str(OLD_R)})
        print('Matched SH rejected',n,'mutations')
    return [dict(kind='SH',case='dlm',quantity=k,value=v)
            for k,v in [(k,cert[k]) for k in ('Y0','Z0','Z1','Z2','r','p','kappa','tail_inverse')]
            +list(cert['comparison'].items())]

if __name__=='__main__':
    if sys.argv[1:]==['--generate']:
        FILE.write_text(json.dumps(build(),indent=2)+'\n',encoding='ascii')
    else:
        verify(True)
