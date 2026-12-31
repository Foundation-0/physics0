"""assemble the standalone verifier: first-principles part taken over from the verifier of PR #33, model part new"""
src=open('../doped-2d-hubbard-u8-n78-exact-bound/verify_hubbard_doped_beat_han.py').read()
def cut(a,b): i=src.index(a);return src[i:src.index(b,i)]
group=cut('# ------------------------------------------------------------------------------------------------ point group and irreps','# --------------------------------------------------------------------------- first principles')
car=cut('# --------------------------------------------------------------------------- first principles','# ------------------------------------------------------------------------------------------------------------- certificate')
car=car.replace("    group = NUMBERING\n    irrep = IRREP\n","    group = NUMBERING\n    irrep = IRREP\n    shells = (((1, 0), (0, 1)), ((1, 1), (1, -1)))     # bonds per site: nearest neighbours (t), diagonal neighbours (t')\n    signs = (-1, -1)        # both hopping terms enter the Hamiltonian with a minus sign\n    repulsion = 1\n")
new=open('search/ver_model.py').read()
head,tail=new.split('#@@SPLIT@@\n')
out=head+group+car+tail
open('verify_cuprate_ttprime_hubbard.py','w').write(out)
