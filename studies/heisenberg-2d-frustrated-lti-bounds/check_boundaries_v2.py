"""Exact boundary conditions for the two certificate kinds. Run beside the verifier and certificates."""
import copy
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
patched = root
inputs = root/"probe_inputs"
env = dict(os.environ, CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
modes = {"base":["-I","-B"],"opt":["-I","-O","-B"],"warn":["-I","-B","-W","error"]}
small = json.loads((patched/"certificates/chain_J2_0p5_majumdar_ghosh_3site.json").read_bytes())
tile = json.loads((patched/"certificates/square_J2_0p5_upper_tile4x4.json").read_bytes())


def run(where,mode,p,expected,reason):
    cmd=[sys.executable,*modes[mode],str(where/"verify_heisenberg_lti.py"),"--jobs=1",str(p)]
    result=subprocess.run(cmd,env=env,text=True,capture_output=True,check=False)
    if result.returncode != expected or result.stderr or reason not in result.stdout:
        raise ValueError((p.name,result.returncode,result.stdout,result.stderr))
    status="accepted" if not expected else result.stdout.splitlines()[1].split(": ",1)[-1]
    print("patched",mode,p.stem,"exit",result.returncode,status)

required = {"wide_indefinite":"signed projection slot bound", "repeated_key":"repeated JSON key",
            "boolean_permutation":"permutation indices", "unknown_coupling":"upper couplings",
            "negative_tile":"tile"}
for mode in modes:
    for name,reason in required.items():
        run(patched,mode,inputs/(name+".json"),1,": "+reason+"\n")
    print("required",mode,"5/5 rejected")

def change(obj,keys,value):
    result=copy.deepcopy(obj)
    field=result
    for k in keys[:-1]:
        field=field[k]
    field[keys[-1]]=value
    return result

def extended(d):
    def test(name, obj, reason):
        p=d/(name+".json")
        p.write_text(obj if type(obj) is str else json.dumps(obj))
        run(patched,"base",p,1,": "+reason+"\n")
    test("extra_lower",dict(small,extra=1),"lower fields")
    test("extra_upper",dict(tile,extra=1),"upper fields")
    test("extra_lower_coupling",dict(small,couplings=dict(small["couplings"],J3=[0,1])),"lower couplings")
    test("missing_upper_coupling",dict(tile,couplings={"J1":[1,1]}),"upper couplings")
    c8=json.loads((patched/"certificates/chain_J2_0p0_aux_8site.json").read_bytes())
    test("missing_zero_J2",dict(c8,couplings={"J1":[1,1]}),"lower couplings")
    test("nested_repeat",json.dumps(small).replace('"J1":','"J1":[1,1],"J1":'),"repeated JSON key")
    for name,obj,keys,why in [
          ("nonidentity_index",small,["group",1,1],"permutation indices"),
          ("denominator",small,["denominator"],"bad denominator"),
          ("identity",small,["identity"],"bad denominator"),
          ("coordinate",small,["sites",1,0],"not lattice sites"),
          ("coefficient",small,["terms",0,0],"bad term"),
          ("pair",small,["terms",0,1,0,1],"bad pair"),
          ("lower_fraction",small,["e_lb",0],"bad rational"),
          ("upper_fraction",tile,["e_ub",1],"bad rational"),
          ("coupling",tile,["couplings","J1",0],"bad rational"),
          ("tile",tile,["tile",0],"tile"),
          ("amplitude",tile,["amplitudes",0,1],"state"),
          ("basis_state",tile,["amplitudes",0,0],"state")]:
        test("boolean_"+name,change(obj,keys,True),why)
    test("zero_width",dict(tile,tile=[0,4]),"tile")
    test("zero_height",dict(tile,tile=[4,0]),"tile")
    # The 8-site blocks need no packing after the energy shift.
    control=d/"unpacked_diagonal.json"
    control.write_text(json.dumps(dict(c8,e_lb=[-(1<<80),1])))
    run(patched,"base",control,0,"PASS ")
    star=json.loads((patched/"certificates/kagome_aux_star12.json").read_bytes())
    test("wide_diagonal",dict(star,e_lb=[-(1<<80),1]),"shifted entry bound")
    test("wide_denominator",dict(star,e_lb=[-(1<<79),(1<<80)+1]),"shifted entry bound")
    # Four single swaps contribute 400, and two disjoint products contribute 2a.
    wide=json.loads((inputs/"wide_indefinite.json").read_bytes())
    for offset,reason in [(0,"signed projection slot bound"),(-1,"negative diagonal entry")]:
        a=(1<<62)-200+offset
        wide['terms'][-2][0]=a
        wide['terms'][-1][0]=-a
        test("at_limit" if offset==0 else "below_limit",wide,reason)
    run(patched,"base",inputs/"finite_indefinite.json",1,": negative diagonal entry\n")
with TemporaryDirectory() as scratch:
    extended(Path(scratch))
print("PASS all boundary conditions")
