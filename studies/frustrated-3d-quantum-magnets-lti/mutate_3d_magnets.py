#!/usr/bin/env python3
"""Exercise individual verifier gates after a positive integrity check."""
from collections import Counter
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent
v = type("Checker",(),runpy.run_path(str(ROOT/"verify_3d_magnets.py")))


def main():
    data = v.load()
    killed = Counter()
    log = {}
    variants = set()
    survivors = []

    def attack(key,category,witness,operation,reasons):
        label = key+"/"+category
        fingerprint = v.digest(v.packed(witness))
        v.check(label not in log and fingerprint not in variants,"repeated mutation")
        variants.add(fingerprint)
        try:
            operation()
        except v.Invalid as exc:
            reason = str(exc)
            if reason not in reasons:
                raise RuntimeError(label+" reached unexpected rejection "+reason) from exc
            killed[category] += 1
            log[label] = [fingerprint,reason]
            return
        survivors.append(label)

    for key,base in data.items():
        lat,ratio,name,*_ = v.CASES[key]
        upper = v.get_trial(key,base)
        args = v.inputs(lat,v.model(lat,ratio),name,base["proofs"][0])

        # Use full semantic verification on modified documents. Their outer
        # checksums cannot mask a semantic acceptance.
        def change(cat,path,value,*reasons):
            x = deepcopy(base)
            parent = x
            for field in path[:-1]:
                parent = parent[field]
            parent[path[-1]] = value
            v.check(x!=base or type(value) is bool,"unchanged")
            attack(key,cat,x,lambda:v.verify(key,x),reasons)

        pref = ["proofs",0]
        item = base["proofs"][0]
        change("period",["supercell",2],base["supercell"][2]+1,"supercell")
        change("spin",["spins"],"Pauli","model")
        field = "A" if lat=="pyro" else "J1"
        change("exchange sign",["couplings",field],"-1","couplings")
        if base["couplings"].get("J2","0")!="0":
            q = F(base["couplings"]["J2"])
            change("J2 sign",["couplings","J2"],str(-q),"couplings")
            js = dict(base["couplings"])
            js[field],js["J2"] = js["J2"],js[field]
            change("shell swap",["couplings"],js,"couplings")
        if lat=="pyro" and base["couplings"]["B"]!="1":
            change("breathing",["couplings","B"],"1","couplings")
        change("upper",["trial","upper"],str(upper-F(1,1000000)),"upper")
        if lat=="pyro":
            change("trial amplitude",["trial","amplitudes",0],base["trial"]["amplitudes"][0]+1,"ring spin")
        else:
            change("trial amplitude",["trial","t"],"2","trial")
        change("site alias",pref+["points",1],item["points"][0],"injective cluster")
        change("bad endpoint",pref+["terms",0,1],args[0],"pair")
        change("duplicate bond",pref+["terms",1],item["terms"][0],"pair")
        change("boolean",pref+["terms",0,0],False,"integer vector")
        change("noncanonical",pref+["terms",0,2],"2/4","rational form")
        change("weight",pref+["terms",0,2],str(F(item["terms"][0][2])+F(1,1000000)),"infinite cover")
        change("image weight",pref+["cover","image_weight"],"7/3","cover metadata")
        change("torus count",pref+["cover","bonds",field],1,"cover metadata")
        change("above trial",pref+["lower"],str(upper+F(1,1000000)),"sandwich")
        change("permutation",pref+["permutations",0],[0]*args[0],"permutation")
        # Alter a real pair of Fourier columns in the Gram gate.
        blocks = v.orbit_basis(args[0],args[3])
        first = blocks[0][1][0]
        other = next(col for _,cols in blocks for col in cols
                     if col!=first and col.keys()==first.keys()) if len(first)>1 else None
        if other is None:
            first,other = next((a,b) for a in blocks[0][1] if len(a)>1
                               for _,cols in blocks[1:] for b in cols if a.keys()==b.keys())
        col = [first,dict(other)]
        v.gram(col,2)
        col[1][next(iter(first))] *= -1
        attack(key,"nonorthogonal",[key,col],lambda:v.gram(col,2),("basis Gram",))
        if args[0]<=10:
            # A clean run ensures proof comparison is reached. At singular
            # controls the certified shift is exactly the local eigenvalue.
            v.verify(key,base)
            change("raise by 1e-6",pref+["lower"],str(args[2]+F(1,1000000)),
                   "negative pivot","nonzero null row")
            blocks = item["proof"]["blocks"]
            path = pref+["proof","blocks"]
            for kind in ("D","L"):
                i = next((i for i,b in enumerate(blocks) if b[kind]),None)
                if i is not None:
                    change(kind+" sign",path+[i,kind,-1],str(-F(blocks[i][kind][-1])),"proof "+kind)
            for kind in ("basis_sha256","ldl_sha256"):
                change(kind,path+[0,kind],"0"*64,"proof "+kind)
            change("wrong nullity",path+[0,"null"],blocks[0]["null"]+1,"proof null")
            change("omit block",path,blocks[:-1],"blocks")
            change("scale",pref+["proof","denominator"],item["proof"]["denominator"]+1,"denominator")

        raw = v.packed(base)
        for cat,s,reason in (("truncation",raw[:-2]+b"\n","malformed JSON"),
                             ("duplicate key",b'{"id":"forged",'+raw[1:]+b"\n","duplicate key"),
                             ("float",b'{"x":1.0,'+raw[1:]+b"\n","noninteger JSON number"),
                             ("NaN",b'{"x":NaN,'+raw[1:]+b"\n","noninteger JSON number")):
            attack(key,cat,s.decode("ascii"),lambda:v.parse(s),(reason,))

    # Exercise the singular-pivot condition even for a matrix with
    # nonnegative diagonal and a corrupt off-diagonal element.
    attack("ldl","null row",[[0,1],[1,2]],lambda:v.ldl([[0,1],[1,2]],1),("nonzero null row",))
    manifest = (ROOT/"SHA256SUMS").read_text(encoding="ascii")
    files = {n:(ROOT/n).read_bytes() for n in v.CERTS|v.FILES}
    for key in data:
        name = "certificates/"+key+".json"
        wrong = dict(files)
        wrong[name] += b" "
        attack(key,"file corruption",[name,"space"],lambda:v.integrity(manifest,wrong.__getitem__),("hash",))
        fake = manifest.replace(v.digest(files[name])+"  "+name,"0"*64+"  "+name)
        # Commit to the edit, independent of the R4 digest in the manifest.
        attack(key,"wrong checksum",[name,"zero hash"],lambda:v.integrity(fake,files.__getitem__),("hash",))
    for label,m,reason in (("duplicate",manifest+manifest,"manifest"),
                           ("missing",manifest.split("\n",1)[1],"incomplete manifest")):
        attack("seal",label,["manifest",label],lambda:v.integrity(m,files.__getitem__),(reason,))
    v.check(len(variants)>=150,"insufficient tests")
    return dict(status="failed" if survivors else "ok",attacks=len(variants),killed=sum(killed.values()),
                survivors=survivors,by_category=dict(killed),log_sha256=v.digest(v.packed(log)))


if __name__=="__main__":
    result = main()
    print(v.packed(result).decode("ascii"))
    sys.exit(1 if result["survivors"] else 0)
