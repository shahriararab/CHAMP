#!/usr/bin/env python3
"""Extract (sequence, 3-state DSSP) per PISCES chain from the cached mmCIFs.

Unlike propensity_from_dssp.py, which aggregates to (residue, state) counts, this
keeps the ORDER, so k-mers can be tied to the conformation they were observed in.
Same chain selection, same 8->3 reduction (H,G,I->H / E,B->E / rest->C).
"""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor, as_completed

B = os.path.dirname(os.path.abspath(__file__))
PISCES = os.path.join(B, "data", "pisces", "cullpdb_pc25_res1.8.txt")
CIF = os.path.join(B, "pdb_cache_cif")
AA20 = "ACDEFGHIKLMNPQRSTVWY"
MAP3 = {"H":"H","G":"H","I":"H","E":"E","B":"E","T":"C","S":"C","C":"C","-":"C","P":"C"}

def chains():
    out=[]
    for line in open(PISCES).read().splitlines()[1:]:
        f=line.split()
        if f: out.append((f[0][:4].upper(), f[0][4:]))
    return out

def one(job):
    pdb, ch = job
    p = os.path.join(CIF, pdb + ".cif")
    if not (os.path.exists(p) and os.path.getsize(p) > 0): return None
    if len(ch) != 1: return None                      # classic DSSP can't name it
    try:
        r = subprocess.run(["mkdssp","--output-format","dssp",p,"/dev/stdout"],
                           capture_output=True, text=True, timeout=300)
    except Exception: return None
    if r.returncode != 0: return None
    L = r.stdout.splitlines()
    try: s = next(i for i,l in enumerate(L) if l.startswith("  #  RESIDUE")) + 1
    except StopIteration: return None
    seq=[]; ss=[]
    for l in L[s:]:
        if len(l) < 17 or l[13] == "!": continue
        if l[11] != ch: continue
        aa = l[13]
        if aa.islower(): aa = "C"
        if aa not in AA20: continue
        seq.append(aa); ss.append(MAP3.get(l[16] if l[16].strip() else "-","C"))
    if len(seq) < 10: return None
    return "".join(seq), "".join(ss)

def main():
    jobs = chains()
    if len(sys.argv)>2: jobs = jobs[:int(sys.argv[2])]
    out = []
    done = 0
    with ThreadPoolExecutor(max_workers=10) as ex:
        futs = {ex.submit(one, j): j for j in jobs}
        for f in as_completed(futs):
            done += 1
            if done % 500 == 0: print("  %d/%d" % (done, len(jobs)), flush=True)
            v = f.result()
            if v: out.append(v)
    print("chains with DSSP: %d" % len(out), flush=True)
    json.dump(out, open(sys.argv[1], "w"))

if __name__=='__main__':
    main()
