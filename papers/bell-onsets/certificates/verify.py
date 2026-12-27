from pathlib import Path
import sys,subprocess,time,os
if not __debug__:
 raise SystemExit("Run without Python optimization so all assertions are enabled.")
start=time.perf_counter()
root=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
for name in ("higher","cholesky","ranktop","jets","crossjets","enclose","continuity","rigidity","branch","real_outer","real_branch","real_exact",
             "curvature/check","real/check","real/rational",
             "label/certify_diagonal","diag_interval","label/completion","label/branch"):
 if "/" not in name:name="main/"+name
 print("running",name,flush=True)
 record=(root/(name+".py")).resolve()
 args=["208102/100000","21/10","3","4","100"] if name.endswith("/rational") else []
 subprocess.run([sys.executable,"-s","-B",str(record),*args],check=True,cwd=record.parent)
 print(name,"passed after",round(time.perf_counter()-start,2),"seconds",flush=True)
print("PASS")
