"""Optional parallel check. Every one of the 496 boxes must pass."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import run,STDOUT,PIPE
import os
import sys

def check(i):
    result=run([str(program),str(i)],stdout=PIPE,stderr=STDOUT,text=True)
    line=result.stdout.split()
    if result.returncode or len(line)!=6 or line[:2]!=['PASS',str(i)]:
        print('FAIL',i,result.returncode,result.stdout.strip(),flush=True)
        return None
    counts=list(map(int,line[2:]))
    if not (counts[0]>0 and min(counts)>=0):
        raise ValueError((i,counts))
    print(' '.join(line),flush=True)
    return counts

if __name__=='__main__':
    program=(Path(sys.argv[1]) if len(sys.argv)>1 else
             Path(__file__).resolve().parent/('asym.exe' if os.name=='nt' else 'asym')).resolve(strict=True)
    workers=int(sys.argv[2]) if len(sys.argv)>2 else 4
    # Scheduling only. Priority goes to the regions with the largest relaxations.
    order=[10,9,11,8,12,7,13,6,14,5,15,4,16,3,17,2,18,1]+list(range(19,32))
    ids=[16*(y-1)+r for r in [2,3,0,1,6,7,4,5,10,11,8,9,14,15,12,13] for y in order]
    if sorted(ids)!=list(range(496)): raise ValueError('incomplete schedule')
    with ThreadPoolExecutor(max_workers=workers) as pool:
        runs=list(pool.map(check,ids))
    if any(v is None for v in runs): raise ValueError('one or more boxes unresolved')
    print("ALL 496 BOXES CERTIFIED, evaluations %d, direct %d, dual %d, depth %d" %
          tuple(func(row) for func,row in zip((sum,sum,sum,max),zip(*runs))))
