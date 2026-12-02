"""Standalone C-kernel reproduction; does not execute MATLAB or either MEX.

Requires existing original.so and patched.so in this directory.  The two
libraries are compiled from original and patched L-BFGS-B-C numerical code.
Every bound, objective, start, and scalar stopping parameter is identical.
Only the initial content of one native workspace double is varied.
"""
import ctypes as c
import json
import argparse
from pathlib import Path
import numpy as np

L=c.c_long
D=c.c_double
LP=c.POINTER(L)
DP=c.POINTER(D)
I=np.int64 if c.sizeof(L)==8 else np.int32
N=12
M=5
Q=np.diag(np.arange(1,N+1,dtype=float))+0.1*np.ones((N,N))
b=np.sin(np.arange(1,N+1,dtype=float))
x0=np.arange(1,N+1,dtype=float)/N+1

def run(library, workspace_value):
    fn=c.CDLL(str(Path(library).resolve())).setulb
    fn.argtypes=[LP,LP,DP,DP,DP,LP,DP,DP,DP,DP,DP,LP,LP,LP,LP,LP,LP,DP]
    n=L(N);m=L(M);task=L(1);iprint=L(-1);csave=L(1)
    f=D(0);factr=D(0);pgtol=D(0)
    x=x0.copy();lower=np.zeros(N);upper=np.full(N,np.inf)
    nbd=np.ones(N,dtype=I);g=np.zeros(N)
    wa=np.zeros((2*M+5)*N+11*M*M+8*M)
    wa[350]=workspace_value
    iwa=np.zeros(3*N,dtype=I)
    lsave=np.zeros(4,dtype=I);isave=np.zeros(44,dtype=I)
    dsave=np.zeros(29)
    trace=[];accepted=0
    for call in range(1,2001):
        fn(c.byref(n),c.byref(m),x.ctypes.data_as(DP),lower.ctypes.data_as(DP),
           upper.ctypes.data_as(DP),nbd.ctypes.data_as(LP),c.byref(f),
           g.ctypes.data_as(DP),c.byref(factr),c.byref(pgtol),wa.ctypes.data_as(DP),
           iwa.ctypes.data_as(LP),c.byref(task),c.byref(iprint),c.byref(csave),
           lsave.ctypes.data_as(LP),isave.ctypes.data_as(LP),dsave.ctypes.data_as(DP))
        trace.append((task.value,x.copy(),f.value))
        if 10<=task.value<=15:
            f.value=float(0.5*x@Q@x+b@x)
            g[:]=Q@x+b
        elif task.value==2:
            accepted+=1
            if accepted==15:break
        else:break
    return trace, {'accepted_steps':accepted,'native_calls':call,'task':task.value,
                   'F':f.value,'x':x.tolist()}

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--original',default=str(Path(__file__).parent/'original.so'))
parser.add_argument('--patched',default=str(Path(__file__).parent/'patched.so'))
args=parser.parse_args()
zero,zstats=run(args.original,0)
dirty,dstats=run(args.original,1.8807072691783908)
hook,hstats=run(args.patched,0)
assert len(zero)==len(hook)
assert all(a[0]==z[0] and a[2]==z[2] and np.array_equal(a[1],z[1])
           for a,z in zip(zero,hook))
first=next(i for i,(a,z) in enumerate(zip(zero,dirty),1)
           if a[0]!=z[0] or not np.array_equal(a[1],z[1]))
assert first==6
# Independent constrained optimum: solve only the six coordinates whose
# optimal values are positive, then check the full quadratic KKT system.
# Q is positive definite (positive diagonal plus a positive semidefinite
# rank-one matrix), so these KKT conditions identify its unique optimum.
active=np.array([3,4,5,9,10,11])
xstar=np.zeros(N)
xstar[active]=np.linalg.solve(Q[np.ix_(active,active)],-b[active])
gstar=Q@xstar+b
assert np.all(xstar>=0) and np.min(gstar)>=-1e-14
assert np.linalg.norm(np.minimum(xstar,gstar))<1e-14
fstar=float(0.5*xstar@Q@xstar+b@xstar)
for result in [zstats,hstats,dstats]:
    final=np.array(result['x'])
    result['distance_to_unique_optimum']=float(np.linalg.norm(final-xstar))
    result['objective_gap_to_unique_optimum']=float(result['F']-fstar)
    result['projected_gradient_norm']=float(np.linalg.norm(np.minimum(final,Q@final+b)))
    assert result['distance_to_unique_optimum']<1e-6
    assert abs(result['objective_gap_to_unique_optimum'])<1e-12
    assert result['projected_gradient_norm']<1e-6
summary={
    'scope':'Standalone original/patched C kernels; MATLAB MEX was not executed',
    'all_inputs_except_workspace_identical':True,
    'workspace_double_index_zero_based':350,
    'workspace_double_index_fortran':351,
    'workspace_value':1.8807072691783908,
    'partition':'snd(6,6), m=5, leading dimension=10',
    'original_vs_patched_zero_initialized_bitwise_equal':True,
    'independent_spd_optimum_sanity_passed':True,
    'unique_optimum_objective':fstar,
    'first_divergent_native_call':first,
    'first_divergent_x_max_abs':float(np.max(np.abs(zero[first-1][1]-dirty[first-1][1]))),
    'final_relative_x_error':float(np.linalg.norm(np.array(zstats['x'])-np.array(dstats['x']))/max(1,np.linalg.norm(zstats['x']))),
    'zero_initialized':zstats,
    'one_dirty_double':dstats,
}
print(json.dumps(summary,indent=2))
