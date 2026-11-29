"""Independent exact readback of the quadratic-field witness; no tolerance."""
from pathlib import Path
from itertools import combinations
import argparse,json
import numpy as np

SHAPES={'retained':(8326,18),'metric':(18,),'new_integer_heads':(32,16),'tail_coefficients':(2,),'radicand_num':(),'radicand_den':(),'new_norm_squared':(),'planes':(32,),'parameter':()}
def validate(data):
    if set(data)!=set(SHAPES): raise ValueError('fields')
    for k,shape in SHAPES.items():
        a=data[k]
        if a.shape!=shape or a.dtype.kind not in 'iu' or np.any(a>1000000) or (a.dtype.kind=='i' and np.any(a < -1000000)): raise ValueError('shape/integer/range '+k)
    if not np.array_equal(data['metric'],[1]*16+[2,6]): raise ValueError('metric')
    if not np.array_equal(data['tail_coefficients'],[3,-1]): raise ValueError('tail')
    for k,v in [('radicand_num',5591),('radicand_den',6),('new_norm_squared',180000),('parameter',97)]:
        if int(data[k])!=v: raise ValueError(k)
    if np.any(np.abs(data['retained'])>12) or np.any(np.abs(data['new_integer_heads'])>100): raise ValueError('coordinate range')
    for h,p in zip(data['new_integer_heads'],data['planes']):
        if int(p) not in (5185,10370,16660,33320) or any(abs(int(h[i]))!=(97 if int(p)>>i&1 else 100) for i in range(16)): raise ValueError('plane/head')
    return {k:v.astype(np.int64) for k,v in data.items()}

def sign(a,b):
    # sign(a+b*sqrt(5591/6)), using arbitrary-precision integer arithmetic.
    a,b=int(a),int(b)
    if b==0:return (a>0)-(a<0)
    if a==0:return (b>0)-(b<0)
    if (a>0)==(b>0):return (a>0)-(a<0)
    d=6*a*a-5591*b*b
    return 0 if d==0 else ((a>0)-(a<0)) if d>0 else ((b>0)-(b<0))
def pair(a,b,nn):
    return sign(a,b)<=0 or sign(6*(4*a*a-nn)+4*b*b*5591,48*a*b)<=0

def check(data):
    z=validate(data);x=z['retained'];h=z['new_integer_heads'];m=z['metric'];n=(x*x*m).sum(1)
    if not np.all(n>0) or not np.all((h*h).sum(1)*6+24*5591==180000*6):raise ValueError('norm')
    count=0
    for start in range(0,len(x),128):
        d=(x[start:start+128]*m)@x.T
        for j,c in enumerate(d):
            sl=slice(start+j+1,len(x));v=c[sl]
            if not np.all((v<=0)|(4*v*v<=n[start+j]*n[sl])): raise ValueError('old pair/duplicate')
            count+=len(v)
    for v in h:
        aa=x[:,:16]@v;bb=6*(x[:,16]-x[:,17])
        for a,b,nn in zip(aa,bb,n):
            if not pair(int(a),int(b),180000*int(nn)):raise ValueError('mixed pair/duplicate')
            count+=1
    for u,v in combinations(h,2):
        c=int(u@v)+4*5591
        if c>90000:raise ValueError('new pair/duplicate')
        count+=1
    # Exact rank lower bound by modular elimination. Ambient width gives upper bound18.
    mat=x.copy()%1009;rank=0
    for c in range(18):
        ids=np.flatnonzero(mat[rank:,c])
        if not len(ids):continue
        i=rank+int(ids[0]);mat[[rank,i]]=mat[[i,rank]]
        mat[rank]=mat[rank]*pow(int(mat[rank,c]),-1,1009)%1009
        for j in range(rank+1,len(mat)):
            if mat[j,c]: mat[j]=(mat[j]-mat[j,c]*mat[rank])%1009
        rank+=1
    if rank!=18 or count!=34923903:raise ValueError('rank/count')
    return dict(status='PASS',exact=True,count=8358,pairs=count,rank=rank,violations=0,distinct_normalized_rays=8358)

def controls(data):
    cases=[]
    for key,value in [('parameter',np.array(97.5)),('parameter',np.array(True)),('radicand_den',np.array(0)),('retained',data['retained'][:,:17]),('new_integer_heads',data['new_integer_heads'][:-1])]:
        z=dict(data);z[key]=value;cases.append(z)
    z=dict(data);z.pop('metric');cases.append(z)
    z=dict(data);z['retained']=z['retained'].copy();z['retained'][0]=z['retained'][1];cases.append(z)
    z=dict(data);z['new_integer_heads']=z['new_integer_heads'].copy();z['new_integer_heads'][0]=z['new_integer_heads'][4];cases.append(z)
    z=dict(data);z['metric']=z['metric'].copy();z['metric'][-1]=0;cases.append(z)
    for z in cases:
        try:check(z)
        except ValueError:continue
        raise AssertionError('accepted malformed control')
    return len(cases)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('witness',nargs='?',type=Path,default=Path(__file__).with_name('D18_nonflat_8358_exact.npz'));ap.add_argument('--controls',action='store_true');args=ap.parse_args()
    with np.load(args.witness,allow_pickle=False) as f:data={k:f[k] for k in f.files}
    result=check(data)
    if args.controls: result['malformed_rejected']=controls(data)
    print(json.dumps(result,allow_nan=False))
