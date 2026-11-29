"""Literal D18 decoder and interval proof from kissing_D17_D18_D20_research."""
import numpy as np

def objects():
    bitplanes=[sum(((i>>j)&1)<<i for i in range(16)) for j in range(4)]
    aff=np.array([sum(0 for _ in [])],np.uint32)
    aa=[0]
    for b in [65535]+bitplanes:aa += [x^b for x in aa]
    aff=np.array(aa,np.uint32)
    mons=[bitplanes[i]&bitplanes[j] for i in range(4) for j in range(i+1,4)]
    forms=[]
    for m in range(64):
        w=0
        for k,v in enumerate(mons):
            if (m>>k)&1:w^=v
        forms.append(w)
    forms=np.array(forms,np.uint32)
    def signs(words):return 1-2*((words[:,None]>>np.arange(16))&1).astype(np.int8)
    words=(forms[:,None]^aff[None,:]);Q=signs(words.reshape(-1)).reshape(64,32,16)
    equ=[]
    for i in range(16):
      for j in range(i):
       for s in (1,-1):
        for t in (1,-1):
         x=np.zeros(16,np.int8);x[i]=2*s;x[j]=2*t;equ.append(x)
    octads=[int(w) for w in aff if int(w).bit_count()==8]
    for o in octads:
        ix=[i for i in range(16) if (o>>i)&1]
        for m in range(256):
            if m.bit_count()%2!=1:continue
            x=np.zeros(16,np.int8);x[ix]=1-2*((m>>np.arange(8))&1);equ.append(x)
    shoulders={}
    for f in range(64):
        ss=[]
        for o in words[f]:
            if int(o).bit_count()!=6:continue
            ix=[i for i in range(16) if (int(o)>>i)&1]
            for m in range(64):
                if m.bit_count()%2!=0:continue
                x=np.zeros(16,np.int8);x[ix]=1-2*((m>>np.arange(6))&1);ss.append(x)
        if ss:shoulders[f]=np.array(ss,np.int8)
    return aff,forms,words,Q,np.array(equ,np.int8),octads,shoulders

def controls18():
    aff,forms,words,Q,equ,octads,S=objects()
    tail=np.array([[2,0],[1,1],[-1,1],[-2,0],[-1,-1],[1,-1]],np.int64)
    et=np.array([[3,1],[0,2],[-3,1],[-3,-1],[0,-2],[3,-1]],np.int64)
    ff=[12,22,27,39,41,53]
    gg=[[6,8,20,27,58],[2,12,16,31,41],[5,10,25,38,60],[1,14,34,47,56],[11,17,28,32,61],[21,24,36,42,57]]
    chunks=[np.pad(equ.astype(np.int64)*6,((0,0),(0,2))),np.hstack([np.zeros((6,16),np.int64),tail*6])]
    for j,f in enumerate(ff):chunks.append(np.hstack([S[f].astype(np.int64)*6,np.tile(tail[j]*3,(512,1))]))
    for j,gs in enumerate(gg):chunks.append(np.hstack([Q[gs].reshape(-1,16).astype(np.int64)*6,np.tile(et[j]*2,(160,1))]))
    x18=np.vstack(chunks);m18=np.array([1]*16+[2,6],np.int64)
    return x18,m18,Q

def signq(a:int,b:int,num:int,den:int=1)->int:
    """Exact sign of a+b*sqrt(num/den), with num,den positive integers."""
    a=int(a);b=int(b);num=int(num);den=int(den)
    if b==0:return (a>0)-(a<0)
    if a==0:return (b>0)-(b<0)
    if (a>0)==(b>0):return (a>0)-(a<0)
    delta=a*a*den-b*b*num
    if delta==0:return 0
    return ((a>0)-(a<0)) if delta>0 else ((b>0)-(b<0))

def passes(a,b,num,den,prod):
    # c<=0 OR 4c^2<=prod; denominator cleared in squared test.
    a=int(a);b=int(b);num=int(num);den=int(den);prod=int(prod)
    if signq(a,b,num,den)<=0:return True
    U=den*(4*a*a-prod)+4*b*b*num;V=8*a*b*den
    return signq(U,V,num,den)<=0

def interval_pair(A,B,D,prod,lo=94,hi=100):
    # c(t)=A+B*t+D*sqrt((15000-t^2)/6).
    # If D<=0 this is convex, so endpoints suffice. If D>0, also
    # test its sole possible interior maximum, using exact arithmetic.
    for t in (lo,hi):
        if not passes(A+B*t,D,15000-t*t,6,prod):return False
    if D>0 and B>0:
        numer=90000*B*B;denom=D*D+6*B*B
        if lo*lo*denom<=numer<=hi*hi*denom:
            Q=15000*B*B+2500*D*D
            if not passes(A,1,Q,1,prod):return False
    return True

def verify_nonflat18(old,m,Q):
    retained=np.vstack([old[:8294],old[8326:]])
    assert len(retained)==8326
    norms=np.sum(retained*retained*m,axis=1);qq=Q[42].astype(np.int64)
    planes=[5185,10370,16660,33320];checks=0
    for plane in planes:
        inside=np.array([(plane>>i)&1 for i in range(16)],np.int64)
        assert int(sum(inside))==4
        for q in qq:
            aa=retained[:,:16]@(100*q*(1-inside));bb=retained[:,:16]@(q*inside)
            dd=6*(retained[:,16]-retained[:,17])
            for a,b,d,nn in zip(aa,bb,dd,norms):
                assert interval_pair(int(a),int(b),int(d),180000*int(nn))
                checks+=1
    assert checks==1065728
    assert 8*(10000-94**2)+4*(15000-94**2)==33968<90000
    assert -16*94**2+4*(15000-94**2)<0
    # Literal first obstruction: plane5185, first affine head, retained row4326.
    q=qq[0];inside=np.array([(5185>>i)&1 for i in range(16)],np.int64)
    v=retained[4326]
    assert (int(v[:16]@(100*q*(1-inside))),int(v[:16]@(q*inside)),int(6*(v[16]-v[17])),int(norms[4326]))==(3000,-6,36,288)
    assert not interval_pair(3000,-6,36,180000*288,lo=93,hi=100)
    print('D18 nonflat family: 32 independent parameters + independent 4-way plane choices;',checks,'exact mixed-pair interval tests pass',flush=True)
