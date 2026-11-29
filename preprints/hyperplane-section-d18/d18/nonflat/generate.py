from pathlib import Path
import numpy as np
from family import controls18

def build():
    old,metric,Q=controls18()
    retained=np.vstack([old[:8294],old[8326:]])
    planes=np.array([5185,10370,16660,33320]*8,dtype=np.int64)
    heads=np.array([q*np.array([97 if p>>i&1 else 100 for i in range(16)]) for q,p in zip(Q[42],planes)],dtype=np.int64)
    return dict(retained=retained,metric=metric,new_integer_heads=heads,tail_coefficients=np.array([3,-1],dtype=np.int64),radicand_num=np.array(5591),radicand_den=np.array(6),new_norm_squared=np.array(180000),planes=planes,parameter=np.array(97))

if __name__=='__main__':
    np.savez_compressed(Path(__file__).with_name('D18_nonflat_8358_exact.npz'),**build())
    print('Generated 8326 integer rays + 32 quadratic-field rays in dimension18.')
