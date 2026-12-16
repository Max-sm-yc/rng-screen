"""Make a local regression corpus. All values are artificial."""
import numpy as np
from pathlib import Path

if __name__ == "__main__":
    folder=Path('demo_inputs')
    folder.mkdir(exist_ok=True)
    def save(name,y):
        np.savetxt(folder/(name+'.csv'),y,delimiter=',',fmt='%.15g')
    u=np.random.RandomState(42).random_sample(6400)
    save('shared',np.round(np.outer(u,[35,8,10,2.1,4.3,4.3,3.6,3.8])+
                           [10,2,3,-25.3,-25.3,-25.2,-24.1,-23.9],2))
    clipped=[]
    for seed,a,b,c in [(30,1.65,.65,.52),(31,1.25,.55,.23)]:
        x=np.random.default_rng(seed).standard_normal(1561)
        y=np.maximum(c,a+b*x).round(2)
        y[0]=999
        clipped.append(y)
    save('clipped',np.column_stack(clipped))
    rng=np.random.default_rng(730789)
    a=rng.normal(size=(100,250))
    x=np.random.RandomState(42).random(100)
    x[24:]=rng.random(76)
    save('controls',np.c_[a,a.cumsum(0),a.round(1),np.sin(a),x])
    save('simulated',u)
    save('isolated',u[:20])
