import numpy as np, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__),"..",".."))
from SurfaceRoughness import roughness_metrics
def grid(amp):
    n=30; xs=np.linspace(0,3,n); X,Y=np.meshgrid(xs,xs)
    Z=amp*np.sin(X*8)*np.cos(Y*8)
    v=np.c_[X.ravel(),Y.ravel(),Z.ravel()]; f=[]
    for i in range(n-1):
        for j in range(n-1):
            a=i*n+j; f += [[a,a+1,a+n],[a+1,a+n+1,a+n]]
    return v,np.array(f)
v,f=grid(0.0); smooth=roughness_metrics(v,f,8)
v,f=grid(0.05); rough=roughness_metrics(v,f,8)
print(f"smooth Ra {smooth['Ra_um']:.3f} um, rough Ra {rough['Ra_um']:.3f} um, Rq {rough['Rq_um']:.3f} um")
assert rough["Ra_um"] > smooth["Ra_um"] and rough["Rq_um"] >= rough["Ra_um"]
print("PASS")
