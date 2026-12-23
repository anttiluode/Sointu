import numpy as np, inverse as I
from multiprocessing import Pool
T = np.load("targets.npz")["zeros"]
def go(a):
    K, c = a; V, Vs, E, h = I.fit(T, K=K, c=c); return K, c, V, h[-1]
if __name__ == "__main__":
    with Pool(4) as p: R = p.map(go, [(400, 30.0), (300, 30.0), (600, 30.0), (400, 300.0)])
    ref = R[0][2]; x = I.x; Vs = I.smooth_V()
    for K, c, V, m in R:
        print(f"K {K} c {c:5.0f}: miss {m:.1e}; differs from the reference by rms {np.std((V - ref)[x < 23]):.3f} (x<23), {np.std((V - ref)[x < 15]):.3f} (x<15); medium minus smooth at x=0,3,6,9,12: {[round(float(np.interp(q, x, V - Vs)), 1) for q in (0, 3, 6, 9, 12)]}")
    np.save("robust.npy", np.array([r[2] for r in R]))
