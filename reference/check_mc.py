"""Independent check of the exact table: plain Metropolis on a small 2D U(1) torus.
Run: python3 check_mc.py   (needs numpy, numba). Not part of the project code;
it exists only to validate reference/exact_u1.py (formulas), not the project's samplers."""
import numpy as np, numba as nb, sys

@nb.njit(cache=True)
def run(L, beta, nsweep, nther, seed, delta):
    np.random.seed(seed)
    th = np.zeros((2, L, L))           # th[mu, x, y]
    def plaq(th, x, y):                # unwrapped plaquette angle at (x,y), mu=0,nu=1
        return th[0, x, y] + th[1, (x+1) % L, y] - th[0, x, (y+1) % L] - th[1, x, y]
    out = np.zeros((nsweep, 5))        # plaq, W1x2, W2x2, Q, Q^2 (Q integer)
    for s in range(nther + nsweep):
        for mu in range(2):
            for x in range(L):
                for y in range(L):
                    old = th[mu, x, y]
                    new = old + delta * (2 * np.random.random() - 1)
                    # plaquettes containing link (mu,x,y)
                    if mu == 0:
                        p1 = plaq(th, x, y); p2 = plaq(th, x, (y - 1) % L)
                        th[mu, x, y] = new
                        q1 = plaq(th, x, y); q2 = plaq(th, x, (y - 1) % L)
                    else:
                        p1 = plaq(th, x, y); p2 = plaq(th, (x - 1) % L, y)
                        th[mu, x, y] = new
                        q1 = plaq(th, x, y); q2 = plaq(th, (x - 1) % L, y)
                    dS = -beta * (np.cos(q1) + np.cos(q2) - np.cos(p1) - np.cos(p2))
                    if dS > 0 and np.random.random() >= np.exp(-dS):
                        th[mu, x, y] = old
        if s >= nther:
            P = np.zeros((L, L))
            for x in range(L):
                for y in range(L):
                    P[x, y] = plaq(th, x, y)
            k = s - nther
            out[k, 0] = np.cos(P).mean()
            w12 = 0.0; w22 = 0.0
            for x in range(L):
                for y in range(L):
                    w12 += np.cos(P[x, y] + P[(x+1) % L, y])
                    w22 += np.cos(P[x, y] + P[(x+1) % L, y] + P[x, (y+1) % L] + P[(x+1) % L, (y+1) % L])
            out[k, 1] = w12 / (L * L); out[k, 2] = w22 / (L * L)
            Q = 0.0
            for x in range(L):
                for y in range(L):
                    Pw = P[x, y] - 2 * np.pi * np.floor((P[x, y] + np.pi) / (2 * np.pi))
                    Q += Pw
            Q /= 2 * np.pi
            out[k, 3] = Q; out[k, 4] = Q * Q
    return out

def binerr(x, nb_=50):
    m = len(x) // nb_
    b = x[:m * nb_].reshape(nb_, m).mean(1)
    return x.mean(), b.std(ddof=1) / np.sqrt(nb_)

if __name__ == "__main__":
    L = 4
    for beta in [1.0, 2.0, 4.0]:
        o = run(L, beta, 400000, 5000, 1, 1.5 / np.sqrt(beta + 1))
        names = ["plaquette", "W(1x2)", "W(2x2)", "<Q>", "chi_t=<Q^2>/V"]
        print(f"beta={beta} L={L}")
        for i, n in enumerate(names):
            x = o[:, i] / (L * L) if i == 4 else o[:, i]
            m, e = binerr(x); print(f"  {n:14s} {m:.5f} +- {e:.5f}")
