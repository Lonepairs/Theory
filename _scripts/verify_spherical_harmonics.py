"""Seven-property check for spherical-harmonic descriptors.

Self-contained: needs only torch and scipy (no e3nn, no network).
The real spherical harmonics are built from scipy.special.sph_harm_y and
converted to an orthonormal real basis.  The Wigner matrices are *derived
numerically* from that basis, so the script also checks that the basis is
consistent with the rotation law it claims.

Run:  python verify_spherical_harmonics.py
"""
import math

import numpy as np
import torch
from scipy.special import eval_legendre, sph_harm_y

torch.set_default_dtype(torch.float64)
torch.manual_seed(0)
np.random.seed(0)

LMAX = 3
TOL = 1e-9


# ---------------------------------------------------------------- basis

def real_sh(l, v):
    """(..., 3) -> (..., 2l+1) orthonormal real spherical harmonics, m = -l..l."""
    v = v / v.norm(dim=-1, keepdim=True)
    x, y, z = v[..., 0], v[..., 1], v[..., 2]
    theta = torch.acos(z.clamp(-1.0, 1.0)).numpy()
    phi = torch.atan2(y, x).numpy()
    comp = {}
    for m in range(0, l + 1):
        yc = sph_harm_y(l, m, theta, phi)
        if m == 0:
            comp[0] = torch.from_numpy(yc.real.copy())
        else:
            ym = sph_harm_y(l, -m, theta, phi)
            re = ((-1) ** m * yc + ym) / math.sqrt(2.0)
            im = ((-1) ** m * yc - ym) / (1j * math.sqrt(2.0))
            comp[m] = torch.from_numpy(re.real.copy())
            comp[-m] = torch.from_numpy(im.real.copy())
    return torch.stack([comp[m] for m in range(-l, l + 1)], dim=-1)


def sh_all(v, lmax=LMAX):
    return torch.cat([real_sh(l, v) for l in range(lmax + 1)], dim=-1)


# ---------------------------------------------------------------- helpers

def random_rotation():
    a = torch.randn(3, 3)
    q, r = torch.linalg.qr(a)
    q = q * torch.sign(torch.diag(r))
    if torch.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


def random_dirs(n):
    u = torch.randn(n, 3)
    return u / u.norm(dim=-1, keepdim=True)


_REF = {}


def ref_dirs(l, n=None):
    """Well-conditioned reference directions for the l-block (cached)."""
    if l not in _REF:
        n = n or (2 * l + 1)
        g = torch.Generator().manual_seed(1234 + l)
        for _ in range(1000):
            u = torch.randn(n, 3, generator=g)
            u = u / u.norm(dim=-1, keepdim=True)
            if torch.linalg.cond(real_sh(l, u)) < 50.0:
                _REF[l] = u
                break
        else:
            raise RuntimeError(f"no well-conditioned frame for l={l}")
    return _REF[l]


def ref_dirs_full():
    n = sum(2 * l + 1 for l in range(LMAX + 1))
    if "full" not in _REF:
        g = torch.Generator().manual_seed(99)
        for _ in range(1000):
            u = torch.randn(n, 3, generator=g)
            u = u / u.norm(dim=-1, keepdim=True)
            if torch.linalg.cond(sh_all(u)) < 50.0:
                _REF["full"] = u
                break
        else:
            raise RuntimeError("no well-conditioned full frame")
    return _REF["full"]


def d_matrix(l, q, u=None):
    """Real Wigner matrix in our basis, from Y(q u) = D(q) Y(u)."""
    u = ref_dirs(l) if u is None else u
    yu = real_sh(l, u)
    yr = real_sh(l, u @ q.T)
    return torch.linalg.solve(yu, yr).T


def d_matrix_full(q, u=None):
    """Block-diagonal D for the concatenated basis l = 0..LMAX."""
    blocks = [d_matrix(l, q) for l in range(LMAX + 1)]
    n = sum(b.shape[0] for b in blocks)
    out = torch.zeros(n, n)
    off = 0
    for b in blocks:
        k = b.shape[0]
        out[off:off + k, off:off + k] = b
        off += k
    return out


def sphere_grid(nt=32, npp=64):
    x, w = np.polynomial.legendre.leggauss(nt)          # x = cos(theta)
    phi = 2.0 * np.pi * np.arange(npp) / npp
    X, P = np.meshgrid(x, phi, indexing="ij")
    W = np.outer(w, np.full(npp, 2.0 * np.pi / npp))
    ct = X
    st = np.sqrt(1.0 - X ** 2)
    v = np.stack([st * np.cos(P), st * np.sin(P), ct], axis=-1).reshape(-1, 3)
    return torch.from_numpy(v), torch.from_numpy(W.reshape(-1))


def resid(a, b):
    return (a - b).abs().max().item()


# ---------------------------------------------------------------- checks

def main():
    rows = []

    # 1. block structure: the *numerically built* full D is block diagonal by l
    q = random_rotation()
    u = ref_dirs_full()
    full = torch.linalg.solve(sh_all(u), sh_all(u @ q.T)).T
    rows.append(("block structure  max|D - blockdiag(D)|",
                 resid(full, d_matrix_full(q))))

    # 2. equivariance  Y(q v) = D(q) Y(v)
    worst = 0.0
    for l in range(LMAX + 1):
        d = d_matrix(l, q)
        v = random_dirs(64)
        worst = max(worst, resid(real_sh(l, v @ q.T), real_sh(l, v) @ d.T))
    rows.append(("equivariance     max|Y(qv) - D(q)Y(v)|", worst))

    # 3. orthogonality  D^T D = I  and group law  D(q1 q2) = D(q1) D(q2)
    q1, q2 = random_rotation(), random_rotation()
    orth = 0.0
    grp = 0.0
    for l in range(LMAX + 1):
        u = ref_dirs(l)
        d1, d2 = d_matrix(l, q1, u), d_matrix(l, q2, u)
        orth = max(orth, resid(d1.T @ d1, torch.eye(2 * l + 1)))
        d12 = d_matrix(l, q1 @ q2, u)
        grp = max(grp, resid(d12, d1 @ d2))
    rows.append(("orthogonality    max|D^T D - I|", orth))
    rows.append(("group law        max|D(q1q2) - D(q1)D(q2)|", grp))

    # 4. orthonormality  <Y_a, Y_b> = delta_ab  on a Gauss-Legendre grid
    v, w = sphere_grid()
    g = sh_all(v)
    gram = g.T @ (w[:, None] * g)
    rows.append(("orthonormality   max|<Y_a,Y_b> - delta|",
                 resid(gram, torch.eye(gram.shape[0]))))

    # 5. parity  Y(-v) = (-1)^l Y(v)
    par = 0.0
    v = random_dirs(64)
    for l in range(LMAX + 1):
        par = max(par, resid(real_sh(l, -v), (-1) ** l * real_sh(l, v)))
    rows.append(("parity           max|Y(-v) - (-1)^l Y(v)|", par))

    # 6. addition theorem
    add = 0.0
    x, y = random_dirs(64), random_dirs(64)
    for l in range(LMAX + 1):
        lhs = (real_sh(l, x) * real_sh(l, y)).sum(-1)
        rhs = (2 * l + 1) / (4 * math.pi) * torch.from_numpy(
            eval_legendre(l, (x * y).sum(-1).numpy()))
        add = max(add, resid(lhs, rhs))
    rows.append(("addition thm     max|lhs - (2l+1)/4pi P_l(x.y)|", add))

    # 7. CG: the Cartesian form of 1 (x) 1 = 0 + 1 + 2
    a = random_dirs(1)[0]
    b = random_dirs(1)[0]
    m = torch.outer(a, b)
    tr = m.trace() / 3.0
    s0 = tr * torch.eye(3)
    anti = (m - m.t()) / 2.0
    sym = (m + m.t()) / 2.0 - tr * torch.eye(3)
    rows.append(("CG split         max|(0)+(1)+(2) - M|",
                 resid(s0 + anti + sym, m)))

    q = random_rotation()
    a2, b2 = q @ a, q @ b
    m2 = torch.outer(a2, b2)
    tr2 = m2.trace() / 3.0
    s02 = tr2 * torch.eye(3)
    anti2 = (m2 - m2.t()) / 2.0
    sym2 = (m2 + m2.t()) / 2.0 - tr2 * torch.eye(3)
    rows.append(("CG scalar        max|S0(q) - S0|", resid(s02, s0)))
    rows.append(("CG vector(1e)    max|A(q) - Q A Q^T|",
                 resid(anti2, q @ anti @ q.T)))
    rows.append(("CG quadrupole    max|S(q) - Q S Q^T|",
                 resid(sym2, q @ sym @ q.T)))

    # 7b. same vector -> the antisymmetric (L=1) block vanishes
    m_same = torch.outer(a, a)
    anti_same = (m_same - m_same.t()) / 2.0
    rows.append(("CG a=a           max|antisym(a,a)|", anti_same.abs().max().item()))

    # 7c. the L=1 block is the axial vector a x b
    w = torch.linalg.cross(a, b)
    skew = torch.zeros(3, 3)
    skew[0, 1], skew[0, 2] = -w[2], w[1]
    skew[1, 0], skew[1, 2] = w[2], -w[0]
    skew[2, 0], skew[2, 1] = -w[1], w[0]
    rows.append(("CG 1e = -[axb]_x/2  max|A + skew/2|",
                 resid(anti, -0.5 * skew)))

    # 8. completeness: least-squares fit of a function with l <= 2
    v, w = sphere_grid()
    f = 1.0 + 0.4 * v[:, 2] + 0.3 * v[:, 0] * v[:, 1]
    for lmax in range(0, LMAX + 1):
        g = sh_all(v, lmax)
        coef = torch.linalg.lstsq(g, f).solution
        r = (g @ coef - f).norm() / f.norm()
        rows.append((f"completeness L={lmax}  rel. residual", r.item()))

    print(f"{'check':<52s} {'value':>12s}")
    print("-" * 66)
    for name, val in rows:
        print(f"{name:<52s} {val:12.3e}")

    print("-" * 66)
    hard = [val for name, val in rows if not name.startswith("completeness")]
    print(f"all non-completeness checks below {TOL:g}: {all(v < TOL for v in hard)}")


if __name__ == "__main__":
    main()
