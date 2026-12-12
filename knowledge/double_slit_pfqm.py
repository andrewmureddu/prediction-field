"""
double_slit_pfqm.py -- simulations scoring the frozen predictions in predictions.md (P1-P7)
and predictions_pfqm.md (P8-P13), plus follow-ups F1-F4 from predictions_followup.md. Every P1-P13 and
F1-F4 number in the report is written to results.json by this script; F5 and F6 come from
conjecture_check.py and f6_check.py.

Optics: 1-D slits, scalar field, direct summation of cylindrical wavelets e^{ikr}/sqrt(r) with an
obliquity factor, exact path lengths (no paraxial or Fraunhofer approximation).
Quantum part: path qubit S, Choi reference Q, which-path (QND) environments; screen patterns are
built from the reduced path density matrix and the propagated single-slit fields.

Run: python3 double_slit_pfqm.py   (numpy, scipy; about 20-30 seconds)
"""
import json, time
import numpy as np
from scipy.linalg import schur, sqrtm
from scipy.optimize import minimize_scalar
from scipy.stats import unitary_group

T0 = time.time()
LAM, D, A = 500e-9, 50e-6, 12.5e-6
K = 2 * np.pi / LAM
OUT = {}

# ---------------------------------------------------------------- optics
def slit_field(L, y, centre, width=A, n=500, illum=None):
    """Field on screen points y from one slit, by direct summation over n aperture samples."""
    dx = width / n
    x = centre - width / 2 + (np.arange(n) + 0.5) * dx
    amp = np.ones(n, complex) if illum is None else illum(x)
    U = np.empty(len(y), complex)
    for i in range(0, len(y), 2000):
        yy = y[i:i + 2000, None]
        r = np.sqrt(L**2 + (yy - x[None, :])**2)
        U[i:i + 2000] = (amp[None, :] * np.exp(1j * K * r) / np.sqrt(r) * (L / r)).sum(1) * dx
    return U

def local_maxima(I, y, thresh):
    idx = np.where((I[1:-1] > I[:-2]) & (I[1:-1] >= I[2:]) & (I[1:-1] > thresh))[0] + 1
    pos = []
    for i in idx:  # parabolic refinement
        y0, y1, y2 = I[i - 1], I[i], I[i + 1]
        den = y0 - 2 * y1 + y2
        off = 0.5 * (y0 - y2) / den if den != 0 else 0
        pos.append(y[i] + off * (y[1] - y[0]))
    return np.array(pos), idx

# far field, L = 1 m
L1 = 1.0
yf = np.linspace(-60e-3, 60e-3, 24001)
psi1 = slit_field(L1, yf, -D / 2)
psi2 = slit_field(L1, yf, +D / 2)
Itwo = np.abs(psi1 + psi2)**2
Esum = np.abs(psi1)**2 + np.abs(psi2)**2          # which-path-blocked reference pattern
i0 = np.argmin(np.abs(yf))
Lam_th = LAM * L1 / D

# P1
env_zero = L1 * np.tan(np.arcsin(LAM / A))
pk, _ = local_maxima(Itwo, yf, 1e-3 * Itwo[i0])
inner = pk[np.abs(pk) < env_zero - 1e-3]
m = np.round(inner / Lam_th)
period = np.polyfit(m, inner, 1)[0]
OUT["P1"] = dict(period_mm=period * 1e3, period_err_pct=100 * (period / Lam_th - 1),
                 centre_over_single=Itwo[i0] / np.abs(psi1[i0])**2,
                 peak_positions_mm=list(np.round(inner * 1e3, 4)))

print("P2", round(time.time()-T0,1), flush=True)
# P2
win4 = (np.abs(np.abs(yf) - 4 * Lam_th) < Lam_th / 2)
m4_rel = Itwo[win4].max() / Itwo[i0]
y4 = L1 * np.tan(np.arcsin(4 * LAM / D))
m4_at_max = np.interp(y4, yf, Itwo) / Itwo[i0]
m3_rel = np.interp(L1 * np.tan(np.arcsin(3 * LAM / D)), yf, Itwo) / Itwo[i0]
OUT["P2"] = dict(n_bright_inside_envelope=int(len(inner)), m4_window_max_rel=m4_rel,
                 m4_at_fringe_position_rel=m4_at_max, m3_rel=m3_rel,
                 envelope_zero_mm=env_zero * 1e3)

print("P3 near", round(time.time()-T0,1), flush=True)
# P3 near field, L = 2 mm
L3 = 2e-3
yn = np.linspace(-300e-6, 300e-6, 6001)
n1, n2 = slit_field(L3, yn, -D / 2), slit_field(L3, yn, D / 2)
In = np.abs(n1 + n2)**2
Lam3 = LAM * L3 / D
both = (np.abs(n1)**2 > 0.2 * np.abs(n1).max()**2) & (np.abs(n2)**2 > 0.2 * np.abs(n2).max()**2)
pkn, _ = local_maxima(In, yn, 0)
pkn_ov = pkn[(pkn > yn[both].min()) & (pkn < yn[both].max())]
sp = np.diff(pkn_ov)
ph = np.unwrap(np.angle(n1 * np.conj(n2)))
slope = np.polyfit(yn[both], ph[both], 1)[0]
cen = np.abs(yn) < Lam3 / 2
win4n = np.abs(np.abs(yn) - 4 * Lam3) < Lam3 / 2
OUT["P3"] = dict(fresnel_number=(D + A)**2 / (LAM * L3), overlap_um=[yn[both].min() * 1e6, yn[both].max() * 1e6],
                 n_peaks_in_overlap=int(len(pkn_ov)),
                 peak_spacing_median_um=float(np.median(sp) * 1e6) if len(sp) else None,
                 peak_spacings_um=list(np.round(sp * 1e6, 3)),
                 phase_slope_period_um=2 * np.pi / abs(slope) * 1e6,
                 theory_um=Lam3 * 1e6,
                 m4_window_max_rel=In[win4n].max() / In[cen].max())

print("P4 single", round(time.time()-T0,1), flush=True)
# P4 single-particle buildup
rng = np.random.default_rng(20261005)
sel = np.abs(yf) <= 45e-3
ys, Aa = yf[sel], Esum[sel]
Cc = (Itwo - Esum)[sel]
dy = yf[1] - yf[0]
Z0, Zc = Aa.sum() * dy, Cc.sum() * dy
p1 = (Aa + Cc) / (Z0 + Zc); p0 = Aa / Z0
cdf = np.cumsum(p1); cdf /= cdf[-1]
def draw(n):
    j = np.searchsorted(cdf, rng.random(n))
    return j
TRIALS, NMAX = 400, 10000
idx = np.array([draw(NMAX) for _ in range(TRIALS)])
gain = np.log(p1[idx] / p0[idx])
cum = np.cumsum(gain, 1)
first10 = np.array([np.argmax(c > 10) + 1 if (c > 10).any() else np.nan for c in cum])
def fitV(j):
    a, c = Aa[j], Cc[j]
    nll = lambda V: -(np.log(a + V * c).sum() - len(j) * np.log(Z0 + V * Zc))
    return minimize_scalar(nll, bounds=(0, 1), method="bounded", options={"xatol": 1e-7}).x
V100 = np.array([fitV(t[:100]) for t in idx])
V1e4 = np.array([fitV(t) for t in idx])
V20 = np.array([fitV(t[:20]) for t in idx])
OUT["P4"] = dict(mean_gain_per_hit=float(gain.mean()), theory=1 - np.log(2),
                 median_hits_to_10nats=float(np.nanmedian(first10)),
                 q10_q90_hits=[float(np.nanpercentile(first10, 10)), float(np.nanpercentile(first10, 90))],
                 frac_trials_gain_gt3_at_N20=float((cum[:, 19] > 3).mean()),
                 median_gain_at_N20=float(np.median(cum[:, 19])),
                 V100_p5=float(np.percentile(V100, 5)), V100_median=float(np.median(V100)),
                 V1e4_median_abs_dev=float(np.median(1 - V1e4)), V1e4_p95_dev=float(np.percentile(1 - V1e4, 95)),
                 V20_p5=float(np.percentile(V20, 5)))
# ASCII buildup from trial 0
def ascii_hist(j, bins=72):
    h, _ = np.histogram(ys[j], bins=bins, range=(-45e-3, 45e-3))
    ramp = " .:-=+*#%@"
    return "".join(ramp[min(9, int(9 * v / h.max() + 0.5))] if h.max() else " " for v in h)
OUT["P4"]["ascii"] = {str(n): ascii_hist(idx[0, :n]) for n in (10, 100, 1000, 10000)}
OUT["P4"]["ascii_theory"] = ascii_hist(draw(2_000_000))
OUT["P4"]["ascii_no_interference"] = (lambda: ascii_hist(np.searchsorted(np.cumsum(p0) / p0.sum(), rng.random(2_000_000))))()

# ---------------------------------------------------------------- screen readout helpers
vreg = np.abs(yf) <= 12e-3
PSI = np.stack([psi1, psi2])
def pattern(rho):
    """Screen intensity for (possibly unnormalised) reduced path density matrix rho."""
    return np.real(np.einsum("ij,iy,jy->y", rho, PSI, PSI.conj()))
_a, _b = np.abs(psi1[vreg])**2, np.abs(psi2[vreg])**2
_x, _E = psi1[vreg] * np.conj(psi2[vreg]), Esum[vreg]
def vis(rho):
    r = (np.real(rho[0, 0]) * _a + np.real(rho[1, 1]) * _b + 2 * np.real(rho[0, 1] * _x)) / _E
    return (r.max() - r.min()) / (r.max() + r.min())
def signed_vis(rho):
    r = pattern(rho) / Esum
    rr = r[vreg]
    v = (rr.max() - rr.min()) / (rr.max() + rr.min())
    return v if r[i0] >= rr.mean() else -v

def ent(rho):
    w = np.linalg.eigvalsh(rho); w = w[w > 1e-14]
    return float(-(w * np.log2(w)).sum())
def h2(p):
    return 0.0 if p <= 0 or p >= 1 else float(-p * np.log2(p) - (1 - p) * np.log2(1 - p))
def g(x):
    return 1 - h2((1 + x) / 2)
def tdist(r0, r1):
    return 0.5 * np.abs(np.linalg.eigvalsh(r0 - r1)).sum()
def psd_sqrt(r):
    w, v = np.linalg.eigh((r + r.conj().T) / 2)
    return (v * np.sqrt(np.clip(w, 0, None))) @ v.conj().T
def fid(r0, r1):
    return float(np.linalg.svd(psd_sqrt(r0) @ psd_sqrt(r1), compute_uv=False).sum())

print("P5 which", round(time.time()-T0,1), flush=True)
# P5 which-path markers
P5 = []
for gam in [0, 0.25, 0.5, 0.75, 1.0]:
    m1 = np.array([1, 0], complex); m2 = np.array([gam, np.sqrt(1 - gam**2)], complex)
    Psi = np.zeros((2, 2), complex); Psi[0] = m1; Psi[1] = m2; Psi /= np.sqrt(2)   # [path, marker]
    rho4 = np.einsum("am,bn->ambn", Psi, Psi.conj()).reshape(4, 4)
    def reduced(r4): return np.einsum("ambm->ab", r4.reshape(2, 2, 2, 2))
    def marker_states(r4):
        r = r4.reshape(2, 2, 2, 2)
        return [r[i, :, i, :] / np.trace(r[i, :, i, :]) for i in range(2)]
    V = vis(reduced(rho4)); Dd = tdist(*marker_states(rho4))
    p = 0.4
    rpath = reduced(rho4)
    dep = (1 - p) * rho4 + p * np.kron(rpath, np.eye(2) / 2)
    Vd = vis(reduced(dep)); Dd2 = tdist(*marker_states(dep))
    P5.append(dict(gamma=gam, V=V, D=Dd, V2D2=V**2 + Dd**2, V_after_depol=Vd, D_after_depol=Dd2,
                   V2D2_after=Vd**2 + Dd2**2))
OUT["P5"] = P5

print("P6 eraser", round(time.time()-T0,1), flush=True)
# P6 eraser
Psi = np.eye(2, dtype=complex) / np.sqrt(2)   # orthogonal markers
sub = {}
for lab, v in [("+", np.array([1, 1]) / np.sqrt(2)), ("-", np.array([1, -1]) / np.sqrt(2))]:
    amp = Psi @ v.conj()                       # path amplitudes given marker outcome
    sub[lab] = np.outer(amp, amp.conj())
raw = Psi @ Psi.conj().T
cp = lambda r: r[0, 1] / np.real(r[0, 0] + r[1, 1])
OUT["P6"] = dict(V_raw=vis(raw), V_plus=vis(sub["+"]), V_minus=vis(sub["-"]),
                 p_plus=float(np.real(np.trace(sub["+"]))),
                 phase_shift_rad=float(abs(np.angle(cp(sub["+"]) / cp(sub["-"])))),
                 V_sum=vis(sub["+"] + sub["-"]),
                 centre_plus=float(pattern(sub["+"])[i0] / Esum[i0]), centre_minus=float(pattern(sub["-"])[i0] / Esum[i0]))

print("P7 source", round(time.time()-T0,1), flush=True)
# P7 source coherence
R = 0.5
yc = np.linspace(-10e-3, 10e-3, 401)
ic = 200
sgrid = np.arange(-5e-3, 5e-3 + 1e-9, 12.5e-6)
F1 = np.empty((len(sgrid), len(yc)), complex); F2 = np.empty_like(F1)
for n_, s in enumerate(sgrid):
    il = lambda x, s=s: np.exp(1j * K * np.sqrt(R**2 + (x - s)**2))
    F1[n_] = slit_field(L1, yc, -D / 2, n=200, illum=il)
    F2[n_] = slit_field(L1, yc, +D / 2, n=200, illum=il)
P7 = []
for S in [0, 1e-3, 2e-3, 3e-3, 4e-3, 5e-3, 6e-3, 7e-3, 7.5e-3, 8e-3, 10e-3]:
    if S == 0:
        w = (np.abs(sgrid) < 1e-9).astype(float)
    else:
        w = (np.abs(sgrid) <= S / 2 + 1e-9).astype(float)
        ends = np.where(w > 0)[0]; w[ends[0]] = w[ends[-1]] = 0.5
    w /= w.sum()
    I = (w[:, None] * np.abs(F1 + F2)**2).sum(0)
    Ib = (w[:, None] * (np.abs(F1)**2 + np.abs(F2)**2)).sum(0)
    r = I / Ib
    reg = np.abs(yc) <= 7.5e-3
    v = (r[reg].max() - r[reg].min()) / (r[reg].max() + r[reg].min())
    signed = v if r[ic] >= r[reg].mean() else -v
    x = S * D / (LAM * R)
    P7.append(dict(S_mm=S * 1e3, V_signed=signed, theory=float(np.sinc(x)), centre_rel=float(r[ic])))
OUT["P7"] = P7

# ---------------------------------------------------------------- PFQM: which-path environments
def subsys_entropy(psi, keep, nq):
    t = psi.reshape([2] * nq)
    rest = [i for i in range(nq) if i not in keep]
    M = np.transpose(t, list(keep) + rest).reshape(2**len(keep), -1)
    s = np.linalg.svd(M, compute_uv=False)**2; s = s[s > 1e-15]
    return float(-(s * np.log2(s)).sum())

def choi(e0, e1, N):
    psi = np.zeros((2, 2, 2**N), complex)
    psi[0, 0] = e0; psi[1, 1] = e1
    return psi.reshape(-1) / np.sqrt(2)

def delta(e0, e1, N, Fq):
    nq = N + 2; psi = choi(e0, e1, N)
    F = [2 + q for q in Fq]
    return (subsys_entropy(psi, [0] + F, nq) + subsys_entropy(psi, [1] + F, nq)
            - (subsys_entropy(psi, F, nq) if F else 0.0) - subsys_entropy(psi, [0, 1] + F, nq))

def split(e, N, Fq):
    Fb = [q for q in range(N) if q not in Fq]
    return np.transpose(e.reshape([2] * N), Fq + Fb).reshape(2**len(Fq), 2**len(Fb))

def branch_states(e0, e1, N, Fq):
    A0, A1 = split(e0, N, Fq), split(e1, N, Fq)
    rF = [X @ X.conj().T for X in (A0, A1)]
    rFb = [(X.T @ X.conj()) for X in (A0, A1)]
    return rF, rFb, A0, A1

def holevo(rs):
    return ent((rs[0] + rs[1]) / 2) - (ent(rs[0]) + ent(rs[1])) / 2

def eraser_on_screen(A0, A1, basis=None):
    """Holder of F measures F in `basis` (columns); hits sorted by outcome; returns sum_k p_k V_k."""
    if basis is None:
        X = A0 @ A1.conj().T
        W, s, Vh = np.linalg.svd(X)
        U = Vh.conj().T @ W.conj().T
        Tm, basis = schur(U, output="complex")
    tot = 0.0
    for k in range(basis.shape[1]):
        u = basis[:, k]
        a0, a1 = u.conj() @ A0, u.conj() @ A1
        rho = 0.5 * np.array([[a0 @ a0.conj(), a0 @ a1.conj()], [a1 @ a0.conj(), a1 @ a1.conj()]])
        p = np.real(np.trace(rho))
        if p > 1e-12:
            tot += p * vis(rho)
    return tot

def rot_env(thetas):
    e0 = np.zeros(2**len(thetas), complex); e0[0] = 1
    e1 = np.array([1.0 + 0j])
    for th in thetas:
        e1 = np.kron(e1, np.array([np.cos(th / 2), np.sin(th / 2)]))
    return e0, e1

print("P8 + P9", round(time.time()-T0,1), flush=True)
# P8 + P9
from itertools import combinations
N4 = 4
frags = [list(c) for k in range(1, N4) for c in combinations(range(N4), k)]
rows8, rows9 = [], []
for inst in range(100):
    if inst < 50:
        e0 = unitary_group.rvs(16, random_state=1000 + inst)[:, 0]
        e1 = unitary_group.rvs(16, random_state=5000 + inst)[:, 0]
        kind = "random"
    else:
        r_ = np.random.default_rng(inst)
        e0, e1 = rot_env(r_.uniform(0, np.pi, N4)); kind = "product"
    for Fq in frags:
        dl = delta(e0, e1, N4, Fq)
        rF, rFb, A0, A1 = branch_states(e0, e1, N4, Fq)
        ident = (1 - holevo(rF)) + (1 - holevo(rFb))
        Ver = eraser_on_screen(A0, A1)
        Fd = fid(rFb[0], rFb[1])
        DF = tdist(*rF)
        bound = g(min(1, Ver)) + g(np.sqrt(max(0, 1 - DF**2)))
        rows8.append(dict(kind=kind, err=abs(dl - ident)))
        rows9.append(dict(kind=kind, k=len(Fq), delta=dl, Ver=Ver, fid=Fd, DF=DF, bound=bound,
                          slack=dl - bound, A0=A0, A1=A1))
err = np.array([r["err"] for r in rows8])
OUT["P8"] = dict(n_checks=len(rows8), max_abs_err_bits=float(err.max()))
# random-basis search on a subset (|F| <= 2), 500 bases each
beat = []
for r in [r for r in rows9 if r["k"] <= 2][::25]:
    d = r["A0"].shape[0]
    best = max(eraser_on_screen(r["A0"], r["A1"], unitary_group.rvs(d, random_state=j)) for j in range(500))
    beat.append(best - r["Ver"])
ver_fid = np.array([abs(r["Ver"] - r["fid"]) for r in rows9])
sl_prod = np.array([r["slack"] for r in rows9 if r["kind"] == "product"])
sl_rand = np.array([r["slack"] for r in rows9 if r["kind"] == "random"])
ginv = lambda dl: minimize_scalar(lambda x: (g(x) - dl)**2, bounds=(0, 1), method="bounded",
                                  options={"xatol": 1e-10}).x if dl < 1 else 1.0
cor = np.array([r["Ver"] - ginv(min(1, r["delta"])) for r in rows9])
OUT["P9"] = dict(max_abs_Ver_minus_fid=float(ver_fid.max()), n_search=len(beat),
                 max_random_basis_gain=float(max(beat)),
                 min_slack_all=float(min(sl_prod.min(), sl_rand.min())),
                 max_abs_slack_product=float(np.abs(sl_prod).max()),
                 median_slack_random=float(np.median(sl_rand)), min_slack_random=float(sl_rand.min()),
                 max_Ver_minus_ginv_delta=float(cor.max()),
                 example_random=[dict(k=r["k"], delta=r["delta"], Ver=r["Ver"], DF=r["DF"], bound=r["bound"])
                                 for r in rows9 if r["kind"] == "random"][:3])

print("P10 verifying", round(time.time()-T0,1), flush=True)
# P10 verifying vs reopening, N = 10, theta = 2pi/3
N10 = 10
e0, e1 = rot_env([2 * np.pi / 3] * N10)
rows10 = []
for k in range(N10 + 1):
    Fq = list(range(k))
    dl = delta(e0, e1, N10, Fq)
    rF, rFb, A0, A1 = branch_states(e0, e1, N10, Fq)
    DF = tdist(*rF) if k else 0.0
    Ver = eraser_on_screen(A0, A1)
    rows10.append(dict(k=k, delta=dl, D_F=DF, V_er=Ver, I_SF=holevo(rF) if k else 0.0))
rho_by = 0.5 * np.array([[1, np.vdot(e1, e0)], [np.vdot(e0, e1), 1]])
OUT["P10"] = dict(rows=rows10, bystander_V=vis(rho_by), c10=0.5**10,
                  window=[r["k"] for r in rows10 if r["delta"] <= 0.05])

print("P11 null", round(time.time()-T0,1), flush=True)
# P11 null result
th = np.pi / 3; c = np.cos(th / 2)
e0, e1 = rot_env([th])
Am = np.stack([e0, e1])          # [path, E]
def cond(proj):
    a = Am @ proj.conj()
    return 0.5 * np.outer(a, a.conj())
null, click = cond(np.array([1, 0])), cond(np.array([0, 1]))
unread = 0.5 * Am @ Am.conj().T
OUT["P11"] = dict(P_null=float(np.real(np.trace(null))), V_null=vis(null), V_click=vis(click),
                  V_unread=vis(unread), V_pooled=vis(null + click),
                  max_pattern_diff_pooled_vs_unread=float(np.abs(pattern(null + click) - pattern(unread)).max() / pattern(unread).max()),
                  slit2_over_slit1_weight_null=float(np.real(null[1, 1] / null[0, 0])),
                  theory_V_null=2 * c / (1 + c**2))

print("P12 reader", round(time.time()-T0,1), flush=True)
# P12 reader memory
e0 = np.zeros(4, complex); e0[0] = 1    # |E1 M> = |00>
e1 = np.zeros(4, complex); e1[3] = 1    # |11>
_, _, A0, A1 = branch_states(e0, e1, 2, [0, 1])
V_both = eraser_on_screen(A0, A1)
_, _, A0, A1 = branch_states(e0, e1, 2, [0])
V_E_only = eraser_on_screen(A0, A1)
xbasis = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
V_E_only_x = eraser_on_screen(A0, A1, xbasis)
OUT["P12"] = dict(V_er_E_and_M=V_both, V_er_E_only=V_E_only, V_E_only_xbasis=V_E_only_x)

print("P13 copies", round(time.time()-T0,1), flush=True)
# P13 copies are not corroboration
rngc = np.random.default_rng(13)
Np, eps = 100_000, 0.1
path = rngc.integers(0, 2, Np)               # ideal reference detector outcome
fault = rngc.random(Np) < eps
copies = np.repeat(((path + fault) % 2)[:, None], 6, 1)
second = (path + (rngc.random(Np) < eps)) % 2
pair_agree = np.mean([np.mean(copies[:, i] == copies[:, j]) for i in range(6) for j in range(i + 1, 6)])
# screen: environment records orthogonal in both fault branches -> path coherence zero
rho13 = np.zeros((2, 2), complex)
for f, pf in [(0, 1 - eps), (1, eps)]:
    rec = lambda p: np.eye(2)[(p + f) % 2]
    ev = [np.kron(rec(p), rec(p)) for p in (0, 1)]  # faulty detector + one copy (reference excluded)
    rho13 += pf * 0.5 * np.array([[np.vdot(ev[j], ev[i]) for j in range(2)] for i in range(2)])
hits = np.where(path == 0, 0, 1)
pos_p = [np.abs(psi1[sel])**2, np.abs(psi2[sel])**2]
yhit = np.concatenate([ys[np.searchsorted(np.cumsum(pp) / pp.sum(), rngc.random((hits == b).sum()))] for b, pp in enumerate(pos_p)])
hh, ed = np.histogram(yhit, bins=900, range=(-45e-3, 45e-3))
ctr = (ed[:-1] + ed[1:]) / 2
cen13 = np.abs(ctr) < 10e-3
fitc = np.polyfit(ctr[cen13], hh[cen13], 2)
resid = hh[cen13] / np.polyval(fitc, ctr[cen13])
amp = 2 * np.abs(np.mean(resid * np.exp(2j * np.pi * ctr[cen13] / Lam_th)))
OUT["P13"] = dict(pair_agreement=float(pair_agree), copy_accuracy=float(np.mean(copies[:, 0] == path)),
                  second_vs_copies=float(np.mean(second == copies[:, 0])),
                  second_accuracy=float(np.mean(second == path)),
                  screen_V_state=vis(rho13), hit_fringe_amplitude=float(amp))


print("followups", round(time.time()-T0,1), flush=True)
# ---------------------------------------------------------------- follow-up lines F1-F4
def fringe_amp(rho):
    reg = np.abs(yf) <= 10e-3
    r = pattern(rho)[reg] / Esum[reg]
    yy = yf[reg]
    return float(2 * np.abs(np.mean((r - r.mean()) * np.exp(-2j * np.pi * yy / Lam_th))) / r.mean())
ratio = (np.abs(psi2)**2 / Esum)[vreg]
_, _, A0e, A1e = branch_states(np.eye(4)[0].astype(complex), np.eye(4)[3].astype(complex), 2, [0])
def best_eraser_rhos(A0, A1):
    X = A0 @ A1.conj().T
    W, s_, Vh = np.linalg.svd(X)
    Tm, B = schur(Vh.conj().T @ W.conj().T, output="complex")
    out = []
    for k in range(B.shape[1]):
        a0, a1 = B[:, k].conj() @ A0, B[:, k].conj() @ A1
        out.append(0.5 * np.array([[a0 @ a0.conj(), a0 @ a1.conj()], [a1 @ a0.conj(), a1 @ a1.conj()]]))
    return out
def fringe_eraser(A0, A1):
    return sum(np.real(np.trace(r)) * fringe_amp(r) for r in best_eraser_rhos(A0, A1) if np.real(np.trace(r)) > 1e-12)
_, _, A0b, A1b = branch_states(np.eye(4)[0].astype(complex), np.eye(4)[3].astype(complex), 2, [0, 1])
OUT["F1"] = dict(ratio_tilt=float((ratio.max() - ratio.min()) / (ratio.max() + ratio.min())),
                 click_fourier=fringe_amp(click), null_fourier=fringe_amp(null),
                 E_only_fourier=fringe_eraser(A0e, A1e), E_and_M_fourier=fringe_eraser(A0b, A1b))
# F2
cen_env = np.abs(yf) < 35e-3
phs = np.unwrap(np.angle(psi1 * np.conj(psi2)))
F2_phase_period = 2 * np.pi / abs(np.polyfit(yf[cen_env], phs[cen_env], 1)[0])
pkr, _ = local_maxima(Itwo / Esum, yf, 0)
pkr = pkr[np.abs(pkr) < 35e-3]
F2_ratio_period = np.polyfit(np.round(pkr / Lam_th), pkr, 1)[0]
pk_all, ix = local_maxima(Itwo, yf, 1e-3 * Itwo[i0])
OUT["F2"] = dict(phase_period_mm=F2_phase_period * 1e3, ratio_maxima_period_mm=F2_ratio_period * 1e3,
                 ratio_maxima_mm=list(np.round(pkr * 1e3, 4)),
                 raw_maxima=[dict(y_mm=round(p * 1e3, 3), rel=float(Itwo[j] / Itwo[i0])) for p, j in zip(pk_all, ix)],
                 envelope_shift_formula_mm=None)
# post-hoc explanation of the raw-maxima pull (labelled post hoc in the report)
def env_ff(y): return np.sinc(A * np.sin(np.arctan(y / L1)) / LAM)**2
shifts = []
for mm in (1, 2, 3):
    y_m = mm * Lam_th; h_ = 1e-6
    fp = (np.log(env_ff(y_m + h_)) - np.log(env_ff(y_m - h_))) / (2 * h_)
    shifts.append(float((y_m + fp / (2 * (np.pi / Lam_th)**2)) * 1e3))
OUT["F2"]["envelope_shift_formula_mm"] = shifts
# F3
F3 = []
for row in OUT["P7"]:
    S = row["S_mm"] * 1e-3
    if S == 0:
        continue
    ss = np.linspace(-S / 2, S / 2, 4001)
    wt = env_ff(L1 * ss / R)
    taper = float(np.sum(wt * np.cos(K * D * ss / R)) / wt.sum())
    F3.append(dict(S_mm=row["S_mm"], centre_V=row["centre_rel"] - 1, sinc=row["theory"], taper=taper,
                   dev_sinc=abs(row["centre_rel"] - 1 - row["theory"]), dev_taper=abs(row["centre_rel"] - 1 - taper)))
OUT["F3"] = F3
# F4
sl_f = [r["delta"] - (g(r["fid"]) + g(np.sqrt(max(0, 1 - r["DF"]**2)))) for r in rows9 if r["kind"] == "product"]
OUT["F4"] = dict(max_abs_slack_product_with_fid=float(np.max(np.abs(sl_f))))

OUT["runtime_s"] = time.time() - T0

def clean(o):
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items() if k not in ("A0", "A1")}
    if isinstance(o, list): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.ndarray): return o.tolist()
    return o
json.dump(clean(OUT), open("results.json", "w"), indent=1)
print("done", round(time.time()-T0,1))
