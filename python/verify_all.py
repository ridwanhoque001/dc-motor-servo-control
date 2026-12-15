"""Numerical check of every Part A hand result for the DC-motor servo project.
Run:  python verify_all.py   (needs numpy, scipy, matplotlib, control)
Prints every number used in the write-up and saves figures to ./figures.
"""
import numpy as np, control as ct, itertools
from scipy.optimize import brentq
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

np.set_printoptions(precision=5, suppress=True)
Ra, La, Kt, Kb, J, b, Ka, Ks = 1, 0.5, 0.01, 0.01, 0.01, 0.1, 10, 1
s = ct.tf('s')
def hdr(t): print("\n" + "=" * 8, t, "=" * 8)

# ---------------- A1 / A2 ----------------
hdr("A1 models")
P = Kt / (s * ((La*s + Ra)*(J*s + b) + Kt*Kb))            # theta/Va
W = Kt / ((La*s + Ra)*(J*s + b) + Kt*Kb)                  # omega/Va
D = -(La*s + Ra) / (s * ((La*s + Ra)*(J*s + b) + Kt*Kb))  # theta/Td
a1 = (Ra*J + La*b)/(La*J); a0 = (Ra*b + Kt*Kb)/(La*J); g = Kt/(La*J)
print(f"theta/Va = {g}/[s(s^2+{a1}s+{a0})],  Ka*g = {Ka*g}")
p = np.roots([1, a1, a0]); print("motor poles", p)
print("theta/Td = -(1/J)(s+Ra/La)/[s(...)] coeff:", 1/J)

hdr("A2 state space")
A = np.array([[0, 1, 0], [0, -b/J, Kt/J], [0, -Kb/La, -Ra/La]])
B = np.array([[0], [0], [1/La]]); C = np.array([[1, 0, 0]]); Dm = np.array([[0]])
print("A=\n", A, "\nB=", B.T, "C=", C)
sysP = ct.ss(A, B, C, Dm); print("tf from ss:", ct.tf(sysP))
print("eig(A)", np.linalg.eigvals(A))

# ---------------- A3 ----------------
hdr("A3 time response")
wn = np.sqrt(a0); z = a1/(2*wn); print(f"speed: wn={wn:.4f} zeta={z:.4f} final={g/a0:.5f}")
ps, pf = -p.max(), -p.min()  # slow, fast magnitudes
tau = 1/ps; print(f"1st-order: gain {g/pf:.4f}/(s+{ps:.4f}) tau={tau:.4f} Tr={2.2*tau:.4f} Ts={4*tau:.4f}")
Wa = (g/pf)/(s+ps); print("exact Ts(speed):", ct.step_info(W, SettlingTimeThreshold=0.02)['SettlingTime'])
G1 = Ka*Ks*P  # open loop per unit K
T1 = ct.feedback(G1, 1); print("K=1 CL poles", ct.poles(T1)); print(ct.step_info(T1))

# ---------------- A4 ----------------
hdr("A4 stability")
Kcrit = a1*a0/(Ka*g); print(f"Kcrit = {Kcrit:.4f}, w = {np.sqrt(a0):.4f}")
print("K=20 poles", np.roots([1, a1, a0, Ka*g*20]))

# ---------------- A5 ----------------
hdr("A5 errors")
Kv1 = Ka*g/a0; print(f"Kv = {Kv1:.5f} K, e_ramp(K=1)={1/Kv1:.5f}")
print("dist err (K=1, Td=0.01):", Ra*0.01/(Kt*Ka*Ks*1))
S = -Ra*b/(Ra*b + Kt*Kb); print("sensitivity S_e,Kt =", S)

# ---------------- A6 ----------------
hdr("A6 root locus")
OS = 0.10; zeta = -np.log(OS)/np.sqrt(np.pi**2 + np.log(OS)**2); th = np.arccos(zeta)
print(f"zeta={zeta:.4f}  theta={np.degrees(th):.3f} deg")
bk = np.roots([3, 2*a1, a0]); print("breakaway candidates", bk)
den_ol = np.real(np.poly([0, *p]))
def phase_on_line(r):
    sp = r*np.exp(1j*(np.pi - th)); return np.angle(1/np.polyval(den_ol, sp)) + np.pi
r = brentq(lambda r: np.sin(phase_on_line(r)), 1.0, 1.9)
sd = r*np.exp(1j*(np.pi - th)); K_S1 = abs(np.polyval(den_ol, sd))/(Ka*g)
print(f"S1 dominant pole {sd:.4f}, K={K_S1:.4f}")
TS1 = ct.feedback(K_S1*G1, 1); print("S1 CL poles", ct.poles(TS1))
info = ct.step_info(TS1); print(info)
Tp2 = np.pi/sd.imag; Ts2 = 4/(-sd.real); print(f"2nd-order Tp={Tp2:.4f} Ts={Ts2:.4f}, Kv={Kv1*K_S1:.4f}")

# ---------------- A7 ----------------
hdr("A7 lead (S2)")
sig = 4/2; wd = sig*np.tan(th); sD = complex(-sig, wd); print("desired", sD)
zc = ps  # cancel slow motor pole
ang_known = np.angle(sD) + np.angle(sD + pf)  # from s=0 and s=-pf (zero cancels s=-ps)
thpc = np.pi - ang_known  # pole angle needed (sum of pole angles = 180)
pc = sig + wd/np.tan(thpc)
print(f"angle from 0={np.degrees(np.angle(sD)):.3f}, from -pf={np.degrees(np.angle(sD+pf)):.3f}, pole angle={np.degrees(thpc):.3f}, pc={pc:.4f}")
Gl_noK = (s + zc)/(s + pc)
Kc = abs(sD)*abs(sD + pf)*abs(sD + pc)/(Ka*g)
print(f"Kc = {Kc:.4f}   (|s||s+pf||s+pc|/20)")
Glead = Kc*Gl_noK*G1
Kv_lead = Kc*zc/pc*Kv1; print(f"Kv lead = {Kv_lead:.4f}")
Tlead = ct.feedback(Glead, 1); print("lead CL poles", ct.poles(Tlead), "zeros", ct.zeros(Tlead))
print(ct.step_info(Tlead))
# imperfect cancellation: real pole 10% off
hdr("A7 lag (S3)")
for zt_, pt_ in [(0.1, 0.01), (0.05, 0.005), (0.01, 0.001)]:
    Tt = ct.feedback(Kc*Gl_noK*(s+zt_)/(s+pt_)*G1, 1); it = ct.step_info(Tt)
    print(f"  lag scan z={zt_} p={pt_}: OS={it['Overshoot']:.2f}% Ts={it['SettlingTime']:.3f}")
# imperfect cancellation: real motor slow pole 10 % off (pole at -2.2028 instead of -2.0025)
Gbad = 20/(s*(s + 1.1*ps)*(s + pf)); Tbad = ct.feedback(Kc*Gl_noK*Gbad, 1)
print("imperfect cancel poles", ct.poles(Tbad), ct.step_info(Tbad)['Overshoot'], ct.step_info(Tbad)['SettlingTime'])
zl, pl = 0.05, 0.005
def lagK(zl, pl):
    Gtmp = Kc*Gl_noK*G1*(s+zl)/(s+pl)
    # find point on zeta line meeting angle criterion near sD
    dpoly = np.polymul(np.real(np.poly([0, -ps, -pf])), np.polymul([1, pc], [1, pl]))
    npoly = np.polymul([1, zc], [1, zl])
    f = lambda rr: np.sin(np.angle(np.polyval(npoly, rr*np.exp(1j*(np.pi-th)))/np.polyval(dpoly, rr*np.exp(1j*(np.pi-th)))))
    rr = brentq(f, 0.7*abs(sD), 1.2*abs(sD)); sp = rr*np.exp(1j*(np.pi-th))
    Kn = abs(np.polyval(dpoly, sp))/abs(np.polyval(npoly, sp))/(Ka*g)
    return sp, Kn
print("angle of lag at sD:", np.degrees(np.angle((sD+zl)/(sD+pl))))
sp, Kn = lagK(zl, pl); print("new dominant", sp, "new gain", Kn, "vs Kc", Kc)
Gll = Kc*Gl_noK*(s+zl)/(s+pl)*G1
Kv_ll = Kc*zc/pc*zl/pl*Kv1; print("Kv lag-lead (Kc kept)", Kv_ll, "ratio", Kv_ll/Kv_lead)
Tll = ct.feedback(Gll, 1); print("lag-lead CL poles", ct.poles(Tll)); print(ct.step_info(Tll))
for name, T in [("unc S1", TS1), ("lead", Tlead), ("laglead", Tll)]:
    t = np.linspace(0, 80, 80001); _, y = ct.forced_response(T, t, t)
    print(name, "ramp err @t=80:", t[-1]-y[-1])

# ---------------- A8 ----------------
hdr("A8 frequency response, K = K_S1")
L = K_S1*G1
gm, pm, wpc, wgc = ct.margin(L); print(f"GM={gm:.4f} ({20*np.log10(gm):.3f} dB) PM={pm:.3f} wpc={wpc:.4f} wgc={wgc:.4f}")
print("Kdc of K*G (=Kv):", K_S1*Kv1)
pmz = lambda zt: np.degrees(np.arctan(2*zt/np.sqrt(-2*zt**2 + np.sqrt(1 + 4*zt**4))))
zfrompm = brentq(lambda zt: pmz(zt) - pm, 0.05, 0.99)
print("zeta from PM", zfrompm, "OS", 100*np.exp(-zfrompm*np.pi/np.sqrt(1-zfrompm**2)))
bwf = lambda zt, Ts: 4/(Ts*zt)*np.sqrt((1-2*zt**2) + np.sqrt(4*zt**4 - 4*zt**2 + 2))
print("BW from zeta, Ts(2nd-order):", bwf(zfrompm, Ts2), " exact:", ct.bandwidth(TS1))
Kv_S1 = K_S1*Kv1
w_as = Kv_S1  # asymptote Kv/w = 1 (below first corner)
ph = lambda w: -90 - np.degrees(np.arctan(w/ps)) - np.degrees(np.arctan(w/pf))
mag_as_pc = Kv_S1*ps/a0*1  # asymptote between corners: Kv*ps/w^2 at w^2=a0
print(f"asymptotic: wgc~{w_as:.4f}, phase there {ph(w_as):.3f}, PM~{180+ph(w_as):.3f}; |L| at wpc (asym)={Kv_S1*ps/a0:.4f} -> GM~{-20*np.log10(Kv_S1*ps/a0):.3f} dB")
print("Nyquist real-axis crossing at K=K_S1:", -K_S1*Ka*g/(a1*a0))

# ---------------- A9 ----------------
hdr("A9.1 S4")
PMreq = pmz(zeta); print("PM required", PMreq)
phase = lambda w: np.degrees(np.angle(G1(1j*w)))
w4 = brentq(lambda w: phase(w) - (-180 + PMreq), 0.1, 4.4); K4 = 1/abs(G1(1j*w4))
print(f"w={w4:.4f}  K={K4:.4f}  (RL gave {K_S1:.4f})")
print(ct.step_info(ct.feedback(K4*G1, 1)))

hdr("A9.2 S5 lag")
K5 = 5/Kv1; print("K for Kv=5:", K5)
PMt = PMreq + 10
w5 = brentq(lambda w: phase(w) - (-180 + PMt), 0.1, 4.4); mag5 = 20*np.log10(abs(K5*G1(1j*w5)))
zl5 = w5/10; pl5 = zl5*10**(-mag5/20); Kl5 = pl5/zl5
print(f"PM target {PMt:.3f}, wc={w5:.4f}, |KG|={mag5:.3f} dB, zero={zl5:.5f}, pole={pl5:.5f}, Klag={Kl5:.5f}")
G5 = K5*Kl5*(s+zl5)/(s+pl5)*G1
print("S5 margins", ct.margin(G5)); print(ct.step_info(ct.feedback(G5, 1)))
print("S5 Kv", K5*Kv1)

hdr("A9.3 S6 lead")
K6 = 3/Kv1; print("K for Kv=3:", K6)
gm6, pm6, _, wgc6 = ct.margin(K6*G1); print(f"uncompensated PM={pm6:.4f} at {wgc6:.4f}, GM={gm6}")
phimax = 50 - pm6 + 10; sphi = np.sin(np.radians(phimax)); beta = (1 - sphi)/(1 + sphi)
magreq = -10*np.log10(1/beta)
wmax = brentq(lambda w: 20*np.log10(abs(K6*G1(1j*w))) - magreq, 0.5, 20)
T = 1/(wmax*np.sqrt(beta))
print(f"phimax={phimax:.4f} beta={beta:.5f} |G| needed={magreq:.4f} dB wmax={wmax:.4f} T={T:.5f} zero={1/T:.4f} pole={1/(beta*T):.4f}")
G6 = K6*(1/beta)*(s + 1/T)/(s + 1/(beta*T))*G1
print("S6 margins", ct.margin(G6)); print(ct.step_info(ct.feedback(G6, 1)))
print("S6 Kc total gain", K6/beta)
for corr in [10, 12, 14, 16]:
    phm = 50 - pm6 + corr; sp_ = np.sin(np.radians(phm)); be = (1 - sp_)/(1 + sp_)
    wm = brentq(lambda w: 20*np.log10(abs(K6*G1(1j*w))) + 10*np.log10(1/be), 0.5, 20); Tt = 1/(wm*np.sqrt(be))
    Gt = K6/be*(s + 1/Tt)/(s + 1/(be*Tt))*G1; mg = ct.margin(Gt); it = ct.step_info(ct.feedback(Gt, 1))
    print(f"  corr={corr}: phimax={phm:.3f} beta={be:.5f} wmax={wm:.4f} zero={1/Tt:.4f} pole={1/(be*Tt):.4f} PM={mg[1]:.3f} OS={it['Overshoot']:.2f} Ts={it['SettlingTime']:.3f} Tp={it['PeakTime']:.3f}")

# ---------------- A10 ----------------
hdr("A10 op-amp")
E24 = [1.0,1.1,1.2,1.3,1.5,1.6,1.8,2.0,2.2,2.4,2.7,3.0,3.3,3.6,3.9,4.3,4.7,5.1,5.6,6.2,6.8,7.5,8.2,9.1]
Rs = [m*10**e for e in range(3, 6) for m in E24] + [1e6]
Cs = [m*10**e for e in (-7, -6) for m in (1.0, 1.5, 2.2, 3.3, 4.7, 6.8)] + [10e-6]
best = []
for C1, C2 in itertools.product(Cs, Cs):
    R1 = min(Rs, key=lambda R: abs(1/(R*C1) - zc)); R2 = min(Rs, key=lambda R: abs(1/(R*C2) - pc))
    ez = abs(1/(R1*C1) - zc)/zc; ep = abs(1/(R2*C2) - pc)/pc
    best.append((max(ez, ep), C1, C2, R1, R2))
best.sort(); print("best lead picks (err,C1,C2,R1,R2):"); [print(x) for x in best[:5]]
# Lead with C1 = C2 = 1 uF for clean gain
for (C1, C2) in [(1e-6, 1e-6)]:
    R1 = min(Rs, key=lambda R: abs(1/(R*C1) - zc)); R2 = min(Rs, key=lambda R: abs(1/(R*C2) - pc))
    print("C=1uF:", R1, R2, 1/(R1*C1), 1/(R2*C2))
print("lag zero 0.05 -> R =", 1/(zl*10e-6), "ohm with 10uF (2 x 1M in series)")
print("lag pole 0.005 -> R_eff =", 1/(pl*10e-6), "ohm with 10uF (T-network 1M-1M-Rt)")
for Rt in [47e3, 51e3, 56e3]:
    Reff = 2e6 + 1e12/Rt; print("Rt", Rt, "Reff", Reff, "pole", 1/(Reff*10e-6), "DC ratio", Reff/2e6)

# ---------------- A11 ----------------
hdr("A11 state feedback")
Co = ct.ctrb(A, B); Ob = ct.obsv(A, C)
print("rank ctrb", np.linalg.matrix_rank(Co), "rank obsv", np.linalg.matrix_rank(Ob), "det", np.linalg.det(Co), np.linalg.det(Ob))
sig7 = 4/1; wd7 = sig7*np.tan(th); poles7 = [complex(-sig7, wd7), complex(-sig7, -wd7), -20]
print("desired char poly", np.real(np.poly(poles7)))
Kf = np.atleast_2d(ct.acker(A, B, poles7)); print("K =", Kf)
Acl = A - B@Kf; N = -1/(C@np.linalg.inv(Acl)@B); print("N =", N)
print(ct.step_info(ct.ss(Acl, B*N, C, 0)))
obs = [10*p_ for p_ in poles7[:2]] + [-200]
Lg = ct.acker(A.T, C.T, obs).T; print("observer poles", obs, "L =", Lg.T)
print("char poly obs", np.real(np.poly(obs)))
