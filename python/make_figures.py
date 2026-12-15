"""Reference figures (Python preview of what the MATLAB Part B plots should look like)."""
import numpy as np, control as ct
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

s = ct.tf('s'); G1 = 20/(s*(s**2 + 12*s + 20.02))
ps, pf = 2.0025, 9.9975
K1 = 1.1113
zc, pc, Kc = 2.0025, 5.9085, 6.8138
zl, pl = 0.05, 0.005
plt.rcParams.update({"figure.dpi": 150, "font.size": 9, "axes.grid": True, "grid.alpha": .3})
out = "figures/"

# Speed response vs first-order approx
W = 2/(s**2 + 12*s + 20.02); Wa = 0.2/(s + ps)
t = np.linspace(0, 4, 2000)
_, y = ct.step_response(W, t); _, ya = ct.step_response(Wa, t)
plt.figure(figsize=(5.5, 3)); plt.plot(t, y, label=r"exact $\omega(t)$"); plt.plot(t, ya, "--", label="1st-order approx.")
plt.axhline(0.0999, color="k", lw=.6, ls=":"); plt.xlabel("Time (s)"); plt.ylabel(r"$\omega$ (rad/s)")
plt.title("Speed response to 1 V step in $v_a$"); plt.legend(); plt.tight_layout(); plt.savefig(out + "speed_step.png")

# Root locus
plt.figure(figsize=(5.5, 4.2))
Ks = np.concatenate([np.linspace(0, 0.2, 400), np.linspace(0.2, 40, 4000)])
R = np.array([np.sort_complex(np.roots([1, 12, 20.02, 20*k])) for k in Ks])
for i in range(3): plt.plot(R[:, i].real, R[:, i].imag, "b.", ms=1)
plt.plot([0, -ps, -pf], [0, 0, 0], "kx", ms=8, label="open-loop poles")
th = np.arccos(0.5912); r = np.linspace(0, 8, 2)
plt.plot(-r*np.cos(th), r*np.sin(th), "g--", lw=1, label=r"$\zeta=0.5912$ (10% OS)")
plt.plot(-r*np.cos(th), -r*np.sin(th), "g--", lw=1)
plt.plot([-0.8701], [1.1871], "ro", label="S1 pole, K=1.111"); plt.plot([-0.946], [0], "ms", label="breakaway -0.946")
plt.plot([0, 0], [4.4744, -4.4744], "k^", label=r"$j\omega$ crossing $\pm j4.474$, K=12.01")
for a in (60, -60): plt.plot([-4, -4 + 10*np.cos(np.radians(a))], [0, 10*np.sin(np.radians(a))], "k:", lw=.7)
plt.xlim(-14, 3); plt.ylim(-7, 7); plt.xlabel(r"Real axis $\sigma$ (s$^{-1}$)"); plt.ylabel(r"Imag axis $j\omega$ (rad/s)")
plt.title(r"Root locus of $KG(s)=20K/[s(s+2.0025)(s+9.9975)]$"); plt.legend(fontsize=7, loc="lower left"); plt.tight_layout()
plt.savefig(out + "root_locus.png")

# Max real part vs K
Kg = np.linspace(0.01, 15, 1500); mr = [max(np.roots([1, 12, 20.02, 20*k]).real) for k in Kg]
plt.figure(figsize=(5.5, 3)); plt.plot(Kg, mr); plt.axhline(0, color="k", lw=.7); plt.axvline(12.012, color="r", ls="--", label="K_crit = 12.01")
plt.xlabel("Preamplifier gain K"); plt.ylabel("max Re(pole) (s$^{-1}$)"); plt.title("Largest closed-loop pole real part vs K"); plt.legend()
plt.tight_layout(); plt.savefig(out + "maxreal_vs_K.png")

# Bode: exact vs asymptotic for S1
w = np.logspace(-2, 2, 800); L = K1*G1
mag, ph, _ = ct.frequency_response(L, w)._data if False else (None, None, None)
resp = L(1j*w); mag = 20*np.log10(abs(resp)); ph = np.degrees(np.unwrap(np.angle(resp)))
Kv = K1*20/20.02
asym = np.where(w < ps, Kv/w, np.where(w < pf, Kv*ps/w**2, Kv*ps*pf/w**3)); asym = 20*np.log10(asym)
def ph_as(wi):
    p = -90.0
    for c in (ps, pf):
        if wi >= 10*c: p -= 90
        elif wi > c/10: p -= 45*(np.log10(wi/(c/10)))
    return p
fig, ax = plt.subplots(2, 1, figsize=(5.5, 5), sharex=True)
ax[0].semilogx(w, mag, label="exact"); ax[0].semilogx(w, asym, "--", label="asymptotic"); ax[0].axhline(0, color="k", lw=.6)
ax[0].set_ylabel("Magnitude (dB)"); ax[0].legend(); ax[0].set_title("Bode plot of KG(jω), K = 1.111 (S1)")
ax[1].semilogx(w, ph, label="exact"); ax[1].semilogx(w, [ph_as(x) for x in w], "--", label="asymptotic"); ax[1].axhline(-180, color="k", lw=.6)
ax[1].set_ylabel("Phase (deg)"); ax[1].set_xlabel("Frequency (rad/s)"); ax[1].legend()
plt.tight_layout(); plt.savefig(out + "bode_S1.png")

# Nyquist
wn = np.logspace(-1.2, 2, 2000); Ln = L(1j*wn)
plt.figure(figsize=(5, 4)); plt.plot(Ln.real, Ln.imag, "b", label=r"$\omega: 0^+\to\infty$"); plt.plot(Ln.real, -Ln.imag, "b--", label=r"$\omega: -\infty\to 0^-$")
plt.plot(-1, 0, "r+", ms=12, label="-1 point"); plt.plot(-0.0925, 0, "ko", ms=3, label="crossing -0.0925")
plt.xlim(-1.5, 0.5); plt.ylim(-3, 3); plt.xlabel("Re"); plt.ylabel("Im"); plt.title("Nyquist diagram, K = 1.111 (infinite arc at left not shown)")
plt.legend(fontsize=7); plt.tight_layout(); plt.savefig(out + "nyquist_S1.png")

# Root-locus designs: step and ramp
Gs = {"Uncompensated (K=1.111)": K1*G1, "Lead (S2)": Kc*(s + zc)/(s + pc)*G1,
      "Lag-lead (S3)": Kc*(s + zc)/(s + pc)*(s + zl)/(s + pl)*G1}
t = np.linspace(0, 8, 4000); tr = np.linspace(0, 60, 6000)
fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
for n, Gx in Gs.items():
    T = ct.feedback(Gx, 1); _, y = ct.step_response(T, t); ax[0].plot(t, y, label=n)
    _, yr = ct.forced_response(T, tr, tr); ax[1].plot(tr, tr - yr, label=n)
ax[0].set_title("Step response"); ax[0].set_xlabel("Time (s)"); ax[0].set_ylabel(r"$\theta$ (rad)"); ax[0].legend(fontsize=7)
ax[1].set_title("Ramp tracking error"); ax[1].set_xlabel("Time (s)"); ax[1].set_ylabel("e(t) (rad)"); ax[1].set_ylim(0, 1.1)
plt.tight_layout(); plt.savefig(out + "rl_designs.png")

# Frequency designs
Gf = {"S4 gain, K=1.085": 1.0849*G1,
      "S5 lag": 5.005*0.1348*(s + 0.06406)/(s + 0.00864)*G1,
      "S6 lead (16° corr.)": 3.003/0.29108*(s + 1.6054)/(s + 5.5152)*G1}
t = np.linspace(0, 30, 6000)
plt.figure(figsize=(5.5, 3.2))
for n, Gx in Gf.items():
    _, y = ct.step_response(ct.feedback(Gx, 1), t); plt.plot(t, y, label=n)
plt.xlabel("Time (s)"); plt.ylabel(r"$\theta$ (rad)"); plt.title("Step responses of frequency-domain designs"); plt.legend(fontsize=7)
plt.tight_layout(); plt.savefig(out + "freq_designs.png")
print("figures written")
