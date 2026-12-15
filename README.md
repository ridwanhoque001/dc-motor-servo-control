# Position Control of a DC Motor Servo (MATLAB and Simulink)

Analytical modeling and controller design for an armature-controlled DC motor position servo, with every hand result reproduced in MATLAB and Simulink. Built for ECE 4413 Introduction to Control Systems at the University of Oklahoma (Fall 2026).

![Root locus](figures/root_locus.png)

## Highlights

* Transfer-function and state-space models derived by hand: Θ/Va = 2 / [s(s + 2.0025)(s + 9.9975)]
* Transient response, Routh stability (stable for 0 < K < 12.01), steady-state error and parameter sensitivity
* Gain, lead, lag and lag-lead compensators designed by root locus and by Bode/Nyquist methods
* Op-amp realization of the lag-lead compensator with standard E24 parts
* State-feedback controller (Ackermann) with a full-order observer
* Simulink model with a ±24 V amplifier limit and a load-torque disturbance

## Results

| Design | %OS | Ts (s) | Kv (1/s) |
|---|---|---|---|
| Gain only, K = 1.111 | 9.89 | 4.13 | 1.110 |
| Lead (root locus) | 9.51 | 1.84 | 2.307 |
| Lag-lead (root locus) | 11.66 | 2.05 | 23.07 |
| State feedback | 9.30 | 0.93 | n/a |

The lead compensator cuts settling time from about 4.1 s to 1.8 s at roughly 10% overshoot, and the lag raises the velocity constant tenfold with little change in the transient. Differences above 5% between hand and MATLAB values all trace back to hand approximations (the 4/σ settling rule, straight-line Bode asymptotes, the first-order speed model).

| | |
|---|---|
| ![Lead and lag-lead step responses](figures/rl_designs.png) | ![Frequency-domain designs](figures/freq_designs.png) |
| ![Bode, gain-only design](figures/bode_S1.png) | ![Nyquist, gain-only design](figures/nyquist_S1.png) |

## Repository layout

| Path | Purpose |
|---|---|
| `matlab/servo_project_v2.m` | Part B: all MATLAB analysis and verification, one section per task (B1 to B11) |
| `simulink/servo_sim.slx` | Simulink model (the MATLAB script also rebuilds it) |
| `python/verify_all.py` | Independent numerical check of every Part A hand result (python-control) |
| `python/make_figures.py` | Python reference figures |
| `python/verify_output.txt` | Output of `verify_all.py` |
| `figures/` | Figures |
| `report/Servo_Project_Report.pdf` | Full report: Part A hand analysis, Part B MATLAB/Simulink, comparison |

## Reproducing

MATLAB (needs Control System Toolbox; Simulink for B10): open `matlab/servo_project_v2.m` and run it, or run one section at a time.

Python:

```bash
pip install numpy scipy matplotlib control
python python/verify_all.py
python python/make_figures.py
```

## Author

Muhammad Ridwanul Hoque, Graduate Student, University of Oklahoma

Course project for ECE 4413 (Fall 2026). See the report for details.
