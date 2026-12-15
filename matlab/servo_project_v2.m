%% ECE 4413 - DC Motor Position Servo: Part B (MATLAB Analysis and Verification)
% One section per task (B1 ... B11). Every model is built from the parameter
% names, so changing a parameter here updates the whole project.
% Requires: Control System Toolbox, Simulink (B10). Symbolic Math Toolbox optional (B1.2).
% HOW TO RUN: open this file in MATLAB, then press "Run" (F5) to run everything,
% or click inside one section (the block between two %% lines) and press
% Ctrl+Enter ("Run Section") to run one task at a time. Results print in the
% Command Window; each plot opens in its own figure window.
% v2 fixes: symbolic variable no longer hides the ss() function (B1.2),
% stepinfo indexing split into two lines (B3.2), toolbox checks, B10 skips
% cleanly if Simulink is missing.
clear; clc; close all;
if ~license('test', 'Control_Toolbox')
    error('This script needs the Control System Toolbox. Use MATLAB Online or install it from Home > Add-Ons.');
end

%% Parameters
Ra = 1;      La = 0.5;   Kt = 0.01;  Kb = 0.01;
J  = 0.01;   b  = 0.1;   Ka = 10;    Ks = 1;
Vmax = 24;   Td0 = 0.01;               % amplifier limit (B10), disturbance step
s = tf('s');

% Hand (Part A) results, used for side-by-side printing
hand.K_S1 = 1.1113;  hand.Kcrit = 12.012;  hand.wosc = 4.4744;
hand.zc = 2.0025;    hand.pc = 5.9085;     hand.Kc = 6.8138;
hand.zl = 0.05;      hand.pl = 0.005;
cmp = @(name, h, m) fprintf('%-28s hand = %10.4f   MATLAB = %10.4f   err = %6.2f %%\n', ...
                            name, h, m, 100*abs(m-h)/abs(h));

%% B1.1 Models
den2  = (La*s + Ra)*(J*s + b) + Kt*Kb;      % electrical x mechanical + back-EMF
P     = minreal(Kt/(s*den2));                % theta/Va
Wspd  = minreal(Kt/den2);                    % omega/Va
Dist  = minreal(-(La*s + Ra)/(s*den2));      % theta/Td
P = tf(P); Wspd = tf(Wspd); Dist = tf(Dist);
disp('theta/Va ='); P, disp('omega/Va ='); Wspd, disp('theta/Td ='); Dist
fprintf('Poles of theta/Va:\n'); disp(pole(P)); fprintf('Zeros of theta/Td:\n'); disp(zero(Dist));
figure; pzmap(P, Wspd, Dist); legend('\theta/V_a', '\omega/V_a', '\theta/T_d');
title('B1.1 Pole-zero maps of the motor transfer functions');

%% B1.2 (optional) symbolic check of A1.2
if license('test', 'Symbolic_Toolbox')
    syms Rs Ls Kts Kbs Js bs sv            % 'sv' (not 'ss') so the ss() function still works later
    thetaVa = simplify(Kts/(sv*((Ls*sv + Rs)*(Js*sv + bs) + Kts*Kbs)));
    disp('Symbolic theta/Va:'); pretty(thetaVa)
    disp('Substituting the parameters:');
    disp(vpa(simplify(subs(thetaVa, [Rs Ls Kts Kbs Js bs], [Ra La Kt Kb J b])), 5))
    clear Rs Ls Kts Kbs Js bs sv thetaVa
end

%% B1.3 Speed step response
figure; [w, t] = step(Wspd, 4); plot(t, w, 'LineWidth', 1.2); grid on;
yline(dcgain(Wspd), '--', sprintf('final = %.4f rad/s', dcgain(Wspd)));
title('B1.3 Motor speed for a 1 V step in v_a'); xlabel('Time (s)'); ylabel('\omega (rad/s)'); legend('\omega(t)');
cmp('Final speed (rad/s)', 0.0999, dcgain(Wspd));

%% B2.1 Physical state-space model x = [theta; omega; ia]
A = [0 1 0; 0 -b/J Kt/J; 0 -Kb/La -Ra/La];
B = [0; 0; 1/La];  C = [1 0 0];  D = 0;
sysP = ss(A, B, C, D);
disp('tf(ss) ='); tf(sysP)

%% B2.2 Phase-variable form and eigenvalues
[Ap, Bp, Cp, Dp] = tf2ss(P.Numerator{1}, P.Denominator{1});
% tf2ss returns the controller-canonical form (states in reverse order of Nise phase-variable)
disp('tf2ss A ='); disp(Ap); disp('eig(A physical) ='); disp(eig(A)); disp('eig(A phase-var) ='); disp(eig(Ap));

%% B3.1 Closed loop at K = 1
G1 = Ka*Ks*P;                     % open loop per unit preamp gain
T1 = feedback(1*G1, 1);
disp('Closed-loop poles, K = 1:'); disp(pole(T1));
si = stepinfo(T1); disp(si);
cmp('K=1 %OS', 7.75, si.Overshoot); cmp('K=1 Tp (s)', 2.898, si.PeakTime); cmp('K=1 Ts (s)', 4.532, si.SettlingTime);

%% B3.2 Exact speed vs first-order approximation
pw = sort(abs(pole(Wspd)));               % [slow fast]
Wapp = (dcgain(Wspd)*pw(1))/(s + pw(1));
figure; step(Wspd, Wapp, 4); grid on; legend('exact', 'first-order approx.');
title('B3.2 Speed: exact vs first-order approximation'); xlabel('Time'); ylabel('\omega (rad/s)');
si_ex = stepinfo(Wspd); si_ap = stepinfo(Wapp);
Ts_ex = si_ex.SettlingTime; Ts_ap = si_ap.SettlingTime;
cmp('Speed Ts approx vs exact', Ts_ap, Ts_ex);

%% B4.1 Largest real part vs K
Kgrid = linspace(0, 15, 1501); mr = zeros(size(Kgrid));
for i = 1:numel(Kgrid), mr(i) = max(real(roots(G1.Denominator{1} + Kgrid(i)*G1.Numerator{1}))); end   % 1+KG=0 (works at K=0 too)
ix = find(mr > 0, 1);                    % first gain with a RHP pole
Kcrit = interp1(mr(ix-1:ix), Kgrid(ix-1:ix), 0);
figure; plot(Kgrid, mr, 'LineWidth', 1.2); grid on; yline(0); xline(Kcrit, 'r--', sprintf('K_{crit}=%.3f', Kcrit));
title('B4.1 Largest closed-loop real part vs K'); xlabel('K'); ylabel('max Re(p) (1/s)'); legend('max Re');
cmp('Critical gain', hand.Kcrit, Kcrit);

%% B4.2 Step response just below / above Kcrit
figure; t = 0:0.001:15;
y1 = step(feedback(0.98*Kcrit*G1, 1), t); y2 = step(feedback(1.02*Kcrit*G1, 1), t);
plot(t, y1, t, y2); grid on; legend('0.98 K_{crit}', '1.02 K_{crit}');
title('B4.2 Response near the critical gain'); xlabel('Time (s)'); ylabel('\theta (rad)'); ylim([-2 4]);
tt = t(t > 5); yy = y1(t > 5); locs = find(islocalmax(yy)); wosc = 2*pi/mean(diff(tt(locs)));
cmp('Oscillation freq (rad/s)', hand.wosc, wosc);

%% B5.1 Steady-state errors at K = 1 (lsim) and Kv by dcgain
t = (0:0.01:200)'; T1 = feedback(G1, 1);
e_step = 1 - lsim(T1, ones(size(t)), t);  e_ramp = t - lsim(T1, t, t);  e_par = 0.5*t.^2 - lsim(T1, 0.5*t.^2, t);
Kv = dcgain(minreal(s*G1));
fprintf('e_step(end) = %.4g, e_ramp(end) = %.4f, e_parab(end) = %.1f (growing)\n', e_step(end), e_ramp(end), e_par(end));
cmp('Kv at K=1', 0.9990, Kv); cmp('Ramp error K=1', 1.0010, e_ramp(end));

%% B5.2 Step disturbance, K = 1
% theta = Dist/(1 + K Ka Ks P) * Td   (reference = 0)
Td_cl = minreal(Dist/(1 + 1*G1));
y = step(Td0*Td_cl, 30);
cmp('Disturbance error (rad)', 0.1, -y(end));

%% B5.3 Sensitivity of ramp error to Kt (+/-10 %)
eR = @(KtX) 1/dcgain(minreal(s*Ka*Ks*KtX/(s*((La*s+Ra)*(J*s+b)+KtX*Kb))));
e0 = eR(Kt); ep = eR(1.1*Kt); em = eR(0.9*Kt);
S_num = ((ep - em)/e0)/0.2;
fprintf('ramp error: Kt-10%% %.4f, nominal %.4f, Kt+10%% %.4f\n', em, e0, ep);
cmp('Sensitivity S_e,Kt', -0.9990, S_num);

%% B6.1 Root locus with 10 % OS line
zeta = -log(0.10)/sqrt(pi^2 + log(0.10)^2);
% Root locus drawn from rlocus data on ordinary axes (works in every MATLAB release)
[rl, krl] = rlocus(G1, [linspace(0, 1, 200), logspace(0, 3, 600)]);
th10 = acos(zeta); rr = [0 16];
figure; hold on;
plot(real(rl.'), imag(rl.'), 'b', 'LineWidth', 1.2);
plot(real(pole(G1)), imag(pole(G1)), 'kx', 'MarkerSize', 10, 'LineWidth', 1.5);
plot(-rr*cos(th10), rr*sin(th10), 'r--', -rr*cos(th10), -rr*sin(th10), 'r--');
grid on; axis([-14 3 -8 8]); xlabel('Real axis (s^{-1})'); ylabel('Imaginary axis (s^{-1})');
title('B6.1 Root locus of KG(s) with \zeta = 0.591 (10% OS) line');
h = findobj(gca, 'Type', 'line'); legend(h([end 3 1]), {'KG(s) locus', 'open-loop poles', '\zeta = 0.591'});
bk = roots(polyder(G1.Denominator{1})); disp('Breakaway candidates:'); disp(bk);

%% B6.2 S1 gain (solve on the zeta line rather than clicking)
f = @(r) imag(evalfr(G1, r*exp(1j*(pi - acos(zeta)))));     % angle criterion: G real & negative
r = fzero(f, [1 1.9]);  sd = r*exp(1j*(pi - acos(zeta)));
K_S1 = 1/abs(evalfr(G1, sd));
TS1 = feedback(K_S1*G1, 1); siS1 = stepinfo(TS1);
disp('S1 closed-loop poles:'); disp(pole(TS1));
cmp('S1 gain K', hand.K_S1, K_S1); cmp('S1 %OS', 10, siS1.Overshoot);
cmp('S1 Tp (s)', 2.646, siS1.PeakTime); cmp('S1 Ts (s)', 4.597, siS1.SettlingTime);

%% B7.1 Lead (S2) and lag-lead (S3)
Glead = hand.Kc*(s + hand.zc)/(s + hand.pc);
Glag  = (s + hand.zl)/(s + hand.pl);
Lunc = K_S1*G1;  Llead = Glead*G1;  Lll = Glead*Glag*G1;
Tunc = feedback(Lunc, 1); Tlead = feedback(Llead, 1); Tll = feedback(Lll, 1);
figure; step(Tunc, Tlead, Tll, 8); grid on; legend('uncompensated (S1)', 'lead (S2)', 'lag-lead (S3)');
title('B7.1 Step responses'); xlabel('Time'); ylabel('\theta (rad)');
t = (0:0.01:60)'; figure; hold on;
for Tx = {Tunc, Tlead, Tll}, plot(t, t - lsim(Tx{1}, t, t)); end
grid on; legend('uncompensated', 'lead', 'lag-lead'); ylim([0 1.1]);
title('B7.1 Ramp tracking error'); xlabel('Time (s)'); ylabel('e(t) (rad)');
names = {'uncomp', 'lead', 'lag-lead'}; Ts_ = {Tunc, Tlead, Tll}; Ls_ = {Lunc, Llead, Lll};
for k = 1:3
    i = stepinfo(Ts_{k}); kv = dcgain(minreal(s*Ls_{k}));
    fprintf('%-9s OS=%6.2f%%  Tp=%6.3f  Ts=%6.3f  Kv=%7.3f  e_ramp=%7.4f\n', names{k}, i.Overshoot, i.PeakTime, i.SettlingTime, kv, 1/kv);
end
disp('Lead closed-loop poles / zeros:'); disp(pole(Tlead)); disp(zero(Tlead));
disp('Lag-lead closed-loop poles / zeros:'); disp(pole(Tll)); disp(zero(Tll));

%% B7.2 controlSystemDesigner (interactive; uncomment to open)
% controlSystemDesigner('rlocus', G1, Glead*Glag);

%% B8.1 Bode and margins for S1 design, with asymptotic overlay
w = logspace(-2, 2, 500); [mag, ph] = bode(Lunc, w); mag = squeeze(mag); ph = squeeze(ph);
p_ = sort(abs(pole(Wspd))); KvS1 = dcgain(minreal(s*Lunc));
asym = KvS1./w .* (w < p_(1)) + KvS1*p_(1)./w.^2 .* (w >= p_(1) & w < p_(2)) + KvS1*p_(1)*p_(2)./w.^3 .* (w >= p_(2));
figure; subplot(2,1,1); semilogx(w, 20*log10(mag), w, 20*log10(asym), '--'); grid on; ylabel('Magnitude (dB)');
legend('exact', 'asymptotic'); title('B8.1 Bode plot of KG(j\omega), S1 design');
subplot(2,1,2); semilogx(w, ph); grid on; ylabel('Phase (deg)'); xlabel('Frequency (rad/s)'); legend('exact');
figure; margin(Lunc);
[Gm, Pm, Wpc, Wgc] = margin(Lunc);
cmp('S1 GM (dB)', 19.09, 20*log10(Gm)); cmp('S1 PM (deg)', 54.66, Pm);
cmp('S1 wgc (rad/s)', 1.110, Wgc); cmp('S1 wpc (rad/s)', 4.4744, Wpc);

%% B8.2 Nyquist
% Nyquist drawn from frequency-response data, zoomed near -1 (the integrator makes the full plot huge)
wn = logspace(-1.3, 3, 4000); Gn = squeeze(freqresp(Lunc, wn));
figure; plot(real(Gn), imag(Gn), 'b', real(Gn), -imag(Gn), 'b--', -1, 0, 'r+', 'MarkerSize', 12, 'LineWidth', 1.5); grid on;
axis([-1.5 0.5 -3 3]); xlabel('Real axis'); ylabel('Imaginary axis');
legend('\omega > 0', '\omega < 0', '-1 point', 'Location', 'southwest');
title('B8.2 Nyquist diagram, S1 design (zoomed; crossing at -0.0925)');
fprintf('Real-axis crossing = %.4f  ->  stable for K < %.3f\n', -1/Gm, K_S1*Gm);

%% B8.3 Closed-loop bandwidth
cmp('S1 bandwidth (rad/s)', 1.747, bandwidth(TS1));

%% B9.1 / B9.2 Frequency-response designs
Kv1 = dcgain(minreal(s*G1));
PMreq = atand(2*zeta/sqrt(-2*zeta^2 + sqrt(1 + 4*zeta^4)));
% S4: gain only
w4 = fzero(@(w) angle(evalfr(G1, 1j*w))*180/pi + 180 - PMreq, [0.2 3]); K4 = 1/abs(evalfr(G1, 1j*w4));
L4 = K4*G1;
% S5: lag
K5 = 5/Kv1; w5 = fzero(@(w) angle(evalfr(G1, 1j*w))*180/pi + 180 - (PMreq + 10), [0.2 3]);
a5 = abs(evalfr(K5*G1, 1j*w5)); z5 = w5/10; p5 = z5/a5;
L5 = K5*(p5/z5)*(s + z5)/(s + p5)*G1;
% S6: lead (10 deg correction first, then re-iterated)
K6 = 3/Kv1; [~, pm6] = margin(K6*G1);
for corr = [10 16]
    phm = 50 - pm6 + corr; beta = (1 - sind(phm))/(1 + sind(phm));
    wm = fzero(@(w) 20*log10(abs(evalfr(K6*G1, 1j*w))) + 10*log10(1/beta), [0.5 10]);
    T6 = 1/(wm*sqrt(beta)); L6 = K6/beta*(s + 1/T6)/(s + 1/(beta*T6));
    L6 = L6*G1; [~, pmx] = margin(L6);
    fprintf('S6 corr=%2d deg: phimax=%.2f beta=%.4f wmax=%.3f zero=%.4f pole=%.4f PM=%.2f\n', corr, phm, beta, wm, 1/T6, 1/(beta*T6), pmx);
end
figure; margin(L4); title('B9.1 S4 gain design');
figure; margin(L5); title('B9.1 S5 lag design');
figure; margin(L6); title('B9.1 S6 lead design');
fprintf('S4: K=%.4f   S5: zero=%.5f pole=%.5f Klag=%.4f\n', K4, z5, p5, p5/z5);
for c = {{'S4', L4}, {'S5', L5}, {'S6', L6}}
    [~, pmc] = margin(c{1}{2}); i = stepinfo(feedback(c{1}{2}, 1));
    fprintf('%s: PM=%.2f deg  OS=%.2f%%  Tp=%.3f  Ts=%.3f\n', c{1}{1}, pmc, i.Overshoot, i.PeakTime, i.SettlingTime);
end
figure; step(feedback(L4,1), feedback(L5,1), feedback(L6,1), 30); grid on;
legend('S4 gain', 'S5 lag', 'S6 lead'); title('B9.2 Step responses of frequency-domain designs');

%% B9.3 RL lead (S2) vs Bode lead (S6)
i2 = stepinfo(Tlead); i6 = stepinfo(feedback(L6, 1));
fprintf('S2 lead: Ts=%.3f Kv=%.3f | S6 lead: Ts=%.3f Kv=%.3f\n', i2.SettlingTime, dcgain(minreal(s*Llead)), i6.SettlingTime, dcgain(minreal(s*L6)));

%% B10 Simulink validation (model built programmatically from the ODEs)
% The script draws servo_sim.slx for you (in the current folder). Open it
% afterwards to see the integrator/gain diagram and screenshot it for the report.
if ~license('test', 'Simulink')
    warning('Simulink not available: skipping B10.');
else
mdl = 'servo_sim';
build_servo_model(mdl);
% Ideal lag-lead compensator numbers
Cnum = hand.Kc*conv([1 hand.zc], [1 hand.zl]);  Cden = conv([1 hand.pc], [1 hand.pl]);
assignin('base', 'Cnum', Cnum); assignin('base', 'Cden', Cden);
params = {'Ra',Ra,'La',La,'Kt',Kt,'Kb',Kb,'J',J,'b',b,'Ka',Ka,'Ks',Ks,'Td0',Td0};
for k = 1:2:numel(params), assignin('base', params{k}, params{k+1}); end
res = struct();
for satOn = [0 1]
    assignin('base', 'Vsat', Vmax*(satOn==1) + 1e6*(satOn==0));
    out = sim(mdl, 'StopTime', '15');
    res(satOn+1).t = out.tout; res(satOn+1).th = out.theta; res(satOn+1).va = out.va; res(satOn+1).ia = out.ia;
end
figure; lbl = {'no saturation', '\pm24 V saturation'};
subplot(3,1,1); hold on; for k = 1:2, plot(res(k).t, res(k).th); end; grid on; ylabel('\theta (rad)'); legend(lbl); title('B10.3 Lag-lead design, 1 rad step + 0.01 N\cdotm disturbance at t = 5 s');
subplot(3,1,2); hold on; for k = 1:2, plot(res(k).t, res(k).va); end; grid on; ylabel('v_a (V)'); legend(lbl);
subplot(3,1,3); hold on; for k = 1:2, plot(res(k).t, res(k).ia); end; grid on; ylabel('i_a (A)'); xlabel('Time (s)'); legend(lbl);

% B10.4 Op-amp (standard part values) compensator
zc_op = 1/(330e3*1.5e-6); pc_op = 1/(510e3*0.33e-6); Kc_op = (1.5e-6/0.33e-6)*1.5;
zl_op = 1/(2e6*10e-6);    pl_op = 1/((2e6 + 1e12/51e3)*10e-6);
assignin('base', 'Cnum', Kc_op*conv([1 zc_op], [1 zl_op])); assignin('base', 'Cden', conv([1 pc_op], [1 pl_op]));
assignin('base', 'Vsat', 1e6); out = sim(mdl, 'StopTime', '15');
figure; plot(res(1).t, res(1).th, out.tout, out.theta, '--'); grid on;
legend('ideal lag-lead', 'op-amp (E24 values)'); xlabel('Time (s)'); ylabel('\theta (rad)'); title('B10.4 Ideal vs op-amp compensator');

end   % Simulink check

%% B11 State-feedback (bonus)
fprintf('rank ctrb = %d, rank obsv = %d\n', rank(ctrb(A, B)), rank(obsv(A, C)));
sig = 4/1; wd = sig*tan(acos(zeta)); pdes = [-sig+1j*wd, -sig-1j*wd, -20];
Kf = acker(A, B, pdes); Acl = A - B*Kf; N = -1/(C/Acl*B);
fprintf('K = [%.4f %.4f %.4f], N = %.4f\n', Kf, N);
disp(stepinfo(ss(Acl, B*N, C, 0)));
pobs = [10*pdes(1:2), -200]; Lg = place(A', C', pobs)';
fprintf('L = [%.2f %.2f %.2f]''\n', Lg);
% Observer-based controller: states [x; xhat]
Abig = [A, -B*Kf; Lg*C, A - B*Kf - Lg*C]; Bbig = [B*N; B*N];
Cbig = eye(6); x0 = [0 0 0 0.2 0 0]';      % 0.2 rad initial estimate error in theta
t = 0:0.0005:2; [yb, tb] = lsim(ss(Abig, Bbig, Cbig, 0), ones(size(t)), t, x0);
nm = {'\theta (rad)', '\omega (rad/s)', 'i_a (A)'};
figure; for k = 1:3, subplot(3,1,k); plot(tb, yb(:,k), tb, yb(:,k+3), '--'); grid on; ylabel(nm{k}); legend('true', 'estimate'); end
xlabel('Time (s)'); subplot(3,1,1); title('B11.2 Observer-based state feedback, unit step');

%% ------------------------------------------------------------------------
function build_servo_model(mdl)
% Builds the motor from its differential equations (integrators + gains).
if bdIsLoaded(mdl), close_system(mdl, 0); end
if exist([mdl '.slx'], 'file'), delete([mdl '.slx']); end
new_system(mdl); open_system(mdl);
add = @(blk, name, varargin) add_block(blk, [mdl '/' name], varargin{:});
add('simulink/Sources/Step', 'Ref', 'Time', '0', 'After', '1');
add('simulink/Sources/Step', 'Td', 'Time', '5', 'After', 'Td0');
add('simulink/Math Operations/Gain', 'KsIn', 'Gain', 'Ks');
add('simulink/Math Operations/Sum', 'ErrSum', 'Inputs', '+-');
add('simulink/Continuous/Transfer Fcn', 'Comp', 'Numerator', 'Cnum', 'Denominator', 'Cden');
add('simulink/Math Operations/Gain', 'PowerAmp', 'Gain', 'Ka');
add('simulink/Discontinuities/Saturation', 'Sat', 'UpperLimit', 'Vsat', 'LowerLimit', '-Vsat');
% Electrical: La dia/dt = va - Ra ia - Kb w
add('simulink/Math Operations/Sum', 'Vsum', 'Inputs', '+--');
add('simulink/Math Operations/Gain', 'invLa', 'Gain', '1/La');
add('simulink/Continuous/Integrator', 'Int_ia');
add('simulink/Math Operations/Gain', 'Ra_g', 'Gain', 'Ra');
add('simulink/Math Operations/Gain', 'Kb_g', 'Gain', 'Kb');
% Mechanical: J dw/dt = Kt ia - b w - Td
add('simulink/Math Operations/Gain', 'Kt_g', 'Gain', 'Kt');
add('simulink/Math Operations/Sum', 'Tsum', 'Inputs', '+--');
add('simulink/Math Operations/Gain', 'invJ', 'Gain', '1/J');
add('simulink/Continuous/Integrator', 'Int_w');
add('simulink/Math Operations/Gain', 'b_g', 'Gain', 'b');
add('simulink/Continuous/Integrator', 'Int_th');
add('simulink/Math Operations/Gain', 'KsOut', 'Gain', 'Ks');
add('simulink/Sinks/To Workspace', 'theta', 'VariableName', 'theta', 'SaveFormat', 'Array');
add('simulink/Sinks/To Workspace', 'va', 'VariableName', 'va', 'SaveFormat', 'Array');
add('simulink/Sinks/To Workspace', 'ia', 'VariableName', 'ia', 'SaveFormat', 'Array');
L = @(a, b) add_line(mdl, a, b, 'autorouting', 'on');
L('Ref/1', 'KsIn/1'); L('KsIn/1', 'ErrSum/1'); L('ErrSum/1', 'Comp/1'); L('Comp/1', 'PowerAmp/1');
L('PowerAmp/1', 'Sat/1'); L('Sat/1', 'Vsum/1'); L('Sat/1', 'va/1');
L('Vsum/1', 'invLa/1'); L('invLa/1', 'Int_ia/1'); L('Int_ia/1', 'Ra_g/1'); L('Ra_g/1', 'Vsum/2');
L('Int_ia/1', 'Kt_g/1'); L('Int_ia/1', 'ia/1'); L('Kt_g/1', 'Tsum/1'); L('Td/1', 'Tsum/3');
L('Tsum/1', 'invJ/1'); L('invJ/1', 'Int_w/1'); L('Int_w/1', 'b_g/1'); L('b_g/1', 'Tsum/2');
L('Int_w/1', 'Kb_g/1'); L('Kb_g/1', 'Vsum/3'); L('Int_w/1', 'Int_th/1');
L('Int_th/1', 'KsOut/1'); L('KsOut/1', 'ErrSum/2'); L('Int_th/1', 'theta/1');
set_param(mdl, 'Solver', 'ode45', 'MaxStep', '1e-3', 'SaveTime', 'on', 'ReturnWorkspaceOutputs', 'on');
Simulink.BlockDiagram.arrangeSystem(mdl);
save_system(mdl);
end
