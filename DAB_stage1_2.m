%% DAB_stage1_2.m
% Stage 1: parameters.  Stage 2: SPS calculations (power curve, D needed,
% inductor current waveform, peak/RMS current, backflow, ZVS check).
% Everything is "referred to the primary" (side 1, 200 V).
clear; clc; close all;

%% ---------------- Stage 1: parameters ----------------
V1   = 200;        % port 1 voltage (V)
V2   = 400;        % port 2 voltage (V)
k    = 2;          % transformer ratio N2/N1
fs   = 50e3;       % switching frequency (Hz)
L    = 30e-6;      % series inductance, referred to primary (H)
Pn   = 2000;       % rated power (W)
C1   = 220e-6;     % port 1 capacitor (F)      (used later in Simulink)
C2   = 100e-6;     % port 2 capacitor (F)      (used later in Simulink)
Ron1 = 40e-3;      % side 1 switch resistance (ohm)
Ron2 = 100e-3;     % side 2 switch resistance (ohm)
tdead = 250e-9;    % dead time (s)             (used later in Simulink)

Rload = V2^2/Pn;   % full-load resistor on 400 V port
Th    = 1/(2*fs);  % half switching period

fprintf('Full load resistor = %.1f ohm\n', Rload);
fprintf('Half period Th     = %.1f us\n\n', Th*1e6);

%% ---------------- Stage 2a: power curve ----------------
Pmax = @(v) v*V2*0.25/(2*k*fs*L);          % power at D = 0.5
D = 0:0.005:0.5;
figure('Name','Power curve'); hold on; grid on;
for v = [170 200 230]
    plot(D, v*V2*D.*(1-D)/(2*k*fs*L), 'LineWidth', 1.5);
end
yline(Pn, '--k');
xlabel('D (phase shift)'); ylabel('Power (W)');
legend('V1 = 170 V','V1 = 200 V','V1 = 230 V','2 kW rated','Location','southeast');
title('SPS power vs D');
fprintf('Max power at 170 V = %.0f W, at 200 V = %.0f W\n\n', Pmax(170), Pmax(200));

%% ---------------- Stage 2b: D needed for a given power ----------------
Dreq = @(P,v) (1 - sqrt(1 - 4*P*(2*k*fs*L)/(v*V2)))/2;

%% ---------------- Stage 2c: table over power and input voltage ----------------
Vlist = [170 200 230];
Plist = [0.1 0.2 0.5 1.0]*Pn;
fprintf('%6s %7s %7s %8s %8s %8s %9s %5s %5s\n', ...
        'V1','P(W)','D','Ipk(A)','Irms(A)','Pback(W)','Pcond(W)','ZVS1','ZVS2');
for v = Vlist
    for P = Plist
        d = Dreq(P, v);
        w = sps_wave(v, V2/k, L, fs, d);
        Pcond = w.Irms^2*2*Ron1 + (w.Irms/k)^2*2*Ron2;   % two switches in series per bridge
        fprintf('%6d %7.0f %7.4f %8.2f %8.2f %8.1f %9.1f %5d %5d\n', ...
                v, P, d, w.Ipk, w.Irms, w.Pback, Pcond, w.zvs1, w.zvs2);
    end
end

%% ---------------- Stage 2d: waveform plots ----------------
figure('Name','SPS waveforms');
cases = [200 170];
for n = 1:2
    v = cases(n);  d = Dreq(Pn, v);
    w = sps_wave(v, V2/k, L, fs, d);
    subplot(2,1,n); hold on; grid on;
    plot(w.t*1e6, w.vp, 'b', w.t*1e6, w.vs, 'r', 'LineWidth', 1.2);
    plot(w.t*1e6, w.i*5, 'k', 'LineWidth', 1.8);   % current scaled x5 to share the axis
    xlabel('time (us)'); ylabel('V  /  5 x iL');
    legend('vp (bridge 1)','vs'' (bridge 2, referred)','5 x iL');
    title(sprintf('V1 = %d V, P = 2 kW, D = %.3f, Ipk = %.1f A', v, d, w.Ipk));
end

%% ---------------- Check against the closed formulas ----------------
v = 200; d = Dreq(Pn, v); w = sps_wave(v, V2/k, L, fs, d);
i0_formula   = -(v - (V2/k)*(1-2*d))/(4*fs*L);
P_formula    = v*V2*d*(1-d)/(2*k*fs*L);
fprintf('\nCHECK  i(0): formula %.3f A, numeric %.3f A\n', i0_formula, w.i(1));
fprintf('CHECK  P   : formula %.1f W, numeric %.1f W\n', P_formula, w.P);

%% ---------------- Local function ----------------
function w = sps_wave(V1, V2p, L, fs, D)
% One period of SPS, built piece by piece.
% Segments: [0,D*Th], [D*Th,Th], [Th,Th+D*Th], [Th+D*Th,2*Th]
    Th = 1/(2*fs);
    vp_seg = [ V1   V1  -V1  -V1];
    vs_seg = [-V2p  V2p  V2p -V2p];
    tc = [0, D*Th, Th, Th+D*Th, 2*Th];            % corner times
    dt = diff(tc);

    % half-wave symmetry i(Th) = -i(0) gives the start current
    i0 = -(V1 - V2p*(1-2*D)) / (4*fs*L);
    ic = zeros(1,5);  ic(1) = i0;
    for s = 1:4
        ic(s+1) = ic(s) + (vp_seg(s)-vs_seg(s))/L*dt(s);   % coil rule: di = v*dt/L
    end

    % fine grid for plots, power and backflow
    N  = 4000;
    t  = linspace(0, 2*Th, N+1);  t(end) = [];
    i  = interp1(tc, ic, t);
    vp = zeros(size(t)); vs = zeros(size(t));
    for s = 1:4
        idx = t >= tc(s) & t < tc(s+1);
        vp(idx) = vp_seg(s);  vs(idx) = vs_seg(s);
    end

    % exact RMS from the piece formula  dt*(a^2 + a*b + b^2)/3
    sumsq = 0;
    for s = 1:4
        a = ic(s); b = ic(s+1);
        sumsq = sumsq + dt(s)*(a^2 + a*b + b^2)/3;
    end

    w.t = t; w.i = i; w.vp = vp; w.vs = vs;
    w.P     = mean(vp.*i);                                  % power at bridge 1
    w.Irms  = sqrt(sumsq/(2*Th));
    w.Ipk   = max(abs(ic));
    % backflow: time-average of the negative part of v*i, both bridges
    w.Pback = -mean(min(vp.*i,0)) - mean(min(vs.*i,0));
    w.zvs1  = ic(1) < 0;          % bridge 1 turn-on ZVS
    w.zvs2  = ic(2) > 0;          % bridge 2 turn-on ZVS
end