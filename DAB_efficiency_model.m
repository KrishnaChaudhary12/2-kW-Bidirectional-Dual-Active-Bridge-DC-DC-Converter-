%% DAB_efficiency_model.m
% Efficiency against load for SPS, EPS and DPS at 170, 200 and 230 V,
% with a simple loss model: switch conduction, winding/inductor copper,
% switching (hard and soft edges), gate drive and core loss.
% Standalone: needs no toolbox and no other file from the project.
% Run by pressing Run (MATLAB R2018b or newer: sgtitle and local functions).
% The waveform model (eps_model, pulse_fn, solve_D2) is the one used in
% DAB_zvs_vs_load.m, extended to also return the RMS current and the current
% at each of the 8 switching edges.
%
% IMPORTANT: the loss parameters below are ASSUMED typical values for a
% 200 V / 650 V class MOSFET and an E65 ferrite core. They are not from a
% real datasheet. They are listed in the report (Section 7.7).
clear; clc; close all;

%% Converter parameters (same as the report)
p.V2 = 400; p.k = 2; p.fs = 50e3; p.L = 30e-6;
p.izvs = 0.7;                         % ZVS current margin (A)

%% Assumed loss parameters
q.Ron1 = 40e-3;   q.Ron2 = 100e-3;    % MOSFET on-resistance, bridge 1 / bridge 2 (as in the Simulink model)
q.Rw1  = 15e-3;   q.Rw2  = 60e-3;     % transformer winding resistance, primary / secondary (ohm, own side)
q.RL   = 25e-3;                       % series inductor copper resistance (ohm)
q.tsw  = 30e-9;                       % voltage and current overlap time of a hard edge (s)
q.tf   = 15e-9;                       % current fall time at turn-off (s)
q.td   = 250e-9;                      % dead time (s)
q.Vf   = 0.9;                         % body diode voltage (V)
q.Coss1 = 300e-12; q.Coss2 = 100e-12; % effective output capacitance, bridge 1 / bridge 2 (F)
q.Qg   = 40e-9;   q.Vg = 12;          % gate charge (C) and gate voltage (V) of each of the 8 MOSFETs
q.N1   = 12;      q.Ae = 5.3e-4;      % transformer primary turns, core area (m^2)
q.Ve   = 79.5e-6;                     % core volume (m^3)
q.kc   = 0.78; q.alpha = 1.5; q.beta = 2.6;   % Steinmetz constants of a power ferrite
q.PLcore = 2.0;                       % inductor core loss (W), assumed constant

%% Shift tables from Section 6.4 (rows 170/200/230 V, columns 200/500/1000/1500/2000 W)
Vlist = [170 200 230];
Pbp   = [200 500 1000 1500 2000];
Dtab_eps = [0.2955 0.2194 0.1677 0.2080 0.2232;
            0.0150 0.0287 0.0727 0.1109 0.1410;
            0.2578 0.2248 0.1298 0.1687 0.1951];
Dtab_dps = [0.59 0.35 0.16 0.16 0.19;
            0.02 0.04 0.07 0.12 0.17;
            0.63 0.38 0.24 0.12 0.16];

%% Sweep: 200 W to 2 kW in steps of 100 W
Psweep = 200:100:2000;
modes  = {'SPS','EPS','DPS'};
nV = numel(Vlist); nM = numel(modes); nP = numel(Psweep);
eta  = zeros(nV, nM, nP);             % efficiency in %
Ltot = zeros(nV, nM, nP);             % total loss in W
Lbrk = zeros(nV, nM, nP, 5);          % breakdown: conduction, winding, switching, gate, core

for a = 1:nV
    V1 = Vlist(a);
    for b = 1:nP
        Pd = Psweep(b);
        for m = 1:nM
            if m == 1
                d1 = 0; d3 = 0;                               % SPS
            elseif m == 2
                d = interp1(Pbp, Dtab_eps(a,:), Pd, 'linear'); % EPS: inner shift on one bridge
                if V1 > 200, d1 = d; d3 = 0; else, d1 = 0; d3 = d; end
            else
                d = interp1(Pbp, Dtab_dps(a,:), Pd, 'linear'); % DPS: same shift on both bridges
                d1 = d; d3 = d;
            end
            D2 = solve_D2(V1, d1, d3, Pd, p);
            r  = eps_model(V1, d1, d3, D2, p);
            L  = loss_model(V1, r, q, p);
            Lbrk(a,m,b,:) = [L.cond L.wind L.sw L.gate L.core];
            Ltot(a,m,b)   = L.tot;
            eta(a,m,b)    = 100*Pd/(Pd + L.tot);
        end
    end
end

%% Plot 1: efficiency against load
col = {[0.12 0.47 0.71], [1.00 0.50 0.05], [0.17 0.63 0.17]};
ls  = {'-','--',':'};
figure('Name','Efficiency vs load','Position',[100 100 1300 420]);
for a = 1:nV
    subplot(1,3,a); hold on; grid on;
    for m = 1:nM
        plot(Psweep, squeeze(eta(a,m,:)), ls{m}, 'Color', col{m}, 'LineWidth', 2);
    end
    plot([200 2000], [95 95], 'k-.', 'LineWidth', 1);
    xlim([200 2000]); ylim([88 100]);
    xlabel('Output power (W)'); title(sprintf('Vin = %d V', Vlist(a)));
    if a == 1
        ylabel('Efficiency (%)'); legend([modes {'95 % target'}], 'Location','southeast');
    end
end
sgtitle('Efficiency against load with the assumed loss model');
saveas(gcf, 'efficiency_vs_load.png');

%% Plot 2: loss breakdown at 2 kW
figure('Name','Loss breakdown 2 kW','Position',[100 100 900 450]);
labels = cell(1, nV*nM); B = zeros(nV*nM, 5); n = 0;
for a = 1:nV
    for m = 1:nM
        n = n + 1;
        labels{n} = sprintf('%d V %s', Vlist(a), modes{m});
        B(n,:) = squeeze(Lbrk(a,m,end,:))';
    end
end
bar(B, 'stacked'); grid on;
set(gca, 'XTick', 1:n, 'XTickLabel', labels, 'XTickLabelRotation', 45);
ylabel('Loss at 2 kW (W)');
legend({'switch conduction','windings + inductor copper','switching','gate drive','core'}, 'Location','northwest');
title('Loss breakdown at rated power');
saveas(gcf, 'loss_breakdown_2kW.png');

%% Table printed in the Command Window
cols = [200 500 1000 1500 2000];
fprintf('\nEfficiency (%%) at 200 / 500 / 1000 / 1500 / 2000 W\n');
fprintf(' Vin  mode      200     500    1000    1500    2000\n');
for a = 1:nV
    for m = 1:nM
        fprintf('%4d  %s  ', Vlist(a), modes{m});
        for c = 1:numel(cols)
            fprintf('%7.2f ', eta(a,m,Psweep==cols(c)));
        end
        fprintf('\n');
    end
end

fprintf('\nLoss at 2 kW (W): conduction, winding, switching, gate, core, total\n');
for a = 1:nV
    for m = 1:nM
        x = squeeze(Lbrk(a,m,end,:))';
        fprintf('%4d  %s  %6.1f %6.1f %6.1f %6.2f %6.1f %7.1f\n', Vlist(a), modes{m}, x, sum(x));
    end
end

%% Margin against the 95 % target at 2 kW
budget = 2000*(1/0.95 - 1);
fprintf('\nTotal loss allowed at 2 kW for 95 %%: %.1f W\n', budget);
fprintf('Loss of the worst case at 2 kW: %.1f W  (margin %.1f W)\n', ...
    max(max(Ltot(:,:,end))), budget - max(max(Ltot(:,:,end))));

%% Check against the Simulink result (conduction only, SPS, 200 V, 2 kW)
r  = eps_model(200, 0, 0, solve_D2(200, 0, 0, 2000, p), p);
Pc = 2*q.Ron1*r.irms^2 + 2*q.Ron2*(r.irms/p.k)^2;
fprintf('\nCheck: switch conduction only, SPS, 200 V, 2 kW: %.2f %%  (Simulink: 99.07 %%)\n', 100*2000/(2000+Pc));

%% ===================== functions =====================
function L = loss_model(V1, r, q, p)
% Losses for one operating point (r from eps_model)
I = r.irms;                                        % RMS inductor current (bridge 1 side)
L.cond = 2*q.Ron1*I^2 + 2*q.Ron2*(I/p.k)^2;        % two switches in series conduct in each bridge
L.wind = q.Rw1*I^2 + q.Rw2*(I/p.k)^2 + q.RL*I^2;
sw = 0;
for n = 1:8
    isB1 = r.edge(n,1); Ic = r.edge(n,2); soft = r.edge(n,3);
    if isB1, V = V1;   Ie = Ic;       C = q.Coss1;
    else,    V = p.V2; Ie = Ic/p.k;   C = q.Coss2; end
    if soft
        E = 0.5*V*Ie*q.tf + q.Vf*Ie*q.td;          % turn-off loss + diode conduction in the dead time
    else
        E = 0.5*V*Ie*q.tsw + C*V^2;                % overlap loss + output capacitance energy
    end
    sw = sw + E*p.fs;
end
L.sw   = sw;
L.gate = 8*q.Qg*q.Vg*p.fs;
Bpk    = V1/(4*q.N1*q.Ae*p.fs);                    % peak flux density of the transformer (T)
L.core = q.kc*p.fs^q.alpha*Bpk^q.beta*q.Ve + q.PLcore;
L.tot  = L.cond + L.wind + L.sw + L.gate + L.core;
end

function D2 = solve_D2(V1, d1, d3, Pd, p)
% Bisection for the outer shift D2 (0 to 0.5) that delivers Pd
lo = 0; hi = 0.5;
if eps_model(V1, d1, d3, hi, p).P < Pd, D2 = NaN; return; end
for it = 1:40
    m = (lo + hi)/2;
    if eps_model(V1, d1, d3, m, p).P < Pd, lo = m; else, hi = m; end
end
D2 = (lo + hi)/2;
end

function y = pulse_fn(t, s, e)
% 1 while t is inside the pulse that starts at s and ends at e (fractions of a period)
t = mod(t,1); s = mod(s,1); e = mod(e,1);
if s < e
    y = double(t >= s & t < e);
else
    y = double(t >= s | t < e);
end
end

function r = eps_model(V1, D1, D3, D2, p)
% Steady-state model of the DAB with inner shifts D1 (bridge 1) and D3 (bridge 2)
% and outer shift D2 (between pulse centres). D1 = D3 = 0 is plain SPS.
V2p = p.V2/p.k; Ts = 1/p.fs;
w1 = 0.5*(1-D1); w3 = 0.5*(1-D3);
s1 = 0.25 - w1/2; e1 = 0.25 + w1/2;
c3 = 0.25 + D2/2; s3 = c3 - w3/2; e3 = c3 + w3/2;
ed  = mod([s1 e1 s1+.5 e1+.5 s3 e3 s3+.5 e3+.5], 1);
th  = unique(round([0 0.5 1 ed], 12));
mid = (th(1:end-1) + th(2:end))/2;
dth = diff(th);
vp = V1 *(pulse_fn(mid,s1,e1) - pulse_fn(mid,s1+.5,e1+.5));
vs = V2p*(pulse_fn(mid,s3,e3) - pulse_fn(mid,s3+.5,e3+.5));
vL = vp - vs;
dhalf = sum(vL(mid<0.5).*dth(mid<0.5))*Ts/p.L;
i0 = -dhalf/2;                                   % half-wave symmetry
i  = [i0, i0 + cumsum(vL.*dth*Ts/p.L)];          % current at each switching moment
% split every segment where the current crosses zero
T = []; A1 = []; A2 = []; VP = [];
for j = 1:numel(dth)
    a = i(j); b = i(j+1);
    if a*b < 0
        f = a/(a-b);
        T = [T dth(j)*f dth(j)*(1-f)]; A1 = [A1 a 0]; A2 = [A2 0 b]; VP = [VP vp(j) vp(j)];
    else
        T = [T dth(j)]; A1 = [A1 a]; A2 = [A2 b]; VP = [VP vp(j)];
    end
end
iav = (A1 + A2)/2;
r.P    = sum(VP.*iav.*T);
r.irms = sqrt(sum(T.*(A1.^2 + A1.*A2 + A2.^2)/3));   % RMS of the piecewise-linear current
% edges: [edge time, rising?, current sign of that leg]
ev = [s1 1 +1; e1 1 -1; s1+.5 0 +1; e1+.5 0 -1; ...
      s3 1 -1; e3 1 +1; s3+.5 0 -1; e3+.5 0 +1];
r.edge = zeros(8,3);                              % [is bridge 1, |current at edge|, soft switched]
for n = 1:8
    c   = interp1(th, i, round(mod(ev(n,1),1),12));
    out = ev(n,3)*c;
    soft = (ev(n,2) == 1 && out < -p.izvs) || (ev(n,2) == 0 && out > p.izvs);
    r.edge(n,:) = [n <= 4, abs(c), soft];
end
end