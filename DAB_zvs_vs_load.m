%% DAB_zvs_vs_load.m
% ZVS range (soft-switched edges per cycle, max 8) against load power
% for SPS, EPS and DPS at 170, 200 and 230 V.
% Standalone: needs no toolboxes and no other file from the project.
% Run by pressing Run (MATLAB R2016b or newer: local functions at the end).
% The model code is copied from DAB_stage5_EPS_PSO.m (eps_model, pulse),
% with solve_D2 generalised so that DPS (d on both bridges) also works.
clear; clc; close all;

%% Parameters (same as the report)
p.V2 = 400; p.k = 2; p.fs = 50e3; p.L = 30e-6;
p.izvs = 0.7;                         % ZVS current margin (A)

%% Tables from Section 6.4 (rows 170/200/230 V, columns 200/500/1000/1500/2000 W)
Vlist = [170 200 230];
Pbp   = [200 500 1000 1500 2000];
Dtab_eps = [0.2955 0.2194 0.1677 0.2080 0.2232;
            0.0150 0.0287 0.0727 0.1109 0.1410;
            0.2578 0.2248 0.1298 0.1687 0.1951];
Dtab_dps = [0.59 0.35 0.16 0.16 0.19;
            0.02 0.04 0.07 0.12 0.17;
            0.63 0.38 0.24 0.12 0.16];

%% Sweep
Psweep = 200:25:2000;                 % 10 % to 100 % load
modes  = {'SPS','EPS','DPS'};
Z = zeros(numel(Vlist), numel(modes), numel(Psweep));

for a = 1:numel(Vlist)
    V1 = Vlist(a);
    for b = 1:numel(Psweep)
        Pd = Psweep(b);
        % SPS
        [D2, r] = point(V1, 0, 0, Pd, p);
        Z(a,1,b) = r.zvs;
        % EPS: inner shift on bridge 2 if Vin <= 200 V, on bridge 1 above
        d = interp1(Pbp, Dtab_eps(a,:), Pd, 'linear');
        if V1 > 200, d1 = d; d3 = 0; else, d1 = 0; d3 = d; end
        [D2, r] = point(V1, d1, d3, Pd, p);
        Z(a,2,b) = r.zvs;
        % DPS: same inner shift on both bridges
        d = interp1(Pbp, Dtab_dps(a,:), Pd, 'linear');
        [D2, r] = point(V1, d, d, Pd, p);
        Z(a,3,b) = r.zvs;
    end
end

%% Plot
col = {[0.12 0.47 0.71], [1.00 0.50 0.05], [0.17 0.63 0.17]};
ls  = {'-','--',':'};
figure('Name','ZVS vs load','Position',[100 100 1300 420]);
for a = 1:numel(Vlist)
    subplot(1,3,a); hold on; grid on;
    for m = 1:3
        z = squeeze(Z(a,m,:))' + (m-2)*0.06;     % small offset so lines do not hide each other
        stairs(Psweep, z, ls{m}, 'Color', col{m}, 'LineWidth', 2);
    end
    ylim([-0.3 8.6]); xlim([200 2000]); yticks(0:8);
    xlabel('Output power (W)  [10 % to 100 % load]');
    title(sprintf('Vin = %d V', Vlist(a)));
    if a == 1
        ylabel('ZVS edges per cycle (max 8)');
        legend(modes, 'Location','southeast');
    end
end
sgtitle('ZVS range: soft-switched edges vs load for SPS, EPS and DPS');
saveas(gcf, 'zvs_vs_load.png');

%% Summary printed in the Command Window
fprintf('\n Vin  mode   full 8/8 range   mean count   min count   below 8 between (W)\n');
for a = 1:numel(Vlist)
    for m = 1:3
        z = squeeze(Z(a,m,:))';
        bad = Psweep(z < 8);
        if isempty(bad), rng = 'never'; else, rng = sprintf('%d to %d', bad(1), bad(end)); end
        fprintf('%4d  %s   %10.0f %%   %10.2f   %9d   %s\n', ...
            Vlist(a), modes{m}, 100*mean(z==8), mean(z), min(z), rng);
    end
end

%% Check against Section 7.6 of the report (must print the same numbers)
fprintf('\nCheck at 200 W and 2 kW (SPS EPS DPS), report values in brackets:\n');
chk = {170,[4 8 6],[8 8 8]; 200,[8 6 4],[8 8 8]; 230,[4 8 6],[8 8 6]};
for a = 1:3
    i1 = find(Psweep==200); i2 = find(Psweep==2000);
    fprintf('%d V  200 W: %d %d %d  [%s]   2 kW: %d %d %d  [%s]\n', Vlist(a), ...
        Z(a,:,i1), num2str(chk{a,2}), Z(a,:,i2), num2str(chk{a,3}));
end

%% ===================== functions =====================
function [D2, r] = point(V1, d1, d3, Pd, p)
% Outer shift that gives exactly power Pd for the given inner shifts, then the result
D2 = solve_D2(V1, d1, d3, Pd, p);
r  = eps_model(V1, d1, d3, D2, p);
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
r.P = sum(VP.*iav.*T);
% ZVS : [edge time, rising?, current sign of that leg]
ev = [s1 1 +1; e1 1 -1; s1+.5 0 +1; e1+.5 0 -1; ...
      s3 1 -1; e3 1 +1; s3+.5 0 -1; e3+.5 0 +1];
n = 0;
for q = 1:8
    c   = interp1(th, i, round(mod(ev(q,1),1),12));
    out = ev(q,3)*c;
    if ev(q,2) == 1 && out < -p.izvs, n = n + 1; end
    if ev(q,2) == 0 && out >  p.izvs, n = n + 1; end
end
r.zvs = n;
end