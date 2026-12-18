%% DAB Stage 5 : EPS (Extended Phase Shift) found with PSO
% Run this whole file (press Run). It needs no toolboxes.
% Local functions are at the end of the file (MATLAB R2016b or newer).
function DAB_stage5_EPS_PSO()
% Run it by typing  DAB_stage5_EPS_PSO  in the Command Window.
% It does not delete your workspace variables.
clc; close all;

%% 1. Parameters (same as before)
p.V2 = 400;  p.k = 2;  p.fs = 50e3;  p.L = 30e-6;
p.izvs = 0.7;      % ZVS needs at least this much current (A) to charge Coss
Ts = 1/p.fs;

%% 2. Check: with inner shifts = 0, the EPS model must give the SPS numbers
fprintf('--- Check: EPS model with D1=D3=0 must equal SPS ---\n');
chk = [200 0.184; 170 0.229; 230 0.154];
for n = 1:3
    r = eps_model(chk(n,1), 0, 0, chk(n,2), p);
    fprintf('Vin %3d V, D=%.3f : P=%5.0f W  Ipk=%5.2f A  Irms=%5.2f A\n', ...
        chk(n,1), chk(n,2), r.P, r.Ipk, r.Irms);
end
fprintf('(Expected: Ipk 12.27 / 17.98 / 15.27 A,  Irms 11.49 / 13.27 / 10.82 A)\n\n');

%% 3. PSO for every load and input voltage
Vlist = [170 200 230];
Plist = [200 500 1000 1500 2000];
nV = numel(Vlist);  nP = numel(Plist);
Dinner = zeros(nV,nP); D2opt = zeros(nV,nP); Bridge = zeros(nV,nP);
SPS = struct('D',cell(nV,nP),'r',cell(nV,nP));
EPS = struct('r',cell(nV,nP));
hist_all = cell(nV,nP);

rng(1);                              % same random numbers every run
for a = 1:nV
    for b = 1:nP
        V1 = Vlist(a);  Pd = Plist(b);
        D2s = solve_D2(V1, 0, 1, Pd, p);            % SPS shift for this power
        s   = eps_model(V1, 0, 0, D2s, p);          % SPS result = the reference
        best = [];
        for br = 1:2                                % inner shift on bridge 1 or 2
            [d, D2, J, h] = pso_inner(V1, Pd, br, p, s);
            if isempty(best) || J < best.J
                best.J = J; best.d = d; best.D2 = D2; best.br = br; best.h = h;
            end
        end
        if best.br == 1
            e = eps_model(V1, best.d, 0, best.D2, p);
        else
            e = eps_model(V1, 0, best.d, best.D2, p);
        end
        Dinner(a,b) = best.d;  D2opt(a,b) = best.D2;  Bridge(a,b) = best.br;
        SPS(a,b).D = D2s;  SPS(a,b).r = s;  EPS(a,b).r = e;
        hist_all{a,b} = best.h;
    end
    fprintf('PSO done for Vin = %d V\n', Vlist(a));
end

%% 4. Result table  (SPS -> EPS)
fprintf('\n Vin   P    bridge  Dinner  D2   | Ipk SPS->EPS | Irms SPS->EPS | Backflow SPS->EPS (W) | ZVS legs\n');
for a = 1:nV
    for b = 1:nP
        s = SPS(a,b).r;  e = EPS(a,b).r;
        fprintf('%4d %5d    B%d    %.3f  %.3f | %5.1f -> %5.1f | %5.2f -> %5.2f | %6.0f -> %5.0f | %d -> %d\n', ...
            Vlist(a), Plist(b), Bridge(a,b), Dinner(a,b), D2opt(a,b), ...
            s.Ipk, e.Ipk, s.Irms, e.Irms, s.Pb, e.Pb, s.zvs, e.zvs);
    end
end

% Percent reduction (simple averages over all 15 points, and at full load)
Pb_s = arrayfun(@(x) x.r.Pb, SPS);   Pb_e = arrayfun(@(x) x.r.Pb, EPS);
Ip_s = arrayfun(@(x) x.r.Ipk, SPS);  Ip_e = arrayfun(@(x) x.r.Ipk, EPS);
Ir_s = arrayfun(@(x) x.r.Irms, SPS); Ir_e = arrayfun(@(x) x.r.Irms, EPS);
fprintf('\nAt 2 kW  : backflow reduction  170V %.0f %%,  200V %.0f %%,  230V %.0f %%\n', ...
    100*(1-Pb_e(1,end)/Pb_s(1,end)), 100*(1-Pb_e(2,end)/Pb_s(2,end)), 100*(1-Pb_e(3,end)/Pb_s(3,end)));
fprintf('At 200 W : backflow reduction  170V %.0f %%,  200V %.0f %%,  230V %.0f %%\n', ...
    100*(1-Pb_e(1,1)/Pb_s(1,1)), 100*(1-Pb_e(2,1)/Pb_s(2,1)), 100*(1-Pb_e(3,1)/Pb_s(3,1)));

save('eps_table.mat','Vlist','Plist','Dinner','D2opt','Bridge','p');

%% 5. Figures
figure('Name','Optimised shifts');
subplot(1,2,1); plot(Plist, Dinner','o-','LineWidth',1.5); grid on;
xlabel('Power (W)'); ylabel('inner shift'); title('Inner shift found by PSO');
legend('170 V','200 V','230 V','Location','best');
subplot(1,2,2); plot(Plist, D2opt','o-','LineWidth',1.5); grid on;
xlabel('Power (W)'); ylabel('outer shift D2'); title('Outer shift (solved for power)');

figure('Name','PSO convergence');
plot(hist_all{1,1},'LineWidth',1.5); hold on; plot(hist_all{3,1},'LineWidth',1.5);
plot(hist_all{2,5},'LineWidth',1.5); grid on;
xlabel('iteration'); ylabel('best cost J');
legend('170 V, 200 W','230 V, 200 W','200 V, 2 kW'); title('PSO convergence');

figure('Name','SPS vs EPS : backflow and peak current');
subplot(1,2,1); plot(Plist, Pb_s','--o', Plist, Pb_e','-s','LineWidth',1.3); grid on;
xlabel('Power (W)'); ylabel('Backflow power (W)'); title('Backflow  (dashed = SPS, solid = EPS)');
subplot(1,2,2); plot(Plist, Ip_s','--o', Plist, Ip_e','-s','LineWidth',1.3); grid on;
xlabel('Power (W)'); ylabel('Peak coil current (A)'); title('Peak current');

% Waveforms for one case : 170 V, 200 W
a = 1; b = 1;
sR = SPS(a,b).r;  eR = EPS(a,b).r;
figure('Name','Waveforms 170 V 200 W');
subplot(2,1,1); plot(sR.th*Ts*1e6, sR.i,'LineWidth',1.5); hold on;
plot(eR.th*Ts*1e6, eR.i,'LineWidth',1.5); grid on;
xlabel('time (us)'); ylabel('i_L (A)'); legend('SPS','EPS'); title('Coil current, 170 V, 200 W');
subplot(2,1,2); stairs([sR.th(1:end-1) 1]*Ts*1e6, [sR.vp sR.vp(end)]); hold on;
stairs([eR.th(1:end-1) 1]*Ts*1e6, [eR.vp eR.vp(end)]);
stairs([eR.th(1:end-1) 1]*Ts*1e6, [eR.vs eR.vs(end)]); grid on;
xlabel('time (us)'); ylabel('V'); legend('Bridge 1 (SPS)','Bridge 1 (EPS)','Bridge 2 (EPS, on primary side)');

%% 6. Table for Simulink : inner shift against Vin and power
% Rule: Vin <= 200 V -> inner shift on Bridge 2 (d3),  Vin > 200 V -> Bridge 1 (d1)
Dtab = zeros(nV,nP);
for ia = 1:nV
    for ib = 1:nP
        V1t = Vlist(ia);  Pt = Plist(ib);
        brt = 2 - (V1t > 200);
        D2t = solve_D2(V1t, 0, 1, Pt, p);
        st  = eps_model(V1t, 0, 0, D2t, p);
        Dtab(ia,ib) = pso_inner(V1t, Pt, brt, p, st);
    end
end
Vbp = Vlist;  Pbp = Plist;
assignin('base','Dtab',Dtab);  assignin('base','Vbp',Vbp);  assignin('base','Pbp',Pbp);
save('eps_lookup.mat','Dtab','Vbp','Pbp');
disp('Lookup table (rows = Vin 170/200/230 V, columns = P 200/500/1000/1500/2000 W):');
disp(Dtab);
end

%% ===================== functions =====================
function y = pulse(t, s, e)
% 1 when t is inside the pulse that starts at s and ends at e (fractions of a period)
t = mod(t,1);  s = mod(s,1);  e = mod(e,1);
if s < e
    y = double(t >= s & t < e);
else
    y = double(t >= s | t < e);
end
end

function r = eps_model(V1, D1, D3, D2, p)
% Steady-state model of the DAB with inner shifts.
% D1 : inner shift of bridge 1,  D3 : inner shift of bridge 2,  D2 : shift between pulse centres
% D1 = D3 = 0 is plain SPS.
V2p = p.V2/p.k;  Ts = 1/p.fs;
w1 = 0.5*(1-D1);  w3 = 0.5*(1-D3);                 % pulse widths
s1 = 0.25 - w1/2;  e1 = 0.25 + w1/2;               % bridge 1 positive pulse
c3 = 0.25 + D2/2;  s3 = c3 - w3/2;  e3 = c3 + w3/2; % bridge 2 positive pulse
ed = mod([s1 e1 s1+.5 e1+.5 s3 e3 s3+.5 e3+.5], 1);
th = unique(round([0 0.5 1 ed], 12));              % all switching moments
mid = (th(1:end-1) + th(2:end))/2;
dth = diff(th);
vp = V1 *(pulse(mid,s1,e1) - pulse(mid,s1+.5,e1+.5));
vs = V2p*(pulse(mid,s3,e3) - pulse(mid,s3+.5,e3+.5));
vL = vp - vs;                                       % voltage across the coil
dhalf = sum(vL(mid<0.5).*dth(mid<0.5))*Ts/p.L;
i0 = -dhalf/2;                                      % half-wave symmetry: i(T/2) = -i(0)
i  = [i0, i0 + cumsum(vL.*dth*Ts/p.L)];             % current at each switching moment

% cut every segment where the current crosses zero
T = []; A1 = []; A2 = []; VP = []; VS = [];
for j = 1:numel(dth)
    a = i(j);  b = i(j+1);
    if a*b < 0
        f = a/(a-b);
        T  = [T  dth(j)*f  dth(j)*(1-f)];
        A1 = [A1 a 0];   A2 = [A2 0 b];
        VP = [VP vp(j) vp(j)];   VS = [VS vs(j) vs(j)];
    else
        T = [T dth(j)];  A1 = [A1 a];  A2 = [A2 b];  VP = [VP vp(j)];  VS = [VS vs(j)];
    end
end
iav = (A1 + A2)/2;
r.P    = sum(VP.*iav.*T);
r.Pb   = -sum(min(VP.*iav,0).*T) - sum(min(VS.*iav,0).*T);   % backflow power
r.Irms = sqrt(sum(T.*(A1.^2 + A1.*A2 + A2.^2)/3));
r.Ipk  = max(abs(i));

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
r.th = th;  r.i = i;  r.vp = vp;  r.vs = vs;
end

function D2 = solve_D2(V1, d, br, Pd, p)
% Find the outer shift D2 that gives exactly the power Pd (bisection between 0 and 0.5)
lo = 0;  hi = 0.5;
if br == 1, rhi = eps_model(V1, d, 0, hi, p); else, rhi = eps_model(V1, 0, d, hi, p); end
if rhi.P < Pd, D2 = NaN; return; end
for it = 1:25
    m = (lo + hi)/2;
    if br == 1, rm = eps_model(V1, d, 0, m, p); else, rm = eps_model(V1, 0, d, m, p); end
    if rm.P < Pd, lo = m; else, hi = m; end
end
D2 = (lo + hi)/2;
end

function [J, D2] = cost_inner(V1, d, br, Pd, p, s)
% Cost of one particle (one inner shift value)
D2 = solve_D2(V1, d, br, Pd, p);
if isnan(D2), J = 1e3; return; end
if br == 1, r = eps_model(V1, d, 0, D2, p); else, r = eps_model(V1, 0, d, D2, p); end
J = 0.4*r.Pb/max(s.Pb,1) + 0.3*r.Ipk/s.Ipk + 0.3*r.Irms/s.Irms + 0.1*(8-r.zvs)/8;
end

function [g, D2, gj, h] = pso_inner(V1, Pd, br, p, s)
% Particle swarm over the inner shift d in [0, 0.9]
n = 12;  it = 25;
x = rand(1,n)*0.9;  x(1) = 0;                       % one particle starts at plain SPS
v = zeros(1,n);  pb = x;  pj = zeros(1,n);
for q = 1:n, pj(q) = cost_inner(V1, x(q), br, Pd, p, s); end
[gj, k] = min(pj);  g = pb(k);  h = zeros(1,it);
for t = 1:it
    w = 0.9 - 0.5*t/it;
    v = w*v + 1.5*rand(1,n).*(pb - x) + 1.5*rand(1,n).*(g - x);
    x = min(max(x + v, 0), 0.9);
    for q = 1:n
        j = cost_inner(V1, x(q), br, Pd, p, s);
        if j < pj(q), pj(q) = j; pb(q) = x(q); end
    end
    [m, k] = min(pj);
    if m < gj, gj = m; g = pb(k); end
    h(t) = gj;
end
[~, D2] = cost_inner(V1, g, br, Pd, p, s);
end