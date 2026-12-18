function r = dab_zvs(t0, t1)
% Counts ZVS switching edges per cycle (max 8) from logA (vp, vs, iL).
% Rule: a rising bridge voltage needs iL<0 (bridge 1) / iL>0 (bridge 2),
%       a falling bridge voltage needs the opposite sign. Margin 0.5 A.
% Usage:  r = dab_zvs(29e-3, 30e-3);
    if evalin('base','exist(''logA'',''var'')')
        logA = evalin('base','logA');
    else
        out = evalin('base','out'); logA = out.logA;
    end
    V1 = evalin('base','V1'); V2 = evalin('base','V2'); fs = evalin('base','fs');
    t = logA.Time(:);
    X = squeeze(logA.Data);
    if size(X,1) ~= numel(t), X = X.'; end
    idx = (t >= t0) & (t <= t1);
    vp = X(idx,1); vs = X(idx,2); iL = X(idx,3);
    imargin = 0.5;
    cycles = (t1 - t0) * fs;

    if mean(vp .* iL) < 0, iL = -iL; end   % make iL sign match the power direction
    if mean(vs .* iL) < 0, vs = -vs; end   % make bridge-2 polarity match too

    [z1, n1] = count_edges(vp, iL, V1, -1, imargin);   % bridge 1: rising needs i<0
    [z2, n2] = count_edges(vs, iL, V2, +1, imargin);   % bridge 2: rising needs i>0

    r.zvs_per_cycle   = (z1 + z2) / cycles;
    r.edges_per_cycle = (n1 + n2) / cycles;
    r.zvs_B1 = z1 / cycles; r.zvs_B2 = z2 / cycles;
    fprintf('ZVS edges per cycle = %.2f of %.2f  (bridge 1: %.2f, bridge 2: %.2f)\n', ...
        r.zvs_per_cycle, r.edges_per_cycle, r.zvs_B1, r.zvs_B2);
end

function [nz, ne] = count_edges(v, i, Vunit, sgn, imargin)
    dv = diff(v);
    pos = find(abs(dv) > 0.4*Vunit);
    nz = 0; ne = 0;
    for m = 1:numel(pos)
        n = pos(m);
        ev = round(abs(dv(n)) / Vunit);      % 1 leg edge, or 2 legs at once
        ev = max(ev,1);
        ic = mean(i(max(n-1,1):min(n+1,numel(i))));
        up = dv(n) > 0;
        if up, ok = (sgn*ic > imargin) ; else, ok = (-sgn*ic > imargin); end
        % sgn = -1 for bridge 1: up needs ic < -imargin
        ne = ne + ev;
        if ok, nz = nz + ev; end
    end
end