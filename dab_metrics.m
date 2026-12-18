function r = dab_metrics(t0, t1)
% Reads logA (timeseries: vp, vs, iL) from base workspace.
% Usage:  r = dab_metrics(29e-3, 30e-3);   % 2 kW window
%         r = dab_metrics(9e-3, 10e-3);    % 400 W window (before load step)
    if evalin('base','exist(''logA'',''var'')')
        logA = evalin('base','logA');
    elseif evalin('base','exist(''out'',''var'')')
        out = evalin('base','out');
        if isprop(out,'logA') || any(strcmp(out.who,'logA'))
            logA = out.logA;
        else
            error('out exists but has no logA. Check the To Workspace block name and input wire.');
        end
    else
        error('No logA and no out in workspace. Run the model first.');
    end
    t = logA.Time(:);
    X = squeeze(logA.Data);
    if size(X,1) ~= numel(t), X = X.'; end
    vp = X(:,1); vs = X(:,2); iL = X(:,3);
    k = 2;
    idx = (t >= t0) & (t <= t1);
    vp = vp(idx); vs = vs(idx); iL = iL(idx);

    p1 = vp .* iL;          % power at bridge 1 side
    p2 = vs .* iL / k;      % power at bridge 2 side
    if mean(p2) < 0, p2 = -p2; end
    if mean(p1) < 0, p1 = -p1; end

    r.P_W      = mean(p1);
    r.Ipk_A    = max(abs(iL));
    r.Irms_A   = sqrt(mean(iL.^2));
    r.Back1_W  = -mean(min(p1,0));   % backflow, bridge 1
    r.Back2_W  = -mean(min(p2,0));   % backflow, bridge 2
    r.Back_W   = r.Back1_W + r.Back2_W;

    fprintf('P = %.0f W | Ipk = %.2f A | Irms = %.2f A | Backflow = %.1f W (B1 %.1f, B2 %.1f)\n', ...
        r.P_W, r.Ipk_A, r.Irms_A, r.Back_W, r.Back1_W, r.Back2_W);
end