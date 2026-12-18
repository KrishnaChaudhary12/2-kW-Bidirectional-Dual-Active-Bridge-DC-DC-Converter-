function r = dab_eff(t0, t1, Rl)
% Efficiency from logB (timeseries: Iin, Vout) in the base workspace or out.
% Usage:  r = dab_eff(29e-3, 30e-3, 80);    % 2 kW window, load 80 ohm
%         r = dab_eff(9e-3, 10e-3, 400);    % 400 W window, load 400 ohm
    if evalin('base','exist(''logB'',''var'')')
        logB = evalin('base','logB');
    elseif evalin('base','exist(''out'',''var'')')
        out = evalin('base','out');
        logB = out.logB;
    else
        error('No logB found. Run the model first.');
    end
    V1 = evalin('base','V1');
    t = logB.Time(:);
    X = squeeze(logB.Data);
    if size(X,1) ~= numel(t), X = X.'; end
    Iin = X(:,1); Vo = X(:,2);
    idx = (t >= t0) & (t <= t1);
    Iin = Iin(idx); Vo = Vo(idx);

    Pin  = V1 * mean(Iin);
    Pout = mean(Vo.^2) / Rl;
    if Pin < 0, Pin = -Pin; end   % in case the current sensor is reversed

    r.Pin_W = Pin;
    r.Pout_W = Pout;
    r.Eff_pct = 100 * Pout / Pin;
    r.Loss_W = Pin - Pout;
    fprintf('V1 = %g | Pin = %.0f W | Pout = %.0f W | Loss = %.1f W | Efficiency = %.2f %%\n', ...
        V1, r.Pin_W, r.Pout_W, r.Loss_W, r.Eff_pct);
end