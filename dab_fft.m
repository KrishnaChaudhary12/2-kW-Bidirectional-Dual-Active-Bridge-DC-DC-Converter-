function r = dab_fft(t0, t1, tag)
% FFT and THD of the inductor current iL from logA (vp, vs, iL).
% Window must hold a whole number of 50 kHz cycles, e.g. 29e-3 to 30e-3.
% Usage:  r = dab_fft(29e-3, 30e-3, 'SPS 200 V');
    if evalin('base','exist(''logA'',''var'')')
        logA = evalin('base','logA');
    else
        out = evalin('base','out'); logA = out.logA;
    end
    fs = evalin('base','fs');
    t = logA.Time(:);
    X = squeeze(logA.Data);
    if size(X,1) ~= numel(t), X = X.'; end
    iL = X(:,3);

    ncyc = round((t1 - t0) * fs);
    N = ncyc * 400;                        % 400 samples per cycle
    tu = linspace(t0, t0 + ncyc/fs, N+1); tu(end) = [];
    iu = interp1(t, iL, tu, 'linear');

    Y = fft(iu) / N;
    amp = 2 * abs(Y(1:N/2));               % amplitude of each frequency bin
    f = (0:N/2-1) * (fs / ncyc);           % bin frequency in Hz
    h = (1:40);                            % harmonics 1..40 of 50 kHz
    Ih = amp(ncyc*h + 1);                  % amplitude at h*fs

    r.I1_A = Ih(1);
    r.THD_pct = 100 * sqrt(sum(Ih(2:end).^2)) / Ih(1);
    r.Ih = Ih;
    fprintf('%s: I1 = %.2f A (peak) | THD = %.2f %% | 3rd = %.2f A, 5th = %.2f A\n', ...
        tag, r.I1_A, r.THD_pct, Ih(3), Ih(5));

    figure('Name',['FFT iL ' tag]);
    bar(h(1:15), Ih(1:15)); grid on;
    xlabel('Harmonic number (x 50 kHz)'); ylabel('Amplitude (A)');
    title(['Inductor current spectrum, ' tag]);
end