%% ========================================================================
%  Analog Communications - Final Project
%  PART A : Multi-channel voice FDM system with SSB (USSB) modulation
%  ------------------------------------------------------------------------
%  HOW TO RUN
%   Put voice1.wav, voice2.wav, voice3.wav, voice4.wav in the SAME folder
%   as this file, then press Run. All figures are shown and the important
%   sounds are played at the end.
%  Needs: Signal Processing Toolbox (hilbert, pwelch, fir1, butter, ...)
%  Figure windows are named as in the report (Part A - Figure 1 ... 9).
% =========================================================================
clear; close all; clc;
rng(1);                                         % reproducible noise

%% ---------------------------- Parameters --------------------------------
fs      = 96e3;                 % system sampling frequency (Hz)
Nch     = 4;                    % number of voice channels
fc      = [12 16 20 24]*1e3;    % default subcarriers (4 kHz slots)
fLow    = 300;                  % voice band lower edge (Hz)
fHigh   = 3400;                 % voice band upper edge (Hz)
B       = fHigh - fLow;         % message bandwidth 3.1 kHz
Tclip   = 10;                   % seconds used from every clip
SNRs    = [30 20 10];           % channel SNR values (dB)

voiceFiles = {'voice1.wav', 'voice2.wav', 'voice3.wav', 'voice4.wav'};
figDir     = 'figures';                    % used only if saveOutputs = true
resDir     = 'results';
wavDir     = fullfile(resDir, 'audio_A');

%% --------------------------- Run options ---------------------------------
playSounds  = true;    % true  -> play the important sounds at the end
saveOutputs = false;   % true  -> ALSO save figures (.png), audio (.wav) and
                       %          tables (.tex) in folders next to this file
setappdata(0, 'saveOutputs', saveOutputs);

%% ================= A.3 step 1: prepare the messages ======================
fprintf('\n=== Step 1: preparing the messages ===\n');
N = round(Tclip*fs);
t = (0:N-1).' / fs;
m = zeros(N, Nch);
for k = 1:Nch
    fn = find_audio(voiceFiles{k});
    if ~isempty(fn)
        [x, fsx] = audioread(fn);
        x = mean(x, 2);                          % stereo -> mono
        if fsx ~= fs, x = resample(x, fs, fsx); end
        fprintf('  loaded %s (fs = %d Hz)\n', fn, fsx);
    else
        warning('%s not found -> synthetic voice-like signal used.', voiceFiles{k});
        x = synth_voice(Tclip, fs, k);
    end
    x = x(:);
    if length(x) < N, x = [x; zeros(N - length(x), 1)]; else, x = x(1:N); end
    x = x - mean(x);
    x = ideal_filter(x, fs, fLow, fHigh);        % band-limit to 300-3400 Hz
    m(:, k) = x / max(abs(x));                   % normalise: peak = 1
end
for k = 1:Nch
    write_wav(fullfile(wavDir, sprintf('ch%d_original.wav', k)), m(:, k), fs);
end

% ---- Figure 1: time domain and spectrum of each message -----------------
fig = figure('Name', 'Part A - Figure 1', 'Position', [40 40 1100 850]);
for k = 1:Nch
    subplot(Nch, 2, 2*k-1);
    plot(t, m(:, k)); grid on; xlim([0 Tclip]);
    xlabel('Time (s)'); ylabel('Amplitude (V)');
    title(sprintf('Message m_%d(t) - time domain', k));
    subplot(Nch, 2, 2*k);
    [f, P] = psd_db(m(:, k), fs);
    plot(f/1e3, P); grid on; xlim([0 5]); ylim(max(P) + [-80 5]);
    xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
    title(sprintf('Spectrum of m_%d (band-limited 0.3-3.4 kHz)', k));
end
save_fig(fig, figDir, 'Fig01_original_messages');

%% ============ A.3 step 2: SSB (USSB) by the Hilbert method ===============
fprintf('\n=== Step 2: USSB generation (Hilbert method) ===\n');
U = zeros(N, Nch);
for k = 1:Nch
    U(:, k) = ssb_mod(m(:, k), fc(k), fs, 'upper');
end

%% ======== A.3 step 3: verify SSB with the filter (DSB-SC + BPF) method ===
fprintf('\n=== Step 3: SSB verification (filter method) ===\n');
k0   = 1;
dsb  = m(:, k0) .* cos(2*pi*fc(k0)*t);                  % DSB-SC
ussbF = 2 * ideal_filter(dsb, fs, fc(k0), fs/2);        % keep upper sideband
ussbH = U(:, k0);                                       % Hilbert method
errSSB = 10*log10(sum((ussbF - ussbH).^2) / sum(ussbH.^2));
[bwDSB, loD, hiD] = bw_extent(dsb,   fs, 60);
[bwSSB, loS, hiS] = bw_extent(ussbH, fs, 60);
fprintf('  difference filter vs Hilbert method : %.1f dB\n', errSSB);
fprintf('  DSB occupies %.2f-%.2f kHz -> %.2f kHz\n', loD/1e3, hiD/1e3, bwDSB/1e3);
fprintf('  SSB occupies %.2f-%.2f kHz -> %.2f kHz\n', loS/1e3, hiS/1e3, bwSSB/1e3);
fprintf('  measured from the carrier: SSB %.2f kHz vs DSB %.2f kHz (ratio %.3f)\n', ...
        (hiS - fc(k0))/1e3, (hiD - loD)/1e3, (hiS - fc(k0))/(hiD - loD));

% ---- Figure 2: SSB spectrum, filter method vs Hilbert method ------------
fig = figure('Name', 'Part A - Figure 2', 'Position', [40 40 1000 700]);
subplot(2, 1, 1);
[f, P] = psd_db(dsb, fs);
plot(f/1e3, P, 'Color', [0.5 0.5 0.5]); grid on;
xlim([fc(k0)/1e3 - 5, fc(k0)/1e3 + 5]); ylim(max(P) + [-80 5]);
xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title(sprintf('DSB-SC of channel %d: bandwidth = %.1f kHz', k0, bwDSB/1e3));
mark_x(fc(k0)/1e3, 'k--', {'f_c'});
subplot(2, 1, 2);
[f, P1] = psd_db(ussbH, fs);
[~, P2] = psd_db(ussbF, fs);
plot(f/1e3, P1, 'b', 'LineWidth', 1.5); hold on;
plot(f/1e3, P2, 'r--', 'LineWidth', 1.2); grid on;
xlim([fc(k0)/1e3 - 5, fc(k0)/1e3 + 5]); ylim(max(P1) + [-80 5]);
xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title(sprintf('USSB: Hilbert method vs filter method (difference %.0f dB), bandwidth = %.1f kHz', ...
      errSSB, bwSSB/1e3));
legend('Hilbert (phase-shift) method', 'Filter method (DSB-SC + BPF)', 'Location', 'southwest');
mark_x(fc(k0)/1e3, 'k--', {'f_c'});
save_fig(fig, figDir, 'Fig02_SSB_filter_vs_hilbert');

%% ======================= A.3 step 4: multiplex ===========================
s  = sum(U, 2);                    % composite FDM signal
Ps = mean(s.^2);

% ---- Figure 3: band-pass filter responses for the 4 channels ------------
firOrderShow = 512;
guard0 = (fc(2) - fc(1)) - B;      % guard band at the default spacing = 900 Hz
fig = figure('Name', 'Part A - Figure 3', 'Position', [40 40 1000 450]);
fax = linspace(8e3, 30e3, 4000);
cols = lines(Nch);
for k = 1:Nch
    Hid = double(fax >= fc(k) + fLow & fax <= fc(k) + fHigh);
    plot(fax/1e3, 20*log10(Hid + 1e-5), '-', 'Color', cols(k, :), 'LineWidth', 2); hold on;
    b = fir1(firOrderShow, [fc(k)+fLow-guard0/2, fc(k)+fHigh+guard0/2]/(fs/2), 'bandpass');
    Hf = freqz(b, 1, fax, fs);
    plot(fax/1e3, 20*log10(abs(Hf) + 1e-5), '--', 'Color', cols(k, :), 'LineWidth', 1);
end
grid on; ylim([-100 5]); xlim([10 30]);
xlabel('Frequency (kHz)'); ylabel('|H(f)| (dB)');
title(sprintf('Channel band-pass filters: ideal masks (solid) and FIR order %d, cut-offs mid-guard (dashed)', firOrderShow));
for k = 1:Nch
    text((fc(k) + 1500)/1e3, 2, sprintf('Ch %d', k), 'HorizontalAlignment', 'center');
end
save_fig(fig, figDir, 'Fig03_BPF_responses');

% ---- Figure 4: spectrum and spectrogram of the composite signal ---------
fig = figure('Name', 'Part A - Figure 4', 'Position', [40 40 1000 750]);
subplot(2, 1, 1);
[f, P] = psd_db(s, fs);
plot(f/1e3, P); grid on; xlim([0 30]); ylim(max(P) + [-80 8]);
xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title('Composite FDM signal (4 USSB channels, 4 kHz slots)');
mark_x(fc/1e3, 'k:');
for k = 1:Nch
    text((fc(k) + 1850)/1e3, max(P) + 4, sprintf('Ch %d', k), ...
         'HorizontalAlignment', 'center', 'FontWeight', 'bold');
end
subplot(2, 1, 2);
[S, F, T] = spectrogram(s, hann(2048), 1024, 2048, fs);
imagesc(T, F/1e3, 10*log10(abs(S).^2 + 1e-12)); axis xy;
ylim([0 30]); colorbar; cl = caxis; caxis([cl(2) - 80, cl(2)]);
xlabel('Time (s)'); ylabel('Frequency (kHz)');
title('Spectrogram of the composite FDM signal');
for k = 1:Nch
    text(0.2, (fc(k) + 1850)/1e3, sprintf('Ch %d', k), 'Color', 'w', 'FontWeight', 'bold');
end
save_fig(fig, figDir, 'Fig04_composite_FDM');

%% ======= A.3 steps 6-8: demultiplex + coherent detection (no noise) ======
fprintf('\n=== Steps 6-8: demultiplexing and coherent detection (no noise) ===\n');
Y0   = zeros(N, Nch);
snr0 = zeros(1, Nch); rho0 = zeros(1, Nch); xt0 = zeros(1, Nch);
for k = 1:Nch
    Y0(:, k) = fdm_receive(s, fc(k), fs, fLow, fHigh, 'ideal');
    snr0(k)  = snr_db(m(:, k), Y0(:, k));
    rho0(k)  = corr_coef(m(:, k), Y0(:, k));
    xt0(k)   = crosstalk_db(U, fc, k, fs, fLow, fHigh, 'ideal');
    fprintf('  Ch %d: SNR = %6.1f dB, rho = %.6f, crosstalk = %6.1f dB\n', ...
            k, snr0(k), rho0(k), xt0(k));
    write_wav(fullfile(wavDir, sprintf('ch%d_recovered_clean.wav', k)), Y0(:, k), fs);
end

%% ================ Experiment 3: channel noise (AWGN) =====================
fprintf('\n=== Experiment 3: channel noise ===\n');
nS = numel(SNRs);
snrN = zeros(nS, Nch); snrTh = zeros(nS, Nch); rhoN = zeros(nS, Nch);
Yworst = zeros(N, Nch);
Pu = mean(U.^2);                              % power of every SSB channel
for i = 1:nS
    sigma2 = Ps / 10^(SNRs(i)/10);            % SNR defined on the composite
    r = s + sqrt(sigma2) * randn(N, 1);       % A.3 step 5: add AWGN
    for k = 1:Nch
        y = fdm_receive(r, fc(k), fs, fLow, fHigh, 'ideal');
        snrN(i, k) = snr_db(m(:, k), y);
        rhoN(i, k) = corr_coef(m(:, k), y);
        % theory: SSB figure of merit = 1 ->  SNR_out = P_u / (N0 * B)
        % with one-sided noise PSD N0 = sigma2 / (fs/2)
        snrTh(i, k) = 10*log10(Pu(k) / (sigma2 * B / (fs/2)));
        if i == nS, Yworst(:, k) = y; end
        write_wav(fullfile(wavDir, sprintf('ch%d_recovered_SNR%ddB.wav', k, SNRs(i))), y, fs);
    end
    fprintf('  channel SNR %2d dB -> recovered SNR: %s dB  (theory %s dB)\n', SNRs(i), ...
            sprintf('%6.2f ', snrN(i, :)), sprintf('%6.2f ', snrTh(i, :)));
end

% ---- Figure 5: recovered vs original, time and frequency ----------------
fig = figure('Name', 'Part A - Figure 5', 'Position', [40 40 1100 850]);
win = round(0.04*fs);                          % 40 ms window
for k = 1:Nch
    e = conv(m(:, k).^2, ones(win, 1), 'valid'); % pick a loud 40 ms segment
    [~, n0] = max(e); idx = n0:n0 + win - 1;
    subplot(Nch, 2, 2*k-1);
    plot(t(idx)*1e3, m(idx, k), 'b', 'LineWidth', 1.5); hold on;
    plot(t(idx)*1e3, Y0(idx, k), 'r--', 'LineWidth', 1.2);
    plot(t(idx)*1e3, Yworst(idx, k), 'Color', [0.2 0.7 0.2]);
    grid on; xlabel('Time (ms)'); ylabel('Amplitude (V)');
    title(sprintf('Channel %d (f_c = %d kHz)', k, fc(k)/1e3));
    if k == 1
        legend('original', 'recovered (no noise)', sprintf('recovered (SNR %d dB)', SNRs(end)), ...
               'Location', 'best');
    end
    subplot(Nch, 2, 2*k);
    [f, P1] = psd_db(m(:, k), fs); [~, P2] = psd_db(Y0(:, k), fs); [~, P3] = psd_db(Yworst(:, k), fs);
    plot(f/1e3, P1, 'b', 'LineWidth', 1.5); hold on;
    plot(f/1e3, P2, 'r--', 'LineWidth', 1.2); plot(f/1e3, P3, 'Color', [0.2 0.7 0.2]);
    grid on; xlim([0 5]); ylim(max(P1) + [-80 5]);
    xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
    title(sprintf('Channel %d spectrum: SNR(no noise) = %s dB', k, fmt_plain(snr0(k))));
end
save_fig(fig, figDir, 'Fig05_recovered_vs_original');

%% ===================== Experiment 1: guard band ==========================
fprintf('\n=== Experiment 1: guard band (subcarrier spacing) ===\n');
spacings = [4.0 3.8 3.6 3.5 3.4 3.3 3.2 3.1 3.0] * 1e3;
filtSet  = {'ideal', [];  'fir', 256;  'fir', 1024};
filtName = {'Ideal mask', 'FIR order 256', 'FIR order 1024'};
xtSp  = zeros(numel(spacings), size(filtSet, 1));
snrSp = zeros(numel(spacings), size(filtSet, 1));
for i = 1:numel(spacings)
    fcs = fc(1) + (0:Nch-1) * spacings(i);
    Us  = zeros(N, Nch);
    for k = 1:Nch, Us(:, k) = ssb_mod(m(:, k), fcs(k), fs); end
    ss = sum(Us, 2);
    gd = max(spacings(i) - B, 0);       % guard band at this spacing (Hz)
    for j = 1:size(filtSet, 1)
        xtk = zeros(1, Nch); snk = zeros(1, Nch);
        for k = 1:Nch
            xtk(k) = crosstalk_db(Us, fcs, k, fs, fLow, fHigh, filtSet{j, 1}, filtSet{j, 2}, gd);
            y      = fdm_receive(ss, fcs(k), fs, fLow, fHigh, filtSet{j, 1}, filtSet{j, 2}, 0, 0, gd);
            snk(k) = snr_db(m(:, k), y);
            if spacings(i) == 3.0e3 && j == 2 && k == 2
                write_wav(fullfile(wavDir, 'ch2_spacing3kHz_FIR256_crosstalk.wav'), y, fs);
                yXtalk = y;
            end
        end
        xtSp(i, j)  = max(xtk);           % worst channel
        snrSp(i, j) = mean(snk);
    end
    fprintf('  spacing %.1f kHz: worst crosstalk = %s dB\n', spacings(i)/1e3, sprintf('%8.1f ', xtSp(i, :)));
end

%% ==================== Experiment 2: filter quality =======================
fprintf('\n=== Experiment 2: filter quality (4 kHz spacing) ===\n');
firOrders = [64 128 256 512 1024 2048];
iirOrders = [2 4 6 8 10];
xtFIR = zeros(size(firOrders)); snrFIR = zeros(size(firOrders));
xtIIR = zeros(size(iirOrders)); snrIIR = zeros(size(iirOrders));
for i = 1:numel(firOrders)
    xtk = zeros(1, Nch); snk = zeros(1, Nch);
    for k = 1:Nch
        xtk(k) = crosstalk_db(U, fc, k, fs, fLow, fHigh, 'fir', firOrders(i));
        snk(k) = snr_db(m(:, k), fdm_receive(s, fc(k), fs, fLow, fHigh, 'fir', firOrders(i)));
    end
    xtFIR(i) = max(xtk); snrFIR(i) = mean(snk);
    fprintf('  FIR order %4d: worst crosstalk %6.1f dB, mean SNR %5.1f dB\n', firOrders(i), xtFIR(i), snrFIR(i));
end
for i = 1:numel(iirOrders)
    xtk = zeros(1, Nch); snk = zeros(1, Nch);
    for k = 1:Nch
        xtk(k) = crosstalk_db(U, fc, k, fs, fLow, fHigh, 'iir', iirOrders(i));
        snk(k) = snr_db(m(:, k), fdm_receive(s, fc(k), fs, fLow, fHigh, 'iir', iirOrders(i)));
    end
    xtIIR(i) = max(xtk); snrIIR(i) = mean(snk);
    fprintf('  IIR (Butterworth, zero-phase) order %2d: worst crosstalk %6.1f dB, mean SNR %5.1f dB\n', ...
            iirOrders(i), xtIIR(i), snrIIR(i));
end
y = fdm_receive(s, fc(2), fs, fLow, fHigh, 'fir', 128);
write_wav(fullfile(wavDir, 'ch2_FIR128_4kHz.wav'), y, fs);

% ---- Figure 6: crosstalk / SNR vs spacing and filter order --------------
fig = figure('Name', 'Part A - Figure 6', 'Position', [40 40 1150 800]);
subplot(2, 2, 1);
mk = {'o-', 's-', 'd-'};
for j = 1:size(filtSet, 1)
    plot(spacings/1e3, xtSp(:, j), mk{j}, 'LineWidth', 1.3); hold on;
end
grid on; set(gca, 'XDir', 'reverse');
xlabel('Subcarrier spacing (kHz)'); ylabel('Worst-case crosstalk (dB)');
title('(a) Crosstalk vs channel spacing'); legend(filtName, 'Location', 'northwest');
mark_x(3.1, 'k:', {'3.1 kHz = B'});
subplot(2, 2, 2);
for j = 1:size(filtSet, 1)
    plot(spacings/1e3, min(snrSp(:, j), 100), mk{j}, 'LineWidth', 1.3); hold on;
end
grid on; set(gca, 'XDir', 'reverse');
xlabel('Subcarrier spacing (kHz)'); ylabel('Mean recovered SNR (dB)');
title('(b) Recovered SNR vs channel spacing (no noise)'); legend(filtName, 'Location', 'southwest');
subplot(2, 2, 3);
semilogx(firOrders, xtFIR, 'o-', 'LineWidth', 1.3); hold on;
semilogx(iirOrders, xtIIR, 's-', 'LineWidth', 1.3);
grid on; xlabel('Filter order'); ylabel('Worst-case crosstalk (dB)');
title('(c) Crosstalk vs filter order (4 kHz spacing)');
legend('FIR (window, fir1)', 'IIR Butterworth (zero-phase)', 'Location', 'southwest');
subplot(2, 2, 4);
semilogx(firOrders, snrFIR, 'o-', 'LineWidth', 1.3); hold on;
semilogx(iirOrders, snrIIR, 's-', 'LineWidth', 1.3);
grid on; xlabel('Filter order'); ylabel('Mean recovered SNR (dB)');
title('(d) Recovered SNR vs filter order (4 kHz spacing)');
legend('FIR', 'IIR Butterworth', 'Location', 'southeast');
save_fig(fig, figDir, 'Fig06_crosstalk_vs_spacing_and_order');

% ---- Figure 6b: recovered SNR vs channel SNR (Experiment 3) -------------
fig = figure('Name', 'Part A - Figure 7', 'Position', [40 40 800 500]);
for k = 1:Nch
    plot(SNRs, snrN(:, k), 'o-', 'LineWidth', 1.3); hold on;
end
plot(SNRs, mean(snrTh, 2), 'k--', 'LineWidth', 1.5);
grid on; xlabel('Channel SNR (dB)'); ylabel('Recovered SNR (dB)');
title('Experiment 3: recovered SNR per channel vs channel SNR');
legend([arrayfun(@(k) sprintf('Ch %d (measured)', k), 1:Nch, 'UniformOutput', false), ...
        {'Theory (SSB, figure of merit = 1)'}], 'Location', 'northwest');
save_fig(fig, figDir, 'Fig06b_recovered_SNR_vs_channel_SNR');

%% ================== Experiment 4: local-oscillator error =================
fprintf('\n=== Experiment 4: local oscillator errors (channel 1) ===\n');
kL   = 1;
phis = 0:15:90;                         % degrees
dfs  = [0 5 10 20 50];                  % Hz
rhoPhi = zeros(size(phis)); snrPhi = zeros(size(phis));
for i = 1:numel(phis)
    y = fdm_receive(s, fc(kL), fs, fLow, fHigh, 'ideal', [], 0, phis(i)*pi/180);
    rhoPhi(i) = corr_coef(m(:, kL), y); snrPhi(i) = snr_db(m(:, kL), y);
    if phis(i) == 90, yPhi90 = y; write_wav(fullfile(wavDir, 'ch1_phase_error_90deg.wav'), y, fs); end
    if phis(i) == 45, yPhi45 = y; end
end
rhoDf = zeros(size(dfs)); snrDf = zeros(size(dfs));
for i = 1:numel(dfs)
    y = fdm_receive(s, fc(kL), fs, fLow, fHigh, 'ideal', [], dfs(i), 0);
    rhoDf(i) = corr_coef(m(:, kL), y); snrDf(i) = snr_db(m(:, kL), y);
    if dfs(i) == 50, yDf50 = y; end
    if dfs(i) > 0
        write_wav(fullfile(wavDir, sprintf('ch1_freq_error_%dHz.wav', dfs(i))), y, fs);
    end
end
fprintf('  phase error (deg): %s\n  rho measured     : %s\n  rho theory cos   : %s\n', ...
        sprintf('%7d', phis), sprintf('%7.3f', rhoPhi), sprintf('%7.3f', cosd(phis)));
fprintf('  freq error (Hz)  : %s\n  rho measured     : %s\n', sprintf('%7d', dfs), sprintf('%7.3f', rhoDf));

% ---- Figure 7: effect of LO frequency and phase error -------------------
fig = figure('Name', 'Part A - Figure 8', 'Position', [40 40 1150 800]);
e = conv(m(:, kL).^2, ones(win, 1), 'valid'); [~, n0] = max(e); idx = n0:n0 + win - 1;
subplot(2, 2, 1);
plot(t(idx)*1e3, m(idx, kL), 'b', 'LineWidth', 1.5); hold on;
plot(t(idx)*1e3, yPhi45(idx), 'r--'); plot(t(idx)*1e3, yPhi90(idx), 'Color', [0.2 0.7 0.2]);
grid on; xlabel('Time (ms)'); ylabel('Amplitude (V)');
title('(a) Phase error: waveform changes (y = m cos\phi + m_h sin\phi)');
legend('original', '\phi = 45^o', '\phi = 90^o', 'Location', 'best');
subplot(2, 2, 2);
plot(phis, rhoPhi, 'o', 'MarkerSize', 8, 'LineWidth', 1.5); hold on;
pp = linspace(0, 90, 200); plot(pp, cosd(pp), 'k--', 'LineWidth', 1.2);
grid on; xlabel('LO phase error \phi (degrees)'); ylabel('Correlation coefficient');
title('(b) Correlation vs phase error'); legend('measured', 'theory: cos\phi', 'Location', 'southwest');
subplot(2, 2, 3);
[f, P1] = psd_db(m(:, kL), fs, 32768); [~, P2] = psd_db(yDf50, fs, 32768);
plot(f, P1, 'b', 'LineWidth', 1.3); hold on; plot(f, P2, 'r--', 'LineWidth', 1.1);
grid on; xlim([250 1500]); ylim(max(P1) + [-60 5]);
xlabel('Frequency (Hz)'); ylabel('PSD (dB/Hz)');
title('(c) Frequency error \Deltaf = 50 Hz: every component shifted by 50 Hz');
legend('original', 'recovered, \Deltaf = 50 Hz', 'Location', 'northeast');
subplot(2, 2, 4);
bar(1:numel(dfs), rhoDf);
set(gca, 'XTick', 1:numel(dfs), 'XTickLabel', arrayfun(@num2str, dfs, 'UniformOutput', false));
grid on; xlabel('LO frequency error \Deltaf (Hz)'); ylabel('Correlation coefficient');
title('(d) Correlation vs frequency error (Donald Duck effect)');
save_fig(fig, figDir, 'Fig07_LO_errors');

%% ========== Experiment 5 (optional): 12-channel basic group =============
doBasicGroup = true;
if doBasicGroup
    fprintf('\n=== Experiment 5: 12-channel basic group (60-108 kHz) ===\n');
    fs2 = 240e3; T2 = 2;                         % higher rate: signal reaches 108 kHz
    N2  = round(T2*fs2); fcG = (64:4:108)*1e3;   % LSSB carriers as in the lecture
    sG  = zeros(N2, 1);
    for k = 1:12
        mk = m(:, mod(k-1, Nch) + 1);
        mk = circshift(mk, round((k-1)*0.37*fs));          % different speech segments
        mk = resample(mk(1:round(T2*fs)), 5, 2);           % 96 kHz -> 240 kHz
        mk = ideal_filter(mk(1:N2), fs2, fLow, fHigh);
        sG = sG + ssb_mod(mk, fcG(k), fs2, 'lower');
    end
    fig = figure('Name', 'Part A - Figure 9', 'Position', [40 40 1000 420]);
    [f, P] = psd_db(sG, fs2, 16384);
    plot(f/1e3, P); grid on; xlim([56 112]); ylim(max(P) + [-70 8]);
    xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
    title('Basic group: 12 LSSB voice channels, carriers 64-108 kHz, band 60-108 kHz');
    mark_x(fcG/1e3, 'k:');
    for k = 1:12
        text((fcG(k) - 1850)/1e3, max(P) + 4, sprintf('%d', k), 'HorizontalAlignment', 'center');
    end
    save_fig(fig, figDir, 'Fig12_basic_group_12ch');
end

%% ===================== Save numbers for the report =======================
if saveOutputs
fid = fopen(fullfile(resDir, 'partA_results.tex'), 'w');
fprintf(fid, '%% Auto-generated by partA_fdm_ssb.m -- do not edit by hand\n');
fprintf(fid, '\\newcommand{\\AerrSSB}{%.0f}\n', errSSB);
fprintf(fid, '\\newcommand{\\AbwDSB}{%.2f}\n', bwDSB/1e3);
fprintf(fid, '\\newcommand{\\AbwSSB}{%.2f}\n', bwSSB/1e3);
fprintf(fid, '\\newcommand{\\AbwSSBfc}{%.2f}\n', (hiS - fc(k0))/1e3);
fprintf(fid, '\\newcommand{\\AbwRatio}{%.3f}\n', (hiS - fc(k0))/(hiD - loD));
fprintf(fid, '\\newcommand{\\AxtFIRbest}{%.1f}\n', min(xtFIR));
fprintf(fid, '\\newcommand{\\ArhoPhiNinety}{%.3f}\n', rhoPhi(end));
fprintf(fid, '\\newcommand{\\ArhoDfFifty}{%.3f}\n', rhoDf(end));
fclose(fid);

fid = fopen(fullfile(resDir, 'tabA_clean.tex'), 'w');
for k = 1:Nch
    fprintf(fid, '%d & %d & %s & %.6f & %s \\\\\n', k, fc(k)/1e3, fmt_db(snr0(k)), rho0(k), fmt_db(xt0(k)));
end
fclose(fid);

fid = fopen(fullfile(resDir, 'tabA_noise.tex'), 'w');
for i = 1:nS
    fprintf(fid, '%d', SNRs(i));
    for k = 1:Nch, fprintf(fid, ' & %.2f / %.2f', snrN(i, k), snrTh(i, k)); end
    fprintf(fid, ' & %.4f \\\\\n', mean(rhoN(i, :)));
end
fclose(fid);

fid = fopen(fullfile(resDir, 'tabA_spacing.tex'), 'w');
for i = 1:numel(spacings)
    fprintf(fid, '%.1f & %.0f', spacings(i)/1e3, spacings(i) - B);
    for j = 1:size(filtSet, 1), fprintf(fid, ' & %s', fmt_db(xtSp(i, j))); end
    fprintf(fid, ' \\\\\n');
end
fclose(fid);

fid = fopen(fullfile(resDir, 'tabA_filters.tex'), 'w');
fprintf(fid, 'Ideal mask & -- & %s & %s \\\\\n', fmt_db(max(xt0)), fmt_db(mean(snr0)));
for i = 1:numel(firOrders)
    fprintf(fid, 'FIR (Hamming window) & %d & %s & %s \\\\\n', firOrders(i), fmt_db(xtFIR(i)), fmt_db(snrFIR(i)));
end
for i = 1:numel(iirOrders)
    fprintf(fid, 'IIR Butterworth (zero-phase) & %d & %s & %s \\\\\n', iirOrders(i), fmt_db(xtIIR(i)), fmt_db(snrIIR(i)));
end
fclose(fid);

fid = fopen(fullfile(resDir, 'tabA_lo.tex'), 'w');
for i = 1:numel(phis)
    fprintf(fid, 'Phase error $\\phi = %d^\\circ$ & %.3f & %.3f & %s \\\\\n', phis(i), rhoPhi(i), cosd(phis(i)), fmt_db(snrPhi(i)));
end
for i = 2:numel(dfs)
    fprintf(fid, 'Frequency error $\\Delta f = %d$ Hz & %.3f & $\\approx 0$ & %s \\\\\n', dfs(i), rhoDf(i), fmt_db(snrDf(i)));
end
fclose(fid);
save(fullfile(resDir, 'partA_results.mat'), 'snr0', 'rho0', 'xt0', 'SNRs', 'snrN', 'snrTh', ...
     'rhoN', 'spacings', 'xtSp', 'snrSp', 'firOrders', 'xtFIR', 'snrFIR', 'iirOrders', ...
     'xtIIR', 'snrIIR', 'phis', 'rhoPhi', 'dfs', 'rhoDf', 'errSSB', 'bwDSB', 'bwSSB');
end

%% ============================ Listening test =============================
if playSounds
    fprintf('\n=== Listening test (full sentences) ===\n');
    % 1) every channel after multiplexing + demultiplexing (no noise):
    %    each voice comes back alone -> the channels are separated
    for k = 1:Nch
        play_clip(Y0(:, k), fs, sprintf('channel %d (f_c = %d kHz) - recovered, no noise', k, fc(k)/1e3), Tclip);
    end
    % 2) channel 1 under different problems
    play_clip(m(:, 1),      fs, 'channel 1 - ORIGINAL (for comparison)', Tclip);
    play_clip(Yworst(:, 1), fs, sprintf('channel 1 - recovered, channel SNR = %d dB (hiss)', SNRs(end)), Tclip);
    play_clip(yXtalk,       fs, 'channel 2 - spacing 3 kHz + FIR 256 (crosstalk from neighbours)', Tclip);
    play_clip(yPhi90,       fs, 'channel 1 - LO phase error 90 deg', Tclip);
    play_clip(yDf50,        fs, 'channel 1 - LO frequency error 50 Hz (Donald Duck)', Tclip);
end
fprintf('\nPart A finished.\n');

%% ========================================================================
%  LOCAL FUNCTIONS (building blocks of the system)
% =========================================================================

function y = ideal_filter(x, fs, f1, f2)
%IDEAL_FILTER  Ideal (brick-wall) filter implemented as a frequency-domain mask.
%   y = ideal_filter(x, fs, f1, f2) keeps only the spectral components with
%   f1 <= |f| <= f2 and removes everything else.
%     - band-pass : 0 < f1 < f2
%     - low-pass  : f1 = 0, cutoff f2
%   The mask is applied symmetrically to +f and -f, so a real input gives a
%   real output (H(-f) = H(f)).
x = x(:);
N = length(x);
X = fft(x);
f = (0:N-1).' * fs / N;          % FFT bin frequencies 0 ... fs
f(f >= fs/2) = f(f >= fs/2) - fs; % map to [-fs/2, fs/2)
H = (abs(f) >= f1) & (abs(f) <= f2);
y = real(ifft(X .* H));
end

function u = ssb_mod(m, fc, fs, sideband)
%SSB_MOD  SSB modulator using the Hilbert-transform (phase-shift) method.
%   u = ssb_mod(m, fc, fs)          -> upper sideband (USSB)
%   u = ssb_mod(m, fc, fs, 'lower') -> lower sideband (LSSB)
%   USSB: u(t) = m(t)cos(2*pi*fc*t) - mh(t)sin(2*pi*fc*t)
%   LSSB: u(t) = m(t)cos(2*pi*fc*t) + mh(t)sin(2*pi*fc*t)
%   where mh(t) is the Hilbert transform of m(t) (every component shifted -90 deg).
if nargin < 4, sideband = 'upper'; end
m  = m(:);
t  = (0:length(m)-1).' / fs;
mh = imag(hilbert(m));            % hilbert() returns m + j*mh (analytic signal)
if strcmpi(sideband, 'upper')
    u = m.*cos(2*pi*fc*t) - mh.*sin(2*pi*fc*t);
else
    u = m.*cos(2*pi*fc*t) + mh.*sin(2*pi*fc*t);
end
end

function y = coherent_detect(x, fc, fs, B, df, phi)
%COHERENT_DETECT  Coherent (synchronous) detector: multiply by the local
%   carrier and low-pass filter.
%   y = coherent_detect(x, fc, fs, B)          ideal local oscillator
%   y = coherent_detect(x, fc, fs, B, df, phi) LO with frequency error df (Hz)
%                                              and phase error phi (rad)
%   Local oscillator: cos(2*pi*(fc+df)*t + phi). The factor 2 restores the
%   message amplitude, because LPF{u(t)cos(2*pi*fc*t)} = m(t)/2 for SSB.
if nargin < 5 || isempty(df),  df  = 0; end
if nargin < 6 || isempty(phi), phi = 0; end
x  = x(:);
t  = (0:length(x)-1).' / fs;
lo = cos(2*pi*(fc + df)*t + phi);
y  = 2 * ideal_filter(x .* lo, fs, 0, B);   % ideal LPF with cutoff B
end

function y = fdm_receive(r, fck, fs, fLow, fHigh, ftype, order, df, phi, guard)
%FDM_RECEIVE  Receiver for ONE channel of the SSB/FDM system:
%   channel band-pass filter (demultiplexer)  ->  coherent detector.
%   r      : received composite FDM signal
%   fck    : subcarrier of the wanted channel (Hz)
%   fLow, fHigh : message band (300 and 3400 Hz); the USSB channel occupies
%                 [fck+fLow, fck+fHigh]
%   ftype  : 'ideal' (frequency-domain mask), 'fir' (window FIR, fir1) or
%            'iir' (Butterworth, applied forward-backward = zero phase)
%   order  : filter order for 'fir'/'iir'
%   df,phi : local-oscillator frequency (Hz) and phase (rad) errors
%   guard  : guard band between two channels (Hz), default 900 (4 kHz slots).
%            A real (FIR/IIR) filter is about 6 dB down at its cut-off and
%            needs a transition band, so its cut-offs are put in the MIDDLE
%            of the guard bands: [fck+fLow-guard/2, fck+fHigh+guard/2].
%            Then the wanted voice is not attenuated at its band edges and
%            the transition band falls into the empty guard band.
%            The ideal mask needs no transition band: it keeps [f1, f2].
if nargin < 6 || isempty(ftype), ftype = 'ideal'; end
if nargin < 7, order = []; end
if nargin < 8 || isempty(df),  df  = 0; end
if nargin < 9 || isempty(phi), phi = 0; end
if nargin < 10 || isempty(guard), guard = 900; end
r  = r(:);
f1 = fck + fLow;
f2 = fck + fHigh;
if ~strcmpi(ftype, 'ideal')
    f1 = f1 - guard/2;
    f2 = f2 + guard/2;
end
switch lower(ftype)
    case 'ideal'
        x = ideal_filter(r, fs, f1, f2);
    case 'fir'
        b = fir1(order, [f1 f2]/(fs/2), 'bandpass');   % linear-phase FIR (Hamming)
        x = fir_zero_delay(b, r);
    case 'iir'
        [z, p, k] = butter(order, [f1 f2]/(fs/2), 'bandpass');
        [sos, g]  = zp2sos(z, p, k);                  % second-order sections (stable)
        x = g * sosfilt(sos, r);
        x = flipud(g * sosfilt(sos, flipud(x)));      % backward pass -> zero phase
    otherwise
        error('Unknown filter type %s', ftype);
end
y = coherent_detect(x, fck, fs, fHigh, df, phi);
end

function y = fir_zero_delay(b, x)
%FIR_ZERO_DELAY  Apply a linear-phase FIR filter and remove its group delay
%   (order/2 samples) so the output is time-aligned with the input.
x = x(:);
D = (length(b) - 1) / 2;             % group delay (use an even order)
y = fftfilt(b(:), [x; zeros(D, 1)]); % fast FIR filtering
y = y(D+1:end);
end

function xt = crosstalk_db(U, fcv, k, fs, fLow, fHigh, ftype, order, guard)
%CROSSTALK_DB  Crosstalk into channel k (dB).
%   The receiver of channel k is fed (1) with channel k alone and (2) with
%   all OTHER channels only. Crosstalk = P(leak) / P(desired).
%   U   : N x Nch matrix, one SSB signal per column
%   fcv : vector of subcarriers
%   guard : guard band (Hz), see fdm_receive
if nargin < 7, ftype = 'ideal'; end
if nargin < 8, order = []; end
if nargin < 9, guard = []; end
others  = sum(U(:, [1:k-1, k+1:end]), 2);
desired = fdm_receive(U(:, k), fcv(k), fs, fLow, fHigh, ftype, order, 0, 0, guard);
leak    = fdm_receive(others,  fcv(k), fs, fLow, fHigh, ftype, order, 0, 0, guard);
xt = 10*log10( (sum(leak.^2) + realmin) / sum(desired.^2) );
xt = max(xt, -150);   % ideal masks give "zero" leakage (numerical floor)
end

function s = snr_db(ref, y)
%SNR_DB  Output SNR (dB) of y measured against the reference ref:
%   SNR = 10 log10( sum(ref^2) / sum((y - ref)^2) )
%   Everything that is not the reference (noise, crosstalk, distortion)
%   counts as error.
ref = ref(:); y = y(:);
s = 10*log10( sum(ref.^2) / sum((y - ref).^2) );
end

function rho = corr_coef(a, b)
%CORR_COEF  Correlation coefficient between two signals (1 = identical shape).
a = a(:) - mean(a); b = b(:) - mean(b);
rho = sum(a.*b) / sqrt(sum(a.^2) * sum(b.^2));
end

function [f, PdB, P] = psd_db(x, fs, nfft)
%PSD_DB  Welch power spectral density (one-sided) in dB/Hz.
if nargin < 3, nfft = 8192; end
if exist('OCTAVE_VERSION', 'builtin')
    ov = 0.5;          % GNU Octave expects the overlap as a fraction
else
    ov = nfft/2;       % MATLAB expects the overlap in samples
end
[P, f] = pwelch(x(:), hann(nfft), ov, nfft, fs);
PdB = 10*log10(P + 1e-30);
end

function [bw, flo, fhi] = bw_extent(x, fs, thr_dB)
%BW_EXTENT  Bandwidth of a real signal measured from its FFT: the width of
%   the (positive-frequency) region where |X(f)| is within thr_dB of the peak.
if nargin < 3, thr_dB = 60; end
x = x(:); N = length(x);
X = abs(fft(x));
X = X(1:floor(N/2));
f = (0:floor(N/2)-1).' * fs / N;
idx = find(X >= max(X) * 10^(-thr_dB/20));
flo = f(idx(1)); fhi = f(idx(end));
bw  = fhi - flo;
end

function mark_x(xs, style, labels)
%MARK_X  Draw vertical marker lines (and optional labels) on the current axes.
%   (Works in every MATLAB version, unlike xline.)
if nargin < 2 || isempty(style), style = 'k--'; end
hold on;
yl = ylim;
for i = 1:numel(xs)
    plot([xs(i) xs(i)], yl, style, 'LineWidth', 1, 'HandleVisibility', 'off');
    if nargin >= 3 && ~isempty(labels)
        text(xs(i), yl(2) - 0.06*diff(yl), [' ' labels{i}], 'FontSize', 8);
    end
end
ylim(yl);
end

function s = fmt_db(v, cap)
%FMT_DB  Format a dB value for the LaTeX tables (very large/small values are
%   shown as > cap or < -cap: they are at the numerical-precision floor).
if nargin < 2, cap = 100; end
if v > cap
    s = sprintf('$>%d$', cap);
elseif v < -cap
    s = sprintf('$<-%d$', cap);
else
    s = sprintf('%.1f', v);
end
end

function s = fmt_plain(v, cap)
%FMT_PLAIN  Same as fmt_db but plain text, for figure titles
%   (MATLAB titles do not render LaTeX $...$).
if nargin < 2, cap = 100; end
if v > cap
    s = sprintf('> %d', cap);
elseif v < -cap
    s = sprintf('< -%d', cap);
else
    s = sprintf('%.1f', v);
end
end

function x = synth_voice(T, fs, k)
%SYNTH_VOICE  Voice-like test signal (only used when a voice clip is missing):
%   harmonic "vowel" with a varying pitch, three formants and a syllable
%   envelope. Replace it with real recordings for the final report!
t  = (0:round(T*fs)-1).' / fs;
f0 = (95 + 35*k) * (1 + 0.12*sin(2*pi*(0.4 + 0.15*k)*t));  % pitch contour
ph = 2*pi*cumsum(f0)/fs;
formants = [550 1450 2500] + 120*(k-2);
x = zeros(size(t));
for h = 1:40
    fh = h*f0;
    a  = sum(exp(-((fh - formants).^2) / (2*180^2)), 2) + 0.03;
    x  = x + a .* sin(h*ph) / sqrt(h);
end
env = max(0, sin(2*pi*(1.8 + 0.35*k)*t + k)).^0.6;          % syllables
x = x .* env;
end

function save_fig(fig, folder, name)
%SAVE_FIG  Save a figure as PNG -- only when saveOutputs = true.
if ~getappdata(0, 'saveOutputs'), return; end
if ~exist(folder, 'dir'), mkdir(folder); end
set(fig, 'PaperPositionMode', 'auto');
print(fig, fullfile(folder, [name '.png']), '-dpng', '-r200');
fprintf('  saved %s\n', fullfile(folder, [name '.png']));
end

function write_wav(fname, y, fs, scale)
%WRITE_WAV  Save audio as .wav -- only when saveOutputs = true.
if ~getappdata(0, 'saveOutputs'), return; end
if nargin < 4 || isempty(scale), scale = 0.95 / max(abs(y(:))); end
folder = fileparts(fname);
if ~isempty(folder) && ~exist(folder, 'dir'), mkdir(folder); end
y = max(min(y * scale, 1), -1);
audiowrite(fname, y, fs);
end

function fn = find_audio(name)
%FIND_AUDIO  Look for an audio file next to this script, or in an "audio" folder.
fn = '';
cands = {name, fullfile('audio', name)};
for i = 1:numel(cands)
    if exist(cands{i}, 'file'), fn = cands{i}; return; end
end
end

function play_clip(x, fs, label, dur)
%PLAY_CLIP  Play the first dur seconds of a signal (waits until it finishes).
fprintf('  >> playing: %s\n', label);
n = min(size(x, 1), round(dur*fs));
x = x(1:n, :);
x = 0.9 * x / max(abs(x(:)));
if fs > 48000, x = resample(x, 48000, fs); fs = 48000; end
p = audioplayer(x, fs);
playblocking(p);
pause(0.5);
end
