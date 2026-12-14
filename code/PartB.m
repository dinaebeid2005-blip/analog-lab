%% ========================================================================
%  Analog Communications - Final Project
%  PART B : FM stereo broadcast chain with noise and pre-/de-emphasis
%  ------------------------------------------------------------------------
%  HOW TO RUN
%   Put a STEREO music clip called music.wav in the SAME folder as this
%   file, then press Run (needs ~2 GB RAM, takes a few minutes).
%   All figures are shown and the sounds are played at the end.
%   tStart and Tdur (below) choose which part of the song is used (10 s).
%   Figure windows are named as in the report (Part B - Figure 1 ... 5).
% =========================================================================
clear; close all; clc;
rng(2);

%% ---------------------------- Parameters --------------------------------
P.fsa  = 48e3;               % audio sampling rate
P.fs   = 960e3;              % simulation sampling rate (20 x audio)
P.up   = P.fs / P.fsa;       % = 20
Tdur   = 10;                  % seconds of music
tStart = 0;                  % start time inside the clip (s)
P.W    = 15e3;               % audio bandwidth
P.fc   = 200e3;              % FM carrier
dfPeak = 75e3;               % peak frequency deviation
P.kf   = dfPeak;             % Hz/V  (multiplex normalised to 1 V peak)
Ac     = 1;                  % carrier amplitude
P.fp   = 19e3;               % pilot
fsc    = 2*P.fp;             % 38 kHz sub-carrier
Ap     = 0.1;                % pilot amplitude (10 % of the deviation)
P.pilotBW = 400;             % bandwidth of the narrow pilot BPF (Hz)
Wmpx   = fsc + P.W;          % highest multiplex frequency = 53 kHz
P.BT   = 2*(dfPeak + Wmpx);  % Carson's rule: BT = 2(df + W) = 256 kHz
tau    = 75e-6;
P.f0   = 1/(2*pi*tau);       % 2.12 kHz
CNRs   = 30:-2.5:5;          % includes 30,25,20,15,10,5 dB of the spec
CNRpsd = 25;                 % CNR used for the noise-PSD figure
CNRlisten = [15 7.5];        % CNRs saved as audio for the listening test
trimS  = 0.1;                % s removed at both ends for measurements

figDir = 'figures'; resDir = 'results';       % used only if saveOutputs = true
wavDir = fullfile(resDir, 'audio_B');

%% --------------------------- Run options ---------------------------------
playSounds  = true;    % true  -> play the important sounds at the end
saveOutputs = false;   % true  -> ALSO save figures (.png), audio (.wav) and
                       %          tables (.tex) in folders next to this file
setappdata(0, 'saveOutputs', saveOutputs);

%% ======================= Load the stereo music ===========================
fprintf('\n=== Loading the stereo clip ===\n');
Na = round(Tdur*P.fsa);
fn = find_audio('music.wav');
if ~isempty(fn)
    [x, fsx] = audioread(fn);
    if size(x, 2) == 1
        warning('music.wav is MONO: L = R, so L-R = 0 and stereo results are meaningless.');
        x = [x x];
    end
    x = x(:, 1:2);
    if fsx ~= P.fsa, x = resample(x, P.fsa, fsx); end
    n0 = round(tStart*P.fsa) + 1;
    x  = x(n0:min(end, n0 + Na - 1), :);
    x  = [x; zeros(Na - size(x, 1), 2)];
    fprintf('  loaded %s (fs = %d Hz)\n', fn, fsx);
else
    warning('music.wav not found -> synthetic stereo signal used.');
    x = synth_music(Tdur, P.fsa);
end
Lb = ideal_filter(x(:, 1) - mean(x(:, 1)), P.fsa, 0, P.W);   % low-pass 15 kHz
Rb = ideal_filter(x(:, 2) - mean(x(:, 2)), P.fsa, 0, P.W);
g  = max(abs([Lb; Rb])); Lb = Lb/g; Rb = Rb/g;               % peak = 1
ta = (0:Na-1).' / P.fsa;
idx = round(trimS*P.fsa)+1 : Na - round(trimS*P.fsa);        % measurement samples

%% ================= B.3 step 1-2: stereo multiplex ========================
fprintf('\n=== Building the stereo multiplex ===\n');
Nhi   = Na * P.up;
t     = (0:Nhi-1).' / P.fs;
pilot = cos(2*pi*P.fp*t);
c38   = 2*pilot.^2 - 1;                 % 38 kHz carrier DERIVED from the pilot
mpxNE = stereo_mpx(Lb, Rb, false, P, c38);   % without pre-emphasis
mpxPE = stereo_mpx(Lb, Rb, true,  P, c38);   % with pre-emphasis
% One common scale factor for both chains (so the signal at the output is the
% same and only the noise differs) -> peak of x_b(t) <= 1 V -> df <= 75 kHz.
P.a  = (1 - Ap) / max(max(abs(mpxNE)), max(abs(mpxPE)));
xbNE = P.a*mpxNE + Ap*pilot;
xbPE = P.a*mpxPE + Ap*pilot;
% Pre-emphasis raises the peak of the multiplex. A real station must turn the
% audio down to stay within 75 kHz: if the no-emphasis chain were scaled to
% its OWN peak it would be louder by 20log10(aNE/a) dB -> "level penalty".
aNE = (1 - Ap) / max(abs(mpxNE));
emphPenalty = 20*log10(aNE / P.a);
fprintf('  scale a = %.4f, peak x_b: %.3f V (no emph), %.3f V (emph)\n', ...
        P.a, max(abs(xbNE)), max(abs(xbPE)));
clear mpxNE mpxPE

%% ===================== B.3 step 3: FM modulation =========================
sNE = fm_mod(xbNE, P.fc, P.fs, P.kf, Ac);
sPE = fm_mod(xbPE, P.fc, P.fs, P.kf, Ac);
[obwFM, obwLo, obwHi] = obw99(sPE, P.fs, 0.99);
fprintf('  Carson BT = %.0f kHz, measured 99%% bandwidth = %.0f kHz (%.0f-%.0f kHz)\n', ...
        P.BT/1e3, obwFM/1e3, obwLo/1e3, obwHi/1e3);

% ---- Bessel check: single-tone FM, beta = df/fm -------------------------
fmT = 15e3; betaT = dfPeak/fmT; Nt = round(0.01*P.fs);     % 10 ms = whole periods
tt  = (0:Nt-1).' / P.fs;
sT  = fm_mod(cos(2*pi*fmT*tt), P.fc, P.fs, P.kf, 1);
ST  = abs(fft(sT)) * 2 / Nt;
nB  = -10:10;
lineAmp = ST(round((P.fc + nB*fmT)*Nt/P.fs) + 1);
besAmp  = abs(besselj(nB, betaT));
besErr  = max(abs(lineAmp(:) - besAmp(:)));
fprintf('  Bessel check (beta = %.1f): max |line - |Jn(beta)|| = %.4f\n', betaT, besErr);
obwT = obw99(sT, P.fs, 0.98);                               % Carson ~ 98 % power
fprintf('  tone FM: Carson 2(df+fm) = %.0f kHz, measured 98%% bandwidth = %.0f kHz\n', ...
        2*(dfPeak + fmT)/1e3, obwT/1e3);

% ---- Figure 8: multiplex spectrum and FM spectrum -----------------------
fig = figure('Name', 'Part B - Figure 1', 'Position', [40 40 1100 900]);
subplot(3, 1, 1);
[f, Pm] = psd_db(xbNE, P.fs, 2^16);
plot(f/1e3, Pm); grid on; xlim([0 60]); ylim(max(Pm) + [-80 8]);
xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title('(a) Stereo multiplex x_b(t) = (L+R) + pilot + (L-R)cos(2\pi 38k t)');
mark_x([15 19 23 38 53], 'k:');
yl = ylim;
text(7.5, yl(2)-4, 'L+R', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
text(19, yl(2)-4, 'pilot', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
text(30.5, yl(2)-4, 'L-R (LSB)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
text(45.5, yl(2)-4, 'L-R (USB)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
subplot(3, 1, 2);
[f, Ps] = psd_db(sPE, P.fs, 2^14);
plot(f/1e3, Ps); grid on; xlim([0 480]); ylim(max(Ps) + [-80 5]);
xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title(sprintf('(b) FM signal: f_c = 200 kHz, Carson B_T = %.0f kHz, measured 99%% bandwidth = %.0f kHz', ...
      P.BT/1e3, obwFM/1e3));
mark_x([P.fc - P.BT/2, P.fc + P.BT/2]/1e3, 'r--', {'Carson', 'Carson'});
mark_x([obwLo obwHi]/1e3, 'g:');
subplot(3, 1, 3);
stem(nB, lineAmp, 'b', 'filled', 'LineWidth', 1.3); hold on;
plot(nB, besAmp, 'ro', 'MarkerSize', 10, 'LineWidth', 1.5);
grid on; xlabel('Sideband index n (frequency f_c + n f_m)'); ylabel('Line amplitude');
title(sprintf('(c) Single-tone FM (f_m = 15 kHz, \\beta = %.0f): simulated lines vs |J_n(\\beta)|', betaT));
legend('simulated FFT', 'Bessel |J_n(\beta)|');
save_fig(fig, figDir, 'Fig08_multiplex_and_FM_spectrum');

%% ======= Noise-free reference outputs (needed to measure the noise) =======
fprintf('\n=== Noise-free receivers ===\n');
o0NE = fm_stereo_rx(sNE, P, false);
o0PE = fm_stereo_rx(sPE, P, true);
fprintf('  noise-free chain vs original: SNR_L = %.1f dB, SNR_R = %.1f dB (with emphasis)\n', ...
        snr_db(Lb(idx), o0PE.L(idx)), snr_db(Rb(idx), o0PE.R(idx)));

%% =============== B.3 steps 4-8: noise, receiver, comparison ==============
fprintf('\n=== Output SNR vs CNR ===\n');
Pc = Ac^2/2;
nC = numel(CNRs);
snrMonoNE = zeros(1, nC); snrMonoPE = zeros(1, nC);
snrStNE   = zeros(1, nC); snrStPE   = zeros(1, nC);
listenNE  = cell(size(CNRlisten)); listenPE = cell(size(CNRlisten));
for i = 1:nC
    N0    = Pc / (P.BT * 10^(CNRs(i)/10));     % CNR = (Ac^2/2) / (N0 * BT)
    sigma = sqrt(N0 * P.fs/2);                 % white noise, two-sided PSD N0/2
    w     = sigma * randn(Nhi, 1);             % SAME noise for both chains
    oNE = fm_stereo_rx(sNE + w, P, false);
    oPE = fm_stereo_rx(sPE + w, P, true);
    snrMonoNE(i) = snr_ref(o0NE.S, oNE.S, idx);
    snrMonoPE(i) = snr_ref(o0PE.S, oPE.S, idx);
    snrStNE(i) = 10*log10((sum(o0NE.L(idx).^2) + sum(o0NE.R(idx).^2)) / ...
                 (sum((oNE.L(idx) - o0NE.L(idx)).^2) + sum((oNE.R(idx) - o0NE.R(idx)).^2)));
    snrStPE(i) = 10*log10((sum(o0PE.L(idx).^2) + sum(o0PE.R(idx).^2)) / ...
                 (sum((oPE.L(idx) - o0PE.L(idx)).^2) + sum((oPE.R(idx) - o0PE.R(idx)).^2)));
    fprintf('  CNR %5.1f dB: mono %6.2f -> %6.2f dB | stereo %6.2f -> %6.2f dB\n', ...
            CNRs(i), snrMonoNE(i), snrMonoPE(i), snrStNE(i), snrStPE(i));
    if CNRs(i) == CNRpsd                       % keep the noise for Fig 9 / Fig 11
        nV   = oNE.v - o0NE.v;                 % noise after the discriminator
        nSNE = oNE.S - o0NE.S;                 % mono output noise, no de-emphasis
        nSPE = oPE.S - o0PE.S;                 % mono output noise, with de-emphasis
        N0psd = N0;  oFig11 = oPE;
    end
    if any(CNRs(i) == CNRlisten)
        jL = find(CNRlisten == CNRs(i));
        listenNE{jL} = [oNE.L oNE.R];  listenPE{jL} = [oPE.L oPE.R];
        tag = strrep(sprintf('%g', CNRs(i)), '.', 'p');
        write_wav(fullfile(wavDir, sprintf('CNR%sdB_without_emphasis.wav', tag)), [oNE.L oNE.R], P.fsa, 0.9);
        write_wav(fullfile(wavDir, sprintf('CNR%sdB_with_emphasis.wav', tag)),    [oPE.L oPE.R], P.fsa, 0.9);
    end
end
write_wav(fullfile(wavDir, 'original_stereo.wav'), [Lb Rb], P.fsa, 0.9);
clear w oNE oPE

%% ============================ Theory ======================================
ff   = linspace(-P.W, P.W, 200001);
Hde2 = 1 ./ (1 + (ff/P.f0).^2);                         % |Hde(f)|^2
I_num    = (2*P.W^3/3) / trapz(ff, ff.^2 .* Hde2);      % improvement factor
I_closed = P.W^3 / (3*P.f0^2*(P.W - P.f0*atan(P.W/P.f0)));
% discriminator output noise PSD (two-sided, V^2/Hz):  N0 f^2 / (Ac^2 kf^2)
K = @(N0) N0 / (Ac^2 * P.kf^2 * P.a^2);                 % after dividing by a
PS0 = mean(o0NE.S(idx).^2);
PLR0 = (mean(o0NE.L(idx).^2) + mean(o0NE.R(idx).^2)) / 2;
gst  = ff.^2 + (ff - fsc).^2 + (ff + fsc).^2;           % L/R noise shape (x K/4)
I_st = trapz(ff, gst) / trapz(ff, gst .* Hde2);         % stereo improvement
N0v  = Pc ./ (P.BT * 10.^(CNRs/10));
thMonoNE = 10*log10(PS0 ./ (K(N0v) * 2*P.W^3/3));
thMonoPE = thMonoNE + 10*log10(I_num);
thStNE   = 10*log10(PLR0 ./ (K(N0v)/4 * trapz(ff, gst)));
thStPE   = thStNE + 10*log10(I_st);
% threshold: first CNR where the measured SNR falls > 1 dB below the theory
iThr = find(snrMonoNE < thMonoNE - 1, 1, 'first');
if isempty(iThr), CNRthr = NaN; else, CNRthr = CNRs(iThr); end
above = CNRs >= 17.5;                                     % well above threshold
gainMono = mean(snrMonoPE(above) - snrMonoNE(above));
gainSt   = mean(snrStPE(above) - snrStNE(above));
fprintf('\n  Improvement factor I: numerical %.2f (%.2f dB), closed form %.2f\n', ...
        I_num, 10*log10(I_num), I_closed);
fprintf('  measured mono gain   = %.2f dB (theory %.2f dB)\n', gainMono, 10*log10(I_num));
fprintf('  measured stereo gain = %.2f dB (theory %.2f dB)\n', gainSt, 10*log10(I_st));
fprintf('  FM threshold appears at CNR ~ %.1f dB\n', CNRthr);
fprintf('  level penalty of pre-emphasis (peak limit) = %.2f dB -> net mono gain %.2f dB\n', ...
        emphPenalty, gainMono - emphPenalty);

% ---- Figure 9: noise PSD after the discriminator ------------------------
fig = figure('Name', 'Part B - Figure 2', 'Position', [40 40 1100 800]);
subplot(2, 1, 1);
[P1, f1] = pwelch_lin(nV, P.fs, 2^14);
keep = f1 <= P.BT/2;  P1 = P1(keep);  f1 = f1(keep);   % inside the receiver BPF
plot(f1/1e3, P1, 'b'); hold on;
plot(f1/1e3, 2*N0psd*f1.^2/(Ac^2*P.kf^2), 'r--', 'LineWidth', 1.8);
grid on; xlim([0 P.BT/2/1e3]);
xlabel('Frequency (kHz)'); ylabel('PSD (V^2/Hz)');
title(sprintf('(a) Noise PSD at the discriminator output (CNR = %d dB): grows like f^2', CNRpsd));
legend('simulated', 'theory: 2 N_0 f^2 / (A_c^2 k_f^2)', 'Location', 'north');
mark_x([15 19 23 53], 'k:', {'15k', '19k', '23k', '53k'});
subplot(2, 1, 2);
[f2, PdB1] = psd_db(nSNE, P.fsa, 4096);
[~,  PdB2] = psd_db(nSPE, P.fsa, 4096);
K0 = K(N0psd);
plot(f2/1e3, PdB1, 'b'); hold on; plot(f2/1e3, PdB2, 'Color', [0 0.6 0]);
plot(f2/1e3, 10*log10(2*K0*f2.^2 + 1e-30), 'r--', 'LineWidth', 1.4);
plot(f2/1e3, 10*log10(2*K0*f2.^2 ./ (1 + (f2/P.f0).^2) + 1e-30), 'k--', 'LineWidth', 1.4);
grid on; xlim([0 15]); ylim([max(PdB1) - 60, max(PdB1) + 5]);
xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title(sprintf('(b) Output (L+R) noise PSD: without and with de-emphasis (noise power reduced by %.1f dB)', ...
      10*log10(sum(nSNE(idx).^2)/sum(nSPE(idx).^2))));
legend('without de-emphasis', 'with de-emphasis', 'theory K f^2', 'theory K f^2 |H_{de}(f)|^2', ...
       'Location', 'southeast');
save_fig(fig, figDir, 'Fig09_noise_PSD_discriminator');

% ---- Figure 10: output SNR vs CNR ----------------------------------------
fig = figure('Name', 'Part B - Figure 3', 'Position', [40 40 1150 500]);
subplot(1, 2, 1);
plot(CNRs, snrMonoNE, 'bo-', 'LineWidth', 1.3); hold on;
plot(CNRs, snrMonoPE, 'rs-', 'LineWidth', 1.3);
plot(CNRs, thMonoNE, 'b--'); plot(CNRs, thMonoPE, 'r--');
grid on; xlabel('CNR (dB)'); ylabel('Output SNR (dB)');
title('(a) Mono (L+R) output SNR vs CNR');
legend('measured, no emphasis', 'measured, with pre/de-emphasis', ...
       'theory, no emphasis', 'theory, with emphasis', 'Location', 'northwest');
if ~isnan(CNRthr), mark_x(CNRthr, 'k-.', {'threshold'}); end
subplot(1, 2, 2);
plot(CNRs, snrStNE, 'bo-', 'LineWidth', 1.3); hold on;
plot(CNRs, snrStPE, 'rs-', 'LineWidth', 1.3);
plot(CNRs, thStNE, 'b--'); plot(CNRs, thStPE, 'r--');
grid on; xlabel('CNR (dB)'); ylabel('Output SNR (dB)');
title('(b) Stereo (L, R) output SNR vs CNR');
legend('measured, no emphasis', 'measured, with pre/de-emphasis', ...
       'theory, no emphasis', 'theory, with emphasis', 'Location', 'northwest');
if ~isnan(CNRthr), mark_x(CNRthr, 'k-.', {'threshold'}); end
save_fig(fig, figDir, 'Fig10_SNR_vs_CNR');

% ---- Figure 11: recovered L and R vs original ----------------------------
fig = figure('Name', 'Part B - Figure 4', 'Position', [40 40 1100 750]);
e = conv(Lb.^2, ones(round(0.02*P.fsa), 1), 'valid'); [~, n0] = max(e(idx(1):idx(end)-1000));
n0 = n0 + idx(1); seg = n0:n0 + round(0.02*P.fsa);
chans = {Lb, oFig11.L, 'L'; Rb, oFig11.R, 'R'};
for c = 1:2
    subplot(2, 2, 2*c-1);
    plot(ta(seg)*1e3, chans{c, 1}(seg), 'b', 'LineWidth', 1.5); hold on;
    plot(ta(seg)*1e3, chans{c, 2}(seg), 'r--', 'LineWidth', 1.1);
    grid on; xlabel('Time (ms)'); ylabel('Amplitude (V)');
    title(sprintf('%s channel: original vs recovered (CNR %d dB, with emphasis)', chans{c, 3}, CNRpsd));
    legend('original', 'recovered', 'Location', 'best');
    subplot(2, 2, 2*c);
    [f, Pa] = psd_db(chans{c, 1}(idx), P.fsa, 4096); [~, Pb] = psd_db(chans{c, 2}(idx), P.fsa, 4096);
    plot(f/1e3, Pa, 'b', 'LineWidth', 1.5); hold on; plot(f/1e3, Pb, 'r--', 'LineWidth', 1.1);
    grid on; xlim([0 20]); ylim(max(Pa) + [-90 5]);
    xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
    title(sprintf('%s channel spectrum (SNR = %.1f dB)', chans{c, 3}, snr_db(chans{c, 1}(idx), chans{c, 2}(idx))));
    legend('original', 'recovered', 'Location', 'southwest');
end
save_fig(fig, figDir, 'Fig11_recovered_L_R');

%% ================== Experiment 5: stereo separation ======================
fprintf('\n=== Stereo separation ===\n');
z0  = zeros(Na, 1);
phiDeg = [0 1 2 5 10 20];
sepL = zeros(size(phiDeg));
xbL = P.a*stereo_mpx(Lb, z0, true, P, c38) + Ap*pilot;    % only LEFT is sent
vL  = fm_discriminator(ideal_filter(fm_mod(xbL, P.fc, P.fs, P.kf, Ac), P.fs, ...
                       P.fc - P.BT/2, P.fc + P.BT/2), P.fc, P.fs, P.kf);
for i = 1:numel(phiDeg)
    o = stereo_decode(vL, P, true, phiDeg(i)*pi/180);
    sepL(i) = 10*log10(sum(o.L(idx).^2) / sum(o.R(idx).^2));
end
xbR = P.a*stereo_mpx(z0, Rb, true, P, c38) + Ap*pilot;    % only RIGHT is sent
vR  = fm_discriminator(ideal_filter(fm_mod(xbR, P.fc, P.fs, P.kf, Ac), P.fs, ...
                       P.fc - P.BT/2, P.fc + P.BT/2), P.fc, P.fs, P.kf);
o = stereo_decode(vR, P, true, 0);
sepR = 10*log10(sum(o.R(idx).^2) / sum(o.L(idx).^2));
% Theory: with a carrier phase error phi the decoder gives D*g*cos(phi), so
% L_out = L(1+g cos phi)/2 and R_out = L(1-g cos phi)/2  ->
% separation = 20log10[(1+g cos phi)/(1-g cos phi)].
% g = gain of the L-R path relative to the L+R path. Ideal system: g = 1.
% The rectangular-rule integrator (cumsum) in fm_mod has the response
% |H| = (w/2)/sin(w/2), w = 2*pi*f/fs, i.e. a tiny extra gain at 38 kHz:
wsc  = 2*pi*fsc/P.fs;
gInt = (wsc/2)/sin(wsc/2);                                  % = 1.0026
sepTh  = 20*log10((1 + cosd(phiDeg)) ./ (1 - cosd(phiDeg)));           % g = 1
sepThG = 20*log10(abs((1 + gInt*cosd(phiDeg)) ./ (1 - gInt*cosd(phiDeg))));
fprintf(['  38 kHz phase error (deg): %s\n  separation L->R (dB)    : %s\n' ...
         '  theory, g = 1 (dB)      : %s\n  theory, g = %.4f (dB) : %s\n'], ...
        sprintf('%8d', phiDeg), sprintf('%8.1f', sepL), sprintf('%8.1f', sepTh), ...
        gInt, sprintf('%8.1f', sepThG));
fprintf('  separation R->L at 0 deg: %.1f dB\n', sepR);

fig = figure('Name', 'Part B - Figure 5', 'Position', [40 40 800 450]);
plot(phiDeg, sepL, 'bo', 'MarkerSize', 9, 'LineWidth', 1.5); hold on;
pp = linspace(0.3, 20, 400);
plot(pp, 20*log10((1 + cosd(pp)) ./ (1 - cosd(pp))), 'k--', 'LineWidth', 1.3);
pp = linspace(0, 20, 400);
plot(pp, 20*log10(abs((1 + gInt*cosd(pp)) ./ (1 - gInt*cosd(pp)))), 'r-', 'LineWidth', 1.1);
grid on; ylim([20 90]);
xlabel('Phase error of the regenerated 38 kHz carrier (degrees)');
ylabel('Stereo separation (dB)');
title(sprintf('Stereo separation (correct carrier: L->R %.1f dB, R->L %.1f dB)', sepL(1), sepR));
legend('simulated', 'theory, ideal integrator (g = 1)', ...
       sprintf('theory, cumsum integrator (g = %.4f)', gInt), 'Location', 'northeast');
save_fig(fig, figDir, 'Fig13_stereo_separation');

%% ===================== Save numbers for the report =======================
if saveOutputs
fid = fopen(fullfile(resDir, 'partB_results.tex'), 'w');
fprintf(fid, '%% Auto-generated by partB_fm_stereo.m -- do not edit by hand\n');
fprintf(fid, '\\newcommand{\\BIth}{%.2f}\n', I_num);
fprintf(fid, '\\newcommand{\\BIthdB}{%.2f}\n', 10*log10(I_num));
fprintf(fid, '\\newcommand{\\BIclosed}{%.2f}\n', I_closed);
fprintf(fid, '\\newcommand{\\BgainMono}{%.2f}\n', gainMono);
fprintf(fid, '\\newcommand{\\BIst}{%.2f}\n', I_st);
fprintf(fid, '\\newcommand{\\BIstdB}{%.2f}\n', 10*log10(I_st));
fprintf(fid, '\\newcommand{\\BgainSt}{%.2f}\n', gainSt);
fprintf(fid, '\\newcommand{\\BBT}{%.0f}\n', P.BT/1e3);
fprintf(fid, '\\newcommand{\\BOBW}{%.0f}\n', obwFM/1e3);
fprintf(fid, '\\newcommand{\\BCNRthr}{%.1f}\n', CNRthr);
fprintf(fid, '\\newcommand{\\BBesselErr}{%.4f}\n', besErr);
fprintf(fid, '\\newcommand{\\BsepL}{%.1f}\n', sepL(1));
fprintf(fid, '\\newcommand{\\BsepR}{%.1f}\n', sepR);
fprintf(fid, '\\newcommand{\\Bscale}{%.4f}\n', P.a);
fprintf(fid, '\\newcommand{\\BOBWtone}{%.0f}\n', obwT/1e3);
fprintf(fid, '\\newcommand{\\BgInt}{%.4f}\n', gInt);
fprintf(fid, '\\newcommand{\\BpeakNE}{%.3f}\n', max(abs(xbNE)));
fprintf(fid, '\\newcommand{\\BpeakPE}{%.3f}\n', max(abs(xbPE)));
fprintf(fid, '\\newcommand{\\BemphPenalty}{%.2f}\n', emphPenalty);
fprintf(fid, '\\newcommand{\\BnetGain}{%.2f}\n', gainMono - emphPenalty);
fprintf(fid, '\\newcommand{\\BmonoStPenalty}{%.1f}\n', mean(snrMonoNE(above) - snrStNE(above)));
fclose(fid);

fid = fopen(fullfile(resDir, 'tabB_snr.tex'), 'w');
for i = 1:nC
    fprintf(fid, '%.1f & %.1f & %.1f & %.1f & %.1f & %.1f & %.1f & %.1f & %.1f \\\\\n', CNRs(i), ...
            snrMonoNE(i), thMonoNE(i), snrMonoPE(i), thMonoPE(i), snrMonoPE(i) - snrMonoNE(i), ...
            snrStNE(i), snrStPE(i), snrStPE(i) - snrStNE(i));
end
fclose(fid);

fid = fopen(fullfile(resDir, 'tabB_sep.tex'), 'w');
for i = 1:numel(phiDeg)
    if phiDeg(i) == 0, th = '$\infty$'; else, th = sprintf('%.1f', sepTh(i)); end
    fprintf(fid, '%d & %s & %s & %.1f \\\\\n', phiDeg(i), fmt_db(sepL(i)), th, sepThG(i));
end
fclose(fid);
save(fullfile(resDir, 'partB_results.mat'), 'CNRs', 'snrMonoNE', 'snrMonoPE', 'snrStNE', ...
     'snrStPE', 'thMonoNE', 'thMonoPE', 'thStNE', 'thStPE', 'I_num', 'I_st', 'CNRthr', ...
     'gainMono', 'gainSt', 'sepL', 'sepR', 'phiDeg', 'obwFM', 'besErr');
end

%% ============================ Listening test =============================
if playSounds
    fprintf('\n=== Listening test ===\n');
    play_clip([Lb Rb], P.fsa, 'ORIGINAL stereo music', Tdur);
    for j = 1:numel(CNRlisten)
        play_clip(listenNE{j}, P.fsa, sprintf('CNR = %g dB, WITHOUT pre/de-emphasis', CNRlisten(j)), Tdur);
        play_clip(listenPE{j}, P.fsa, sprintf('CNR = %g dB, WITH pre/de-emphasis', CNRlisten(j)), Tdur);
    end
end
fprintf('\nPart B finished.\n');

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

function s = fm_mod(x, fc, fs, kf, Ac)
%FM_MOD  FM modulator by numerical integration of the message:
%   s(t) = Ac cos( 2*pi*fc*t + 2*pi*kf * integral(x) )
%   kf in Hz/V, so the instantaneous frequency is fc + kf*x(t).
if nargin < 5, Ac = 1; end
x   = x(:);
t   = (0:length(x)-1).' / fs;
phi = 2*pi*kf * cumsum(x) / fs;          % rectangular-rule integration
s   = Ac * cos(2*pi*fc*t + phi);
end

function v = fm_discriminator(r, fc, fs, kf)
%FM_DISCRIMINATOR  Limiter + discriminator (differentiator + envelope detector).
%   1) Limiter: removes amplitude variations (noise AM). An ideal hard limiter
%      followed by a band-pass filter gives cos(theta(t)) with constant
%      amplitude; we implement exactly that by dividing by the envelope.
%   2) Differentiator: d/dt cos(theta) = -theta'(t) sin(theta)
%      -> an AM signal whose envelope is theta'(t) = 2*pi*(fc + kf*x(t)).
%      Implemented as the ideal j*2*pi*f transfer function.
%   3) Envelope detector: |analytic signal|.
%   Output v(t) = (envelope/(2*pi) - fc)/kf  ~  x(t)  (in volts).
r  = r(:);
N  = length(r);
z  = hilbert(r);
rl = real(z ./ abs(z));                         % 1) limiter
f  = (0:N-1).' * fs / N;
f(f >= fs/2) = f(f >= fs/2) - fs;
d  = real(ifft(1j*2*pi*f .* fft(rl)));          % 2) differentiator
env = abs(hilbert(d));                          % 3) envelope detector
v  = (env/(2*pi) - fc) / kf;
end

function y = emphasis(x, fs, f0, type)
%EMPHASIS  Pre-emphasis / de-emphasis filters (frequency-domain, exact):
%   'pre' : Hpe(f) = 1 + j f/f0
%   'de'  : Hde(f) = 1 / (1 + j f/f0)
%   f0 = 1/(2*pi*tau), tau = 75 us -> f0 ~ 2.1 kHz
x = x(:);
N = length(x);
f = (0:N-1).' * fs / N;
f(f >= fs/2) = f(f >= fs/2) - fs;
H = 1 + 1j*f/f0;
if strcmpi(type, 'de'), H = 1 ./ H; end
y = real(ifft(fft(x) .* H));
end

function y = fft_interp(x, L)
%FFT_INTERP  Ideal (band-limited) interpolation by an integer factor L
%   (zero-padding the spectrum). Used to go from 48 kHz to 960 kHz.
x = x(:);
N = length(x);
X = fft(x);
h = floor(N/2);
Y = [X(1:h+1); zeros(N*(L-1), 1); X(h+2:end)];
if mod(N, 2) == 0            % split the Nyquist bin symmetrically
    Y(h+1) = X(h+1)/2;
    Y(h+1 + N*(L-1)) = X(h+1)/2;
end
y = real(ifft(Y)) * L;
end

function mpx = stereo_mpx(Lb, Rb, useEmph, P, c38)
%STEREO_MPX  Audio part of the FM-stereo multiplex (before scaling):
%   mpx(t) = (L+R) + (L-R) cos(2*pi*38k*t)
%   Lb, Rb : left/right audio at P.fsa (48 kHz), band-limited to 15 kHz
%   useEmph: true -> pre-emphasis Hpe(f) = 1 + j f/f0 on L and R first
%   c38    : 38 kHz sub-carrier (derived from the pilot) at P.fs
if useEmph
    Lb = emphasis(Lb, P.fsa, P.f0, 'pre');
    Rb = emphasis(Rb, P.fsa, P.f0, 'pre');
end
S = fft_interp(Lb + Rb, P.up);      % L+R  (0-15 kHz)  at 960 kHz
D = fft_interp(Lb - Rb, P.up);      % L-R  baseband    at 960 kHz
mpx = S + D .* c38;                 % L-R as DSB-SC on 38 kHz (23-53 kHz)
end

function out = stereo_decode(v, P, useEmph, phi38)
%STEREO_DECODE  FM-stereo decoder working on the discriminator output v(t).
%   1) narrow BPF around 19 kHz -> pilot
%   2) frequency doubler: cos(2*theta) = 2cos^2(theta) - 1 -> 38 kHz carrier
%   3) L+R = LPF_15k{v};   L-R = 2*LPF_15k{v * c38}   (coherent detection)
%   4) matrix: L = (S+D)/2, R = (S-D)/2
%   5) de-emphasis Hde(f) = 1/(1 + j f/f0) on L and R (if useEmph)
%   phi38 (optional, rad): deliberate phase error of the 38 kHz carrier.
if nargin < 4, phi38 = 0; end
v   = v(:);
pil = ideal_filter(v, P.fs, P.fp - P.pilotBW/2, P.fp + P.pilotBW/2);
zp  = hilbert(pil);
zp  = zp ./ abs(zp);                    % pilot with unit amplitude
c38 = real(zp.^2 .* exp(1j*phi38));     % = 2cos^2(theta)-1 = cos(2 theta)
S   = ideal_filter(v, P.fs, 0, P.W) / P.a;
D   = 2 * ideal_filter(v .* c38, P.fs, 0, P.W) / P.a;
S   = S(1:P.up:end);                    % back to 48 kHz (already band-limited)
D   = D(1:P.up:end);
L   = (S + D)/2;
R   = (S - D)/2;
if useEmph
    L = emphasis(L, P.fsa, P.f0, 'de');
    R = emphasis(R, P.fsa, P.f0, 'de');
    S = emphasis(S, P.fsa, P.f0, 'de');
end
out.S = S; out.L = L; out.R = R;
end

function out = fm_stereo_rx(r, P, useEmph)
%FM_STEREO_RX  Complete FM-stereo receiver:
%   BPF (Carson bandwidth) -> limiter -> discriminator -> stereo decoder.
rb  = ideal_filter(r, P.fs, P.fc - P.BT/2, P.fc + P.BT/2);   % receiver BPF
v   = fm_discriminator(rb, P.fc, P.fs, P.kf);
out = stereo_decode(v, P, useEmph);
out.v = v;
end

function s = snr_db(ref, y)
%SNR_DB  Output SNR (dB) of y measured against the reference ref:
%   SNR = 10 log10( sum(ref^2) / sum((y - ref)^2) )
%   Everything that is not the reference (noise, crosstalk, distortion)
%   counts as error.
ref = ref(:); y = y(:);
s = 10*log10( sum(ref.^2) / sum((y - ref).^2) );
end

function s = snr_ref(y0, y, idx)
%SNR_REF  Output SNR (dB) where the noise is the difference between the noisy
%   output y and the noise-free output y0 of the SAME chain (so only the
%   channel noise is counted). idx = samples used (edges removed).
if nargin < 3, idx = 1:numel(y0); end
s = 10*log10( sum(y0(idx).^2) / sum((y(idx) - y0(idx)).^2) );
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

function [P, f] = pwelch_lin(x, fs, nfft)
%PWELCH_LIN  Welch PSD (one-sided, linear units V^2/Hz).
[~, ~, P] = psd_db(x, fs, nfft);
f = (0:nfft/2).' * fs / nfft;
end

function [bw, flo, fhi] = obw99(x, fs, frac)
%OBW99  Occupied bandwidth containing a fraction frac (default 99 %) of the
%   signal power (computed from the one-sided power spectrum).
if nargin < 3, frac = 0.99; end
x = x(:); N = length(x);
X = abs(fft(x)).^2;
X = X(1:floor(N/2));
f = (0:floor(N/2)-1).' * fs / N;
c = cumsum(X) / sum(X);
flo = f(find(c >= (1-frac)/2, 1, 'first'));
fhi = f(find(c >= 1-(1-frac)/2, 1, 'first'));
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

function x = synth_music(T, fs)
%SYNTH_MUSIC  Stereo music-like test signal (only used when audio/music.wav
%   is missing). Left and right carry different notes so that stereo
%   separation can be measured. Replace it with a real clip for the report!
t = (0:round(T*fs)-1).' / fs;
notesL = [262 330 392 523 440 349];  notesR = [196 247 294 392 330 262];
x = zeros(numel(t), 2);
seg = T / numel(notesL);
for i = 1:numel(notesL)
    idx = t >= (i-1)*seg & t < i*seg;
    tt  = t(idx) - (i-1)*seg;
    env = exp(-2.5*tt);
    for h = 1:12   % rich harmonic content up to ~6 kHz
        x(idx,1) = x(idx,1) + env .* sin(2*pi*h*notesL(i)*tt) / h;
        x(idx,2) = x(idx,2) + env .* sin(2*pi*h*notesR(i)*tt) / h^0.8;
    end
end
% a little "cymbal" noise for high-frequency content
x = x + 0.02*randn(size(x)) .* [exp(-8*mod(t,0.5)) exp(-8*mod(t+0.25,0.5))];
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
