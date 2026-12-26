function out = toa_sim(nTrials, cases, snr)
%TOA_SIM  TDOA error for three ways of timing a pulse at two receivers.
%
%   toa_sim                       500 trials per point, both pulses
%   toa_sim(nTrials)              nTrials per point
%   toa_sim(nTrials, cases, snr)  cases: 1 = BT 32, 2 = BT 1000
%
%   1. Leading edge:   first half-amplitude crossing of the envelope at each
%                      receiver, then subtract. Unknown signal.
%   2. Matched filter: correlation peak against the known pulse at each
%                      receiver, then subtract. Known signal.
%   3. Cross-correlation of the two received signals. Unknown signal.
%
%   The pulse is random BPSK chips limited to bandwidth B (flat spectrum on
%   average). SNR is signal power during the pulse over noise power in B, and
%   is the same at both receivers. The capture window is twice the pulse.
%
%   Two numbers are reported for each method:
%     error  median |error| / 0.6745. This equals the standard deviation for
%            Gaussian errors and is not affected by rare large misses.
%     miss   fraction of trials with an error larger than 1/B (one chip).
%   The RMS error, which includes the misses, is returned in out{c}.rms.
%
%   Base MATLAB only; also runs in Octave.

if nargin < 1, nTrials = 500; end
if nargin < 2, cases = 1:2; end
if nargin < 3, snr = -20:2.5:40; end
Bs = [5e6 10e6];                         % bandwidth, Hz
Ts = [6.4e-6 100e-6];                    % pulse length, s
out = cell(1, numel(Bs));
for c = cases
    rng(c);
    out{c} = run_case(Bs(c), Ts(c), snr, nTrials);
end
if numel(cases) == 2, plot_results(out, Bs, Ts); end
end

% =========================================================================
function r = run_case(B, T, snr, nTrials)
w.os = 4;                                % samples per chip
w.fs = w.os*B;
w.Nc = round(B*T);                       % chips in the pulse (= BT)
w.K  = 2;                                % capture window / pulse length
w.N  = w.K*w.Nc*w.os;                    % samples in the window
w.f  = ifftshift((0:w.N-1).' - w.N/2)/w.N;   % cycles/sample
w.H  = abs(w.f) < 0.5/w.os;              % band limit to B
nS   = numel(snr);
r.snr = snr(:);  r.rms = zeros(nS,3);  r.sd = r.rms;  r.miss = r.rms;  r.th = r.rms;
fprintf('B = %g MHz, T = %g us, BT = %d, %d trials\n', B/1e6, T*1e6, w.Nc, nTrials);
fprintf('             error (ns)                      theory (ns)                miss (%%)\n');
fprintf('  SNR    edge     matched  xcorr       edge     matched  xcorr     edge  match  xcorr\n');
for k = 1:nS
    xi = 10^(snr(k)/10);
    e = zeros(nTrials,3);
    for m = 1:nTrials
        S = pulse_spectrum(w);
        d = 4*(rand(1,2) - 0.5)*w.os;    % true delays, samples
        X1 = receive(S, d(1), xi, w);
        X2 = receive(S, d(2), xi, w);
        e(m,1) = edge_toa(X1, w) - edge_toa(X2, w);
        e(m,2) = peak_lag(X1.*conj(S), w) - peak_lag(X2.*conj(S), w);
        e(m,3) = peak_lag(X1.*conj(X2), w);
        e(m,:) = e(m,:) - (d(1) - d(2));
    end
    e = e/w.fs*1e9;
    r.rms(k,:) = sqrt(mean(e.^2, 1));
    r.sd(k,:)  = median(abs(e), 1)/0.6745;
    r.miss(k,:) = mean(abs(e) > 1e9/B, 1);
    r.th(k,:)  = tdoa_theory(xi, xi, B, T, w.K)*1e9;
    fprintf('%6.1f  %8.3g %8.3g %8.3g   %8.3g %8.3g %8.3g   %5.1f  %5.1f  %5.1f\n', ...
            snr(k), r.sd(k,:), r.th(k,:), 100*r.miss(k,:));
end
end

function s = tdoa_theory(x1, x2, B, T, K)
% Standard deviation of the TDOA in seconds: [edge, matched filter, xcorr].
Brms = B/sqrt(12);                       % flat spectrum
tr   = 1/(1.36*B);                       % amplitude / slope at half amplitude
edge = tr*sqrt(1/(2*x1) + 1/(2*x2));
g    = 1/(8*pi^2*Brms^2*B*T);
mf   = sqrt(g*(1/x1 + 1/x2));
xc   = sqrt(g*(1/x1 + 1/x2 + K/(x1*x2)));
s = [edge mf xc];
end

% ======================= Signal and estimators ===========================
function S = pulse_spectrum(w)
% Random BPSK chips, one impulse per chip, band limited to B. Unit power.
s = zeros(w.N, 1);
i0 = round((w.N - w.Nc*w.os)/2);
s(i0 + (0:w.Nc-1)*w.os + 1) = 2*(rand(w.Nc,1) > 0.5) - 1;
S = w.os*fft(s).*w.H;
end

function X = receive(S, d, xi, w)
% Delay, random carrier phase, and noise of power 1/xi in bandwidth B.
n = (randn(w.N,1) + 1i*randn(w.N,1))*sqrt(w.os/(2*xi));
X = S.*exp(-2i*pi*w.f*d)*exp(2i*pi*rand) + fft(n).*w.H;
end

function t = edge_toa(X, w)
% First crossing of half the pulse amplitude. The amplitude is estimated from
% the middle half of the pulse.
a = abs(ifft(X));
m = round(w.N/2) + (-round(w.Nc*w.os/4):round(w.Nc*w.os/4));
thr = 0.5*sqrt(mean(a(m).^2));
i = find(a(2:end) >= thr & a(1:end-1) < thr, 1);
if isempty(i), t = w.N*rand; return; end
t = i - 1 + (thr - a(i))/(a(i+1) - a(i));
end

function t = peak_lag(C, w)
% Peak of the correlation, from a zero padded inverse FFT and a parabola.
up = 4;  L = up*w.N;  h = w.N/2;
c = abs(ifft([C(1:h); zeros(L - w.N, 1); C(h+1:end)]));
[~, i] = max(c);
q = c(mod(i + (-2:0), L) + 1);
i = i - 1 + 0.5*(q(1) - q(3))/(q(1) - 2*q(2) + q(3));
if i > L/2, i = i - L; end
t = i/up;
end

% ================================ Plots ==================================
function plot_results(out, Bs, Ts)
figure('Color', 'w');
name = {'Leading edge', 'Matched filter', 'Cross-correlation'};
col = [0.15 0.49 0.88; 0.96 0.45 0.19; 0 0.72 0.58];
for c = 1:2
    r = out{c};  h = zeros(1,3);
    subplot(2, 2, c);
    for j = 1:3
        y = r.sd(:,j);
        y(r.miss(:,j) >= 0.1) = NaN;     % hide points with many misses
        h(j) = semilogy(r.snr, y, 'o', 'Color', col(j,:)); hold on
        semilogy(r.snr, r.th(:,j), '-', 'Color', col(j,:));
    end
    grid on; legend(h, name); title(sprintf('BT = %d', round(Bs(c)*Ts(c))));
    xlabel('SNR (dB)'); ylabel('TDOA error (ns)');
    subplot(2, 2, c + 2);
    for j = 1:3
        plot(r.snr, 100*r.miss(:,j), 'o-', 'Color', col(j,:)); hold on
    end
    grid on; xlabel('SNR (dB)'); ylabel('Misses (%)'); ylim([0 100]);
end
end
