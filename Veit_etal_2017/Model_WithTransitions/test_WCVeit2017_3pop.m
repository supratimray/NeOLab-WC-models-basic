function [rE, rSOM, rPV, slowPeakF, slowPeakA, fastPeakF, fastPeakA, t, y] = ...
    test_WCVeit2017_3pop(iEL4, surroundSize, displayFlag, newWCParams, alpha)

if nargin < 1 || isempty(iEL4);         iEL4 = 1.2;          end
if nargin < 2 || isempty(surroundSize); surroundSize = 2.5;  end
if nargin < 3 || isempty(displayFlag);  displayFlag = 1;     end
if nargin < 4;                          newWCParams = [];    end
if nargin < 5;                          alpha = [];          end  

% Load parameters using alpha switch
wcParams = defaultParams_JS3pop_DualGamma(alpha);

% Apply external overrides from newWCParams if provided
if ~isempty(newWCParams)
    flds = fieldnames(newWCParams);
    for k = 1:numel(flds)
        wcParams.(flds{k}) = newWCParams.(flds{k});
    end
end

% Ensure zeroed populations remain zeroed even if newWCParams had non-zero L4 inputs
if ~isempty(alpha)
    if alpha == 0
        wcParams.W_SOM_L4  = 0.0;
        wcParams.W_SOM_L23 = 0.0;
    elseif alpha == 1
        wcParams.W_PV_L4   = 0.0;
        wcParams.W_PV_L23  = 0.0;
    end
end

% Surround horizontal L2/3 drive
MIN_iEL23 = 1.4;
m_iEL23   = 0.2;
if surroundSize >= 1
    iEL23 = MIN_iEL23 + (surroundSize - 1) * m_iEL23;
else
    iEL23 = 0;
end

stimParams.eL4          = iEL4;  % L4 input drive (steady-state mean I_L4)
stimParams.eL23         = iEL23; % L2/3 input drive (steady-state mean I_L23)

% OU Noise Parameters (verbatim from generate_OUinput_rectifiedsine.m & OU_noise_lopass_form.m)
stimParams.theta_L4_Hz   = 16;   % outhetas{1} = 2*pi*16 (fast feedforward drive)
stimParams.theta_L23_Hz  = 1;    % outhetas{2} = 2*pi*1  (slow surround drive)
stimParams.sigmamult_L4  = 1;    % sigmamult{1} = 1 (no extra c_ou scaling)
stimParams.sigmamult_L23 = 1;    % sigmamult{2} = 1
stimParams.beta_burst    = 17.5;

dt     = 0.05;                   % ms (matches 0.5e-4 s in run_KkSR_rectsine.m)
dt_sec = dt / 1000;              % 0.5e-4 seconds
t      = (0:dt:2000)';
N      = numel(t);

theta_L4  = 2 * pi * stimParams.theta_L4_Hz;   % rad/s
theta_L23 = 2 * pi * stimParams.theta_L23_Hz;  % rad/s
tau_L4    = 1 / theta_L4;                      % seconds (taus = 1./theta)
tau_L23   = 1 / theta_L23;                     % seconds (taus = 1./theta)

% Uncorrelated Gaussian input: wnoise = cov_uncorrelatednoise .* meanip .* randn
rng(1);
wnoise_L4  = stimParams.sigmamult_L4  * stimParams.eL4  * randn(N, 1);
wnoise_L23 = stimParams.sigmamult_L23 * stimParams.eL23 * randn(N, 1);

% First-order low-pass filter ODE solved via forward Euler (OU_noise_lopass_form + eulerMethod)
iL4  = zeros(N, 1);
iL23 = zeros(N, 1);
for k = 1:N-1
    iL4(k+1)  = iL4(k)  + ((-iL4(k)  + stimParams.eL4  + wnoise_L4(k))  / tau_L4)  * dt_sec;
    iL23(k+1) = iL23(k) + ((-iL23(k) + stimParams.eL23 + wnoise_L23(k)) / tau_L23) * dt_sec;
end

% Zero-mean fluctuations so eqn_WCVeit2017_3pop reconstructs eL4 + nL4 = iL4 and eL23 + nL23 = iL23
nL4  = iL4  - stimParams.eL4;
nL23 = iL23 - stimParams.eL23;

raw_diff = nL23 - nL4;
hp_diff  = raw_diff - movmean(raw_diff, round(400/dt));  
burst_ou = movmean(movmean(hp_diff, round(150/dt)), round(110/dt));  
ss_idx   = (t >= 1000);
burst_ou = burst_ou - mean(burst_ou(ss_idx));
burst_ou = burst_ou / (std(burst_ou(ss_idx)) + eps);


y = zeros(N, 3);
y(1, :) = [0.1 0.1 0.1];
for k = 1:N-1
    yk = y(k, :)';
    f1 = eqn_WCVeit2017_3pop(yk, [nL4(k);   nL23(k);   burst_ou(k)],   wcParams, stimParams);
    f2 = eqn_WCVeit2017_3pop(yk + dt*f1, [nL4(k+1); nL23(k+1); burst_ou(k+1)], wcParams, stimParams);
    y(k+1, :) = (yk + 0.5*dt*(f1 + f2))';
end


% Steady-state analysis window (last 1000 ms)
analysisIdx = (t >= 1000);
rE   = mean(y(analysisIdx, 1));
rSOM = mean(y(analysisIdx, 2));
rPV  = mean(y(analysisIdx, 3));

% Downsample to 1 ms grid for getGammaAndHarmonicProperties (T = 1.0 s, Fs = 1000 Hz)
tMS = 1001:2000;

% Downsample each population rate to 1 ms grid (T = 1.0 s, Fs = 1000 Hz)
rE_interp   = interp1(t, y(:, 1), tMS, 'linear');
rSOM_interp = interp1(t, y(:, 2), tMS, 'linear');
rPV_interp  = interp1(t, y(:, 3), tMS, 'linear');

% Composite LFP proxy: LFP_proxy(t) = W_EE * r_E(t) + W_EP * r_P(t) + W_ES * r_S(t)
lfp_proxy = wcParams.W_EE    * rE_interp + ...
    wcParams.W_E_PV  * rPV_interp + ...
    wcParams.W_E_SOM * rSOM_interp;

% Zero-mean detrend for spectral analysis
x = lfp_proxy(:) - mean(lfp_proxy);


% Dual-band peak extraction via unmodifiable lab helper function
[slowPeakF, slowPeakA, ~, ~, ~] = getGammaAndHarmonicProperties(x, [20 45], 10, tMS);
[fastPeakF, fastPeakA, ~, ~, ~] = getGammaAndHarmonicProperties(x, [45 80], 10, tMS);

if displayFlag
    Fs = round(1000 ./ (tMS(2) - tMS(1)));
    T  = length(tMS) / 1000;
    freqVals = 0:1/T:(Fs - 1/T);
    fftE = fft(x);
    figure('Color', 'w', 'Position', [100 100 850 600]);

    % Subplot 1: Population Firing Rates
    subplot(2, 1, 1);
    plot(t, y(:, 1), 'r', 'LineWidth', 1.5); hold on;
    plot(t, y(:, 2), 'Color', [0.9 0.6 0.0], 'LineWidth', 1.5); % SOM
    plot(t, y(:, 3), 'Color', [0.1 0.7 0.2], 'LineWidth', 1.5); % PV
    xlim([1500 2000]);
    legend('E (Pyramidal)', 'SOM (Slow)', 'PV (Fast)', 'Location', 'northeast');
    xlabel('Time (ms)');
    ylabel('Firing Rate (a.u.)');
    title(sprintf("Population Firing Rates"));
    grid on;

    % Subplot 2: LFP-PSD Spectrum with Dual Gamma Peaks
    subplot(2, 1, 2);
    plot(freqVals, log10(abs(fftE).^2 + eps), 'w', 'LineWidth', 1.2); hold on;
    
    xlim([10 100]);
    xlabel('Frequency (Hz)');
    ylabel('log_{10}(Power)');
    title(sprintf('PSD of LFP Proxy'));
    legend('LFP Spectrum');
    grid on;

    % Standalone graph: alpha_t vs. t
    alpha_t_vec = 1 ./ (1 + exp(-stimParams.beta_burst * burst_ou));

    figure('Color', 'w', 'Position', [150 150 850 300]);
    plot(t, alpha_t_vec, 'w', 'LineWidth', 1.5);
    xlim([1500 2000]);
    ylim([-0.05 1.05]);
    xlabel('Time (ms)');
    ylabel('\alpha_t');
    title('\alpha_t vs. Time');
    grid on;
end

end

function wcParams = defaultParams_JS3pop_DualGamma(alpha)
if nargin < 1 || isempty(alpha)
    alpha = 0.5; % Default is Collective
end

% Compute scaling factors in [0, 1]
k_SOM = min(1, 2 * alpha);
k_PV  = min(1, 2 * (1 - alpha));

% Baseline synaptic weights
wcParams.W_EE      = 16.0;
wcParams.W_E_PV    = 35.0  * k_PV;  
wcParams.W_PV_E    = 20.0  * k_PV;
wcParams.W_PV_PV   = 1.0   * k_PV;

wcParams.W_E_SOM   = 35.0  * k_SOM;
wcParams.W_SOM_E   = 3.5   * k_SOM;
wcParams.W_SOM_SOM = 0.025 * k_SOM;
wcParams.W_SOM_PV  = 0.0;
wcParams.W_PV_SOM  = 1.0   * (k_SOM * k_PV); % Cross-inhibition requires both

% Drives
wcParams.W_EE_L4   = 0.0;
wcParams.W_SOM_L4  = 0.0;
wcParams.W_PV_L4   = 0.0;

wcParams.W_EE_L23  = 0.0;
wcParams.W_SOM_L23 = 1.0   * k_SOM;
wcParams.W_PV_L23  = 0.4   * k_PV;

% Kinetics and Activation (remain constant)
wcParams.tau_E     = 4.0;  %4   
wcParams.tau_PV    = 6.8;  %6  
wcParams.tau_SOM   = 15.0; %15   

wcParams.theta_E   = -11.0;
wcParams.m_E       = 0.25;
wcParams.theta_SOM = 3.2;    
wcParams.m_SOM     = 1.0;    
wcParams.theta_PV  = 10.5;   
wcParams.m_PV      = 0.008;
end