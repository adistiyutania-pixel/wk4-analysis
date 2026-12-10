%% windkessel_analysis.m
% Input Impedance Characteristics of a Four-Element Windkessel RLC Analog
% under Varying Arterial Compliance (C): Analytical & MATLAB Validation
% Author: Adisti Yutania Putri (NRP 2042261077) - ITS
% Grounded in Hafid & Abdullah (2023) Table 1 [6]

clear; clc; close all;

outDir = fullfile(fileparts(mfilename('fullpath')), '..', 'figures');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% 1. Model Parameters from Hafid & Abdullah (2023) Table 1 [6]
Rc = 0.67;      % Proximal / total arterial resistance E (Ohm)
Rp = 0.29;      % Peripheral vascular resistance R (Ohm)
L  = 0.037;     % Blood column inertance I (H = 37 mH)

% Compliance sweep: 0.019 F (Young healthy), 0.014 F (Mild stiffness),
% 0.010 F (Middle-aged/Older from Table 1), 0.006 F (Severe stiffness)
C_vals   = [0.019, 0.014, 0.010, 0.006];
C_labels = { ...
    'C = 0.019 F (Healthy / Young baseline)', ...
    'C = 0.014 F (Mild arterial stiffness)', ...
    'C = 0.010 F (Middle-aged / Older)', ...
    'C = 0.006 F (Severe arterial stiffness)'};
colors = {'#0072BD', '#D95319', '#EDB120', '#A2142F'};

f = logspace(-1, 2, 1000);   % 0.1 Hz to 100 Hz
w = 2 * pi * f;

%% 2. Reduced Series RLC Metrics (Step 2 Baseline Comparison)
fprintf('=== REDUCED SERIES RLC METRICS (Rp = %.2f Ohm, L = %.3f H) ===\n', Rp, L);
f0_vals = zeros(size(C_vals));
for k = 1:length(C_vals)
    C = C_vals(k);
    f0    = 1 / (2 * pi * sqrt(L * C));
    f0_vals(k) = f0;
    Q     = (1 / Rp) * sqrt(L / C);
    BW    = f0 / Q;
    zeta  = (Rp / 2) * sqrt(C / L);
    alpha = Rp / (2 * L);
    fprintf('C=%.3f F | f0=%.4f Hz | Q=%.4f | BW=%.4f Hz | zeta=%.4f | alpha=%.4f s^-1\n', ...
        C, f0, Q, BW, zeta, alpha);
end
fprintf('f0 relative increase (0.019 -> 0.006 F): +%.2f %%\n', ...
    100 * (f0_vals(end) - f0_vals(1)) / f0_vals(1));

% Classical vs. quantum regime check (T = 310 K, f0 = baseline)
hbar = 1.054571817e-34;
kB   = 1.380649e-23;
T    = 310;
w0   = 2 * pi * f0_vals(1);
fprintf('Quantum ratio hbar*w0/(kB*T) = %.2e (w0 = %.3f rad/s)\n', (hbar * w0) / (kB * T), w0);

%% 3. Full Four-Element Windkessel (WK4p) Input Impedance
% Topology from Fig. 1 of [6]: Z_in(jw) = (Rc || jwL) + (Rp || 1/(jwC))
Z_mag_all   = zeros(length(C_vals), length(f));
Z_phase_all = zeros(length(C_vals), length(f));

sample_freqs = [1.0, 2.0, 6.0, 10.0, 20.0];
ws = 2 * pi * sample_freqs;

fprintf('\n=== FULL 4-ELEMENT WINDKESSEL Z_in(jw) AT KEY FREQUENCIES ===\n');
for k = 1:length(C_vals)
    C = C_vals(k);
    Z1 = (Rc .* (1j * w * L)) ./ (Rc + 1j * w * L);
    Z2 = Rp ./ (1 + 1j * w * Rp * C);
    Z_in = Z1 + Z2;
    Z_mag_all(k, :)   = abs(Z_in);
    Z_phase_all(k, :) = rad2deg(angle(Z_in));

    Z1s = (Rc .* (1j * ws * L)) ./ (Rc + 1j * ws * L);
    Z2s = Rp ./ (1 + 1j * ws * Rp * C);
    Zs  = Z1s + Z2s;
    fprintf('C=%.3f F: ', C);
    for m = 1:length(sample_freqs)
        fprintf('f=%.0fHz: |Z|=%.4f Ohm (%.2f deg); ', ...
            sample_freqs(m), abs(Zs(m)), rad2deg(angle(Zs(m))));
    end
    fprintf('\n');
end

%% 4. WK3 vs WK4 Comparison (Effect of Inertance L at Healthy C = 0.019 F)
C_ref = 0.019;
% WK4 (with L = 0.037 H)
Z_wk4 = (Rc .* (1j * w * L)) ./ (Rc + 1j * w * L) + Rp ./ (1 + 1j * w * Rp * C_ref);
% WK3 (without L: L -> infinity or open branch leaving Rc in series with Rp||C)
Z_wk3_series = Rc + Rp ./ (1 + 1j * w * Rp * C_ref);
% WK2 (no Rc, no L: Rp || C)
Z_wk2 = Rp ./ (1 + 1j * w * Rp * C_ref);

rmse_wk4_wk3 = sqrt(mean((abs(Z_wk4) - abs(Z_wk3_series)).^2));
rmse_wk4_wk2 = sqrt(mean((abs(Z_wk4) - abs(Z_wk2)).^2));
[max_diff_wk4_wk3, idx_max] = max(abs(abs(Z_wk4) - abs(Z_wk3_series)));
fprintf('\n=== MODEL ABLATION (C = 0.019 F, 0.1-100 Hz) ===\n');
fprintf('RMSE |Z| WK4 vs WK3 (Rc + Rp||C): %.4f Ohm (max diff %.4f Ohm at f=%.2f Hz)\n', ...
    rmse_wk4_wk3, max_diff_wk4_wk3, f(idx_max));
fprintf('RMSE |Z| WK4 vs WK2 (Rp||C):      %.4f Ohm\n', rmse_wk4_wk2);
fprintf('|Z| at 20 Hz increase (0.019 -> 0.006 F): +%.2f %%\n', ...
    100 * (Z_mag_all(end, find(f >= 20, 1)) - Z_mag_all(1, find(f >= 20, 1))) / Z_mag_all(1, find(f >= 20, 1)));

%% 5. Export Frequency Sweep CSV (for Proteus Cross-Validation)
T = table(f(:), ...
    Z_mag_all(1,:)', Z_phase_all(1,:)', ...
    Z_mag_all(2,:)', Z_phase_all(2,:)', ...
    Z_mag_all(3,:)', Z_phase_all(3,:)', ...
    Z_mag_all(4,:)', Z_phase_all(4,:)', ...
    'VariableNames', {'Freq_Hz', ...
    'Mag_C019_Ohm', 'Phase_C019_deg', ...
    'Mag_C014_Ohm', 'Phase_C014_deg', ...
    'Mag_C010_Ohm', 'Phase_C010_deg', ...
    'Mag_C006_Ohm', 'Phase_C006_deg'});
writetable(T, fullfile(outDir, '..', 'matlab_wk4_reference.csv'));

%% 6. Plot Figure 1: |Z(w)| and Phase vs Frequency across Varying Compliance
fig1 = figure('Units', 'inches', 'Position', [1 1 7 5.5], 'Color', 'w');
subplot(2,1,1);
hold on; grid on; box on;
for k = 1:length(C_vals)
    semilogx(f, Z_mag_all(k,:), 'LineWidth', 1.8, 'Color', colors{k}, 'DisplayName', C_labels{k});
end
set(gca, 'XScale', 'log', 'FontName', 'Times New Roman', 'FontSize', 10);
ylabel('Input Impedance |Z_{in}(\omega)| (\Omega)');
title('Four-Element Windkessel Input Impedance Magnitude under Varying Compliance');
legend('Location', 'northwest', 'FontSize', 8);
xlim([0.1 100]);

subplot(2,1,2);
hold on; grid on; box on;
for k = 1:length(C_vals)
    semilogx(f, Z_phase_all(k,:), 'LineWidth', 1.8, 'Color', colors{k}, 'DisplayName', C_labels{k});
end
yline(0, 'k--', 'LineWidth', 0.8, 'HandleVisibility', 'off');
set(gca, 'XScale', 'log', 'FontName', 'Times New Roman', 'FontSize', 10);
xlabel('Frequency f (Hz)');
ylabel('Phase Angle \angle Z_{in}(\omega) (deg)');
title('Input Impedance Phase Response under Varying Compliance');
xlim([0.1 100]);

exportgraphics(fig1, fullfile(outDir, 'fig1_wk4_impedance_sweep.png'), 'Resolution', 300);

%% 7. Plot Figure 2: Reduced Series RLC Frequency Response & Compliance Sensitivity
fig2 = figure('Units', 'inches', 'Position', [1 1 7 4.2], 'Color', 'w');
hold on; grid on; box on;
for k = 1:length(C_vals)
    C = C_vals(k);
    Z_ser = Rp + 1j * w * L + 1 ./ (1j * w * C);
    semilogx(f, abs(Z_ser), 'LineWidth', 1.8, 'Color', colors{k}, 'DisplayName', C_labels{k});
end
set(gca, 'XScale', 'log', 'YScale', 'log', 'FontName', 'Times New Roman', 'FontSize', 10);
xlabel('Frequency f (Hz)');
ylabel('Series RLC Impedance |Z(\omega)| (\Omega)');
title('Reduced Series RLC Resonance Shift under Decreasing Compliance', 'FontSize', 10.5);
legend('Location', 'southwest', 'FontSize', 8);
xlim([0.5 50]);
exportgraphics(fig2, fullfile(outDir, 'fig2_series_rlc_resonance.png'), 'Resolution', 300);

%% 8. Plot Figure 3: Model Ablation (WK2 vs WK3 vs WK4 at Baseline C = 0.019 F)
fig3 = figure('Units', 'inches', 'Position', [1 1 7 5.2], 'Color', 'w');
subplot(2,1,1);
hold on; grid on; box on;
semilogx(f, abs(Z_wk4), 'LineWidth', 2.0, 'Color', '#0072BD', 'DisplayName', '4-Element WK4 (with L = 37 mH)');
semilogx(f, abs(Z_wk3_series), '--', 'LineWidth', 1.8, 'Color', '#D95319', 'DisplayName', '3-Element WK3 (L omitted)');
semilogx(f, abs(Z_wk2), ':', 'LineWidth', 1.8, 'Color', '#7E2F8E', 'DisplayName', '2-Element WK2 (Rp || C only)');
set(gca, 'XScale', 'log', 'FontName', 'Times New Roman', 'FontSize', 10);
ylabel('|Z_{in}(\omega)| (\Omega)');
title('Comparison of WK2, WK3, and WK4 Input Impedance (C = 0.019 F)');
legend('Location', 'northwest', 'FontSize', 8);
xlim([0.1 100]);

subplot(2,1,2);
hold on; grid on; box on;
semilogx(f, rad2deg(angle(Z_wk4)), 'LineWidth', 2.0, 'Color', '#0072BD', 'DisplayName', '4-Element WK4');
semilogx(f, rad2deg(angle(Z_wk3_series)), '--', 'LineWidth', 1.8, 'Color', '#D95319', 'DisplayName', '3-Element WK3');
semilogx(f, rad2deg(angle(Z_wk2)), ':', 'LineWidth', 1.8, 'Color', '#7E2F8E', 'DisplayName', '2-Element WK2');
yline(0, 'k--', 'LineWidth', 0.8, 'HandleVisibility', 'off');
set(gca, 'XScale', 'log', 'FontName', 'Times New Roman', 'FontSize', 10);
xlabel('Frequency f (Hz)');
ylabel('Phase (deg)');
xlim([0.1 100]);
exportgraphics(fig3, fullfile(outDir, 'fig3_wk2_wk3_wk4_comparison.png'), 'Resolution', 300);

%% 9. Plot Figure 4: Phasor Diagram at f = 2 Hz & f = 6 Hz (C = 0.019 vs 0.010 F)
fig4 = figure('Units', 'inches', 'Position', [1 1 6.8 4.4], 'Color', 'w');
hold on; grid on; box on; axis equal;
f_ph = [2.0, 6.0];
C_ph = [0.019, 0.010];
ph_styles = {'-', '--'};
ph_colors = {'#0072BD', '#A2142F'};
for i = 1:length(f_ph)
    w_p = 2 * pi * f_ph(i);
    for j = 1:length(C_ph)
        Z1p = (Rc * 1j * w_p * L) / (Rc + 1j * w_p * L);
        Z2p = Rp / (1 + 1j * w_p * Rp * C_ph(j));
        Zp  = Z1p + Z2p;
        rx = real(Zp);
        iy = imag(Zp);
        plot([0 rx], [0 iy], 'LineWidth', 1.8, 'LineStyle', ph_styles{j}, ...
            'Color', ph_colors{i}, ...
            'DisplayName', sprintf('f = %.0f Hz, C = %.3f F (|Z|=%.4f \\Omega, \\theta=%.2f^\\circ)', ...
            f_ph(i), C_ph(j), abs(Zp), rad2deg(angle(Zp))));
        quiver(0.88 * rx, 0.88 * iy, 0.12 * rx, 0.12 * iy, 0, ...
            'LineWidth', 1.8, 'LineStyle', '-', 'Color', ph_colors{i}, ...
            'MaxHeadSize', 1.8, 'HandleVisibility', 'off');
    end
end
set(gca, 'FontName', 'Times New Roman', 'FontSize', 10);
xlabel('Real(Z_{in}) — Resistive Component R_{eff} (\Omega)');
ylabel('Imag(Z_{in}) — Reactive Component X_{eff} (\Omega)');
title('Input Impedance Phasor Shift under Arterial Compliance Reduction');
legend('Location', 'northwest', 'FontSize', 8);
xlim([0 1.0]); ylim([0 0.55]);
exportgraphics(fig4, fullfile(outDir, 'fig4_impedance_phasor.png'), 'Resolution', 300);

fprintf('\nFigures and CSV saved successfully in: %s\n', outDir);
