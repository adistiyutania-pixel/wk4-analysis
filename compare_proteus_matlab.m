%% compare_proteus_matlab.m
% Cross-verification of the Proteus AC sweep against the analytical WK4 model.
% Reads the exported Proteus graph data (CSV text, columns: FREQ, Zin, Zin_phase)
% and compares |Zin| with the closed-form WK4 impedance at the SAME frequencies.
%
% Expected files (put them in the folder "proteus_data" next to this script):
%   proteus_C019.dat  proteus_C014.dat  proteus_C010.dat  proteus_C006.dat
%
% Only the magnitude is compared: the exported Zin_phase column is all zeros
% (phase trace was not measured in Proteus), so phase is NOT verified here.

clear; clc;

Rc = 0.67; Rp = 0.29; L = 0.037;           % normalized parameters (Hafid & Abdullah, 2023)
C_vals = [0.019 0.014 0.010 0.006];
files  = {'proteus_C019.dat','proteus_C014.dat','proteus_C010.dat','proteus_C006.dat'};
dataDir = fullfile(fileparts(mfilename('fullpath')), 'proteus_data');
fRef = 6.0256;                              % nearest sweep sample to 6 Hz (for Table IV)

fprintf('%-8s %-6s %-14s %-14s %-12s %-12s %-12s\n', ...
        'C (F)','N','Z_MATLAB@6.03','Z_Proteus@6.03','RMSE (ohm)','NRMSE (%)','max|err|');

for k = 1:numel(C_vals)
    C = C_vals(k);
    T = readmatrix(fullfile(dataDir, files{k}), 'NumHeaderLines', 1, 'Delimiter', ',');
    f = T(:,1);  zSim = T(:,2);
    w = 2*pi*f;
    Z = 1i*w*L*Rc ./ (Rc + 1i*w*L) + Rp ./ (1 + 1i*w*Rp*C);   % Eq. (1)
    zMath = abs(Z);

    err   = zSim - zMath;
    rmse  = sqrt(mean(err.^2));
    nrmse = rmse / (max(zMath) - min(zMath)) * 100;

    [~, i6] = min(abs(f - fRef));
    fprintf('%-8.3f %-6d %-14.4f %-14.4f %-12.3e %-12.5f %-12.3e\n', ...
            C, numel(f), zMath(i6), zSim(i6), rmse, nrmse, max(abs(err)));
end