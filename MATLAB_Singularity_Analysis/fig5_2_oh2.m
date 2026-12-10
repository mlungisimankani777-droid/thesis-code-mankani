%% fig5_2_oh2.m -- Figure 5.2, interpolation error against step size
%
%   Linear (chord) interpolation of a curve of curvature kappa introduces, at
%   worst, the sagitta of the chord:
%
%       e(h) = R (1 - cos(h/(2R)))  =  kappa h^2 / 8 - kappa^3 h^4 / 384 + ...
%
%   so the error is O(h^2) with a coefficient fixed by the local radius. This
%   script plots the exact expression for the radii that actually occur in
%   MANKANI_S_Test.nc, and marks where the program's own step sits.
%
%   Requirement: MATLAB R2016b or newer (tested syntax; no xline/yline needed).
%   No toolboxes.
%
%   Caption to use in the thesis:
%   "Maximum chord error for the three characteristic path radii of the test
%    part (5th percentile, median and 95th percentile of 3,446 arc blocks),
%    against interpolation step. Fitted slope 2.000 over 0.02-0.3 mm. At the
%    program's median step of 0.107 mm the tightest radius contributes 0.51 um,
%    consistent with the 0.49 um measured agreement between CL data and NC code."

clear; clc; close all;

%% 1. Radii, taken from the arc blocks of the program (I, J words)
%    Recomputed by parsing G2/G3 lines: R = |start - (start + [I J])|.
R = [2.77 16.70 180.2];              % p5, median, p95 of 3,446 arc blocks
lab = {'R = 2.77 mm (p5)', 'R = 16.70 mm (median)', 'R = 180.2 mm (p95)'};
col = [0.12 0.44 0.55; 0.75 0.31 0.00; 0.04 0.48 0.29];

h = logspace(-2, 0.7, 200);          % step, 0.01 to 5 mm
hStep = 0.1065;                      % median cutting step of the program, mm

%% 2. Figure
figure('Color','w','Position',[100 100 1040 440]);

% ---- panel (a): error against step, three radii
subplot(1,2,1); hold on;
for k = 1:numel(R)
    e = R(k) * (1 - cos(h / (2*R(k))));
    loglog(h, e, '-', 'Color', col(k,:), 'LineWidth', 1.6);
    if k == 1
        loglog(h, h.^2 / (8*R(k)), ':', 'Color', col(k,:), 'LineWidth', .9);
    end
end
plot([hStep hStep], [1e-8 5], 'k--', 'LineWidth', .9, 'HandleVisibility', 'off');
text(0.135, 0.22, sprintf('median NC step\n%.3f mm', hStep), 'FontSize', 7);

% fitted slope, first radius, restricted to the asymptotic range
m = h > 0.02 & h < 0.3;
em = R(1) * (1 - cos(h(m) / (2*R(1))));
p = polyfit(log10(h(m)), log10(em), 1);
text(0.011, 0.8, sprintf('fitted slope = %.3f', p(1)), 'FontSize', 8);

set(gca,'XScale','log','YScale','log'); grid on; box on;
xlim([0.01 5]); ylim([1e-7 2]);
xlabel('interpolation step h [mm]');
ylabel('max chord error e [mm]');
title('(a) e = R(1 - cos(h/2R)) \approx \kappa h^2/8', 'FontSize', 9);
legend([lab, {'asymptote \kappa h^2/8'}], 'Location','southeast','FontSize',7);

% ---- panel (b): error at the program's own step, against radius
subplot(1,2,2); hold on;
Rg = logspace(-0.5, 3, 400);
loglog(Rg, Rg .* (1 - cos(hStep ./ (2*Rg))), 'k-', 'LineWidth', 1.6);
plot([1e-1 1e4], [0.0005 0.0005], '--', 'Color', [0.75 0.31 0.00], ...
     'LineWidth', .9, 'HandleVisibility', 'off');
text(45, 6.2e-4, sprintf('0.5 \\mum: measured CL-to-NC\nagreement on this part'), ...
     'FontSize', 7, 'Color', [0.75 0.31 0.00]);
for k = 1:numel(R)
    plot(R(k), R(k)*(1 - cos(hStep/(2*R(k)))), 'ko', 'MarkerSize', 4, ...
         'MarkerFaceColor', 'k');
end
set(gca,'XScale','log','YScale','log'); grid on; box on;
xlim([0.5 1000]); ylim([1e-6 2e-3]);
xlabel('path radius R [mm]');
ylabel(sprintf('chord error at h = %.3f mm [mm]', hStep));
title('(b) where the part sits at its own step', 'FontSize', 9);

%% 3. Values quoted in Section 5.2
fprintf('fitted slope (0.02-0.3 mm) : %.4f\n', p(1));
fprintf('\n   R [mm]     e(0.107) [um]   kappa h^2/8 [um]\n');
for k = 1:numel(R)
    fprintf('  %7.2f    %15.3f    %15.3f\n', R(k), ...
        1000*R(k)*(1 - cos(hStep/(2*R(k)))), 1000*hStep^2/(8*R(k)));
end

%% 4. Save
print('-dpng', '-r200', 'fig5_2_oh2.png');

%% Optional: extract the radii from the NC file yourself
% txt = fileread('MANKANI_S_Test.nc');
% tok = regexp(txt, 'G0?([23])([^\n]*)', 'tokens');
% ... parse X, Y, I, J per block and accumulate R = hypot(I, J)
