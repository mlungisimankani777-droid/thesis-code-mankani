%% fig5_1_surface.m -- Figure 5.1, transverse singularity index over the (A,C) envelope
%
%   kappa_t(A) = 1 / |sin A|          (addendum, Lemma 1)
%
%   Writes fig5_1_surface.png at 200 dpi. Every number printed at the end is one
%   that appears in the text of Section 5.2.
%
%   Requirement: MATLAB R2016b or newer (for yticks). No toolboxes.
%
%   Caption to use in the thesis:
%   "Transverse singularity index kappa_t = 1/|sin A| over the (A,C) envelope of
%    the table-table AC machine. The surface is a ridge at A = 0 that runs
%    straight along C: the index depends on the A axis alone. Values above 40 are
%    clipped for display; the index is unbounded on the pole."

clear; clc; close all;

%% 1. Grid -- degrees, same sampling as the shipped figure
A = -20 : 0.2 : 20;        % A axis, 201 samples, 0.2 deg resolution
C = -180 : 1 : 180;        % C axis, 361 samples, 1 deg resolution
[AA, CC] = meshgrid(A, C);

%% 2. The index
S = abs(sind(AA));         % sind/cosd take degrees directly; do not use sin()
K = 1 ./ max(S, 1e-12);    % at A = 0 this is 1e12; guard before the division
K = min(K, 40);            % DISPLAY CLIP -- the surface is unbounded at A = 0

%% 3. Draw
figure('Color', 'w', 'Position', [100 100 920 580]);
surf(AA, CC, K, 'EdgeColor', 'none');
shading interp;            % smooth faces: the gradient is continuous in C
colormap(flipud(hot));     % low kappa pale, high kappa black (stands in for magma_r)
caxis([1 14]);             % colour saturates before the clip, so the ridge is black

cb = colorbar;
ylabel(cb, '\kappa_t   (clipped at 40)');

%% 4. Axes and camera
xlabel('A [deg]');
ylabel('C [deg]');
zlabel('\kappa_t');
zlim([0 42]);
yticks([-180 -90 0 90 180]);
view(-28, 17);             % MATLAB azimuth = matplotlib azimuth + 90
grid on; box on;
set(gca, 'FontSize', 10);

%% 5. Annotation
title(['\kappa_t = 1/|\sin A| over the (A,C) envelope:' ...
       ' a straight ridge at A = 0, invariant in C'], 'FontSize', 10);
text(0, 0, 30, 'unbounded at A = 0', 'Color', 'w', ...
     'HorizontalAlignment', 'center', 'FontSize', 8);

%% 6. Values quoted in Section 5.2
fprintf('grid            : A %d samples, C %d samples\n', numel(A), numel(C));
fprintf('kappa_t range   : %.3f (at |A| = 20 deg) to %.0f (clip)\n', ...
        min(K(:)), max(K(:)));
fprintf('\n  |A| [deg]   kappa_t\n');
fprintf('  ---------   -------\n');
for a = [0.115 0.5 1 2 3 5 10 15.752 20 30 90]
    fprintf('  %9.3f   %7.1f\n', a, 1/abs(sind(a)));
end

%% 7. Save
print('-dpng', '-r200', 'fig5_1_surface.png');

%% Optional A: show the part's own operating band on the surface
% yy = -180:180;
% hold on;
% plot3( 15.752*ones(size(yy)), yy, 1/abs(sind(15.752))*ones(size(yy)), 'c-', 'LineWidth', 1.5);
% plot3(-15.752*ones(size(yy)), yy, 1/abs(sind(15.752))*ones(size(yy)), 'c-', 'LineWidth', 1.5);
% legend('', 'A = \pm15.752^\circ (part envelope)', 'Location', 'northeast');

%% Optional B: the same surface without clipping, ordinate in log10(kappa_t)
% figure('Color','w');
% surf(AA, CC, log10(1 ./ max(S, 1e-4)), 'EdgeColor', 'none');
% shading interp; colormap(flipud(hot)); colorbar;
% xlabel('A [deg]'); ylabel('C [deg]'); zlabel('log_{10} \kappa_t');
% view(-28, 17); grid on; box on;
% title('log_{10} \kappa_t = -log_{10}|\sin A|: the ridge is an asymptote, not a ceiling');
