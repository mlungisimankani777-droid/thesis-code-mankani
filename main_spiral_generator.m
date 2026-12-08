%% ===============================
%   Author: Mlungisi Mankani
%   Date: 10 Nov 2025
% =================================

%% Fanuc Spiral G-code Generator with Kinematics
% This code generates Fanuc G-code for spiral milling operations
% Supports both Q (radius increment) and L (revolutions) parameters

clear; clc; close all;

%% Define Machine Parameters (Inverse Kinematics Setup)
% Workpiece coordinate systems
G54_origin = [0, 0, 0];  % G54 origin in machine coordinates
G55_origin = [100, 0, 0]; % G55 origin in machine coordinates (example offset)

% Tool parameters
tool_number = 42;
tool_length_offset = 1;  % H1
spindle_speed = 1000;    % S1000

% Spiral 1: Using Q parameter (radius increment per revolution)
spiral1 = struct(...
    'start_pos', [40, 0, 2], ...     % X40 Y0 Z2
    'end_pos', [0, 0, 2], ...        % X0 Y0 Z2
    'center_offset', [-40, 0], ...    % I-40 J0
    'cut_depth', -2, ...             % Z-2
    'feed_rate', 100, ...            % F100
    'radius_increment', -5, ...      % Q5 (negative for decreasing radius)
    'coordinate_system', 'G54', ...
    'spindle_speed', spindle_speed ...  % Added this field
);

% Spiral 2: Using L parameter (number of revolutions)
spiral2 = struct(...
    'start_pos', [40, 0, 2], ...     % X40 Y0 Z2
    'end_pos', [0, 0, 2], ...        % X0 Y0 Z2
    'center_offset', [-40, 0], ...    % I-40 J0
    'cut_depth', -2, ...             % Z-2
    'feed_rate', 100, ...            % F100
    'revolutions', 5, ...            % L5
    'coordinate_system', 'G55', ...
    'spindle_speed', spindle_speed ...  % Added this field
);

%% Forward Kinematics: Calculate spiral path points
% Spiral 1 with Q parameter
fprintf('=== FORWARD KINEMATICS ANALYSIS ===\n');
fprintf('Spiral 1 (Q parameter):\n');
[spiral1_points, spiral1_revolutions] = calculateSpiralWithQ(...
    spiral1.start_pos(1:2), spiral1.end_pos(1:2), ...
    spiral1.center_offset, spiral1.radius_increment);

fprintf('  Start radius: %.2f\n', norm(spiral1.start_pos(1:2) - (spiral1.start_pos(1:2) + spiral1.center_offset)));
fprintf('  End radius: %.2f\n', norm(spiral1.end_pos(1:2) - (spiral1.start_pos(1:2) + spiral1.center_offset)));
fprintf('  Q value: %.2f (radius change per revolution)\n', spiral1.radius_increment);
fprintf('  Calculated revolutions: %.2f\n\n', spiral1_revolutions);

% Spiral 2 with L parameter
fprintf('Spiral 2 (L parameter):\n');
[spiral2_points, spiral2_radius_inc] = calculateSpiralWithL(...
    spiral2.start_pos(1:2), spiral2.end_pos(1:2), ...
    spiral2.center_offset, spiral2.revolutions);

fprintf('  Start radius: %.2f\n', norm(spiral2.start_pos(1:2) - (spiral2.start_pos(1:2) + spiral2.center_offset)));
fprintf('  End radius: %.2f\n', norm(spiral2.end_pos(1:2) - (spiral2.start_pos(1:2) + spiral2.center_offset)));
fprintf('  L value: %d revolutions\n', spiral2.revolutions);
fprintf('  Calculated radius change per revolution: %.2f\n\n', spiral2_radius_inc);

%% Generate G-code
fprintf('=== GENERATING G-CODE ===\n\n');

gcode = generateGCode(tool_number, spiral1, spiral2);

% Display the G-code
disp(gcode);

%% Visualize the tool path
figure('Position', [100, 100, 1200, 500]);

% Subplot 1: Top view (XY plane)
subplot(1, 2, 1);
hold on; grid on; axis equal;
plot(spiral1_points(:,1), spiral1_points(:,2), 'b-', 'LineWidth', 1.5, 'DisplayName', 'Spiral 1 (G54, Q5)');
plot(spiral2_points(:,1), spiral2_points(:,2), 'r-', 'LineWidth', 1.5, 'DisplayName', 'Spiral 2 (G55, L5)');
scatter(0, 0, 100, 'k', 'filled', 'DisplayName', 'Center');
scatter(spiral1.start_pos(1), spiral1.start_pos(2), 80, 'b', '^', 'filled', 'DisplayName', 'Start Spiral 1');
scatter(spiral2.start_pos(1), spiral2.start_pos(2), 80, 'r', '^', 'filled', 'DisplayName', 'Start Spiral 2');
xlabel('X position (mm)'); ylabel('Y position (mm)');
title('Top View: Spiral Tool Paths');
legend('Location', 'best');

% Subplot 2: 3D view with Z-axis
subplot(1, 2, 2);
hold on; grid on;
z1 = linspace(spiral1.start_pos(3), spiral1.cut_depth, length(spiral1_points))';
z2 = linspace(spiral2.start_pos(3), spiral2.cut_depth, length(spiral2_points))';
plot3(spiral1_points(:,1), spiral1_points(:,2), z1, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Spiral 1');
plot3(spiral2_points(:,1), spiral2_points(:,2), z2, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Spiral 2');
scatter3(0, 0, spiral1.cut_depth, 100, 'k', 'filled', 'DisplayName', 'Center');
xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');
title('3D View: Spiral Tool Paths');
view(45, 30);
legend('Location', 'best');

%% Functions
function [points, calculated_revolutions] = calculateSpiralWithQ(start_xy, end_xy, center_offset, Q)
    % Calculate spiral points using Q parameter (radius increment)
    center = start_xy + center_offset;
    
    start_radius = norm(start_xy - center);
    end_radius = norm(end_xy - center);
    
    % Number of revolutions based on Q
    calculated_revolutions = (end_radius - start_radius) / Q;
    
    % Generate points along the spiral
    theta = linspace(0, 2*pi*abs(calculated_revolutions), 1000);
    if calculated_revolutions < 0
        theta = -theta; % Reverse direction if radius decreases
    end
    
    radius = start_radius + Q/(2*pi) * theta;
    
    % Start angle (from start point to center)
    start_angle = atan2(start_xy(2) - center(2), start_xy(1) - center(1));
    
    % Generate points
    points = zeros(length(theta), 2);
    for i = 1:length(theta)
        points(i,1) = center(1) + radius(i) * cos(start_angle + theta(i));
        points(i,2) = center(2) + radius(i) * sin(start_angle + theta(i));
    end
end

function [points, radius_increment] = calculateSpiralWithL(start_xy, end_xy, center_offset, L)
    % Calculate spiral points using L parameter (number of revolutions)
    center = start_xy + center_offset;
    
    start_radius = norm(start_xy - center);
    end_radius = norm(end_xy - center);
    
    % Radius increment per revolution
    radius_increment = (end_radius - start_radius) / L;
    
    % Generate points along the spiral
    theta = linspace(0, 2*pi*L, 1000);
    
    radius = start_radius + radius_increment/(2*pi) * theta;
    
    % Start angle
    start_angle = atan2(start_xy(2) - center(2), start_xy(1) - center(1));
    
    % Generate points
    points = zeros(length(theta), 2);
    for i = 1:length(theta)
        points(i,1) = center(1) + radius(i) * cos(start_angle + theta(i));
        points(i,2) = center(2) + radius(i) * sin(start_angle + theta(i));
    end
end

function gcode = generateGCode(tool_number, spiral1, spiral2)
    % Generate the exact G-code as specified
    gcode = sprintf('%%\n');
    gcode = [gcode sprintf('O1\n')];
    gcode = [gcode sprintf('( fanuc_spirals.vcproject )\n')];
    gcode = [gcode sprintf('( Fanuc30im.ctl )\n')];
    gcode = [gcode sprintf('( Uses ,L number of revolutions )\n')];
    gcode = [gcode sprintf('( Uses ,Q radius increment or decrement per revolution )\n')];
    gcode = [gcode sprintf(' \n')];
    gcode = [gcode sprintf('T%d M6\n', tool_number)];
    gcode = [gcode sprintf('G0 G54 G90 X%.1f Y%.1f S%d M3\n', ...
        spiral1.start_pos(1), spiral1.start_pos(2), spiral1.spindle_speed)];
    gcode = [gcode sprintf('G43 Z%.1f H1\n', spiral1.start_pos(3))];
    gcode = [gcode sprintf('G1 Z%.1f F%.1f\n', spiral1.cut_depth, spiral1.feed_rate)];
    gcode = [gcode sprintf('G2 X%.1f Y%.1f I%.1f J%.1f Q%.1f\n', ...
        spiral1.end_pos(1), spiral1.end_pos(2), ...
        spiral1.center_offset(1), spiral1.center_offset(2), ...
        spiral1.radius_increment)];
    gcode = [gcode sprintf('G0 Z%.1f\n', abs(spiral1.start_pos(3)))];
    gcode = [gcode sprintf(' \n')];
    gcode = [gcode sprintf('G0 G55 X%.1f Y%.1f\n', ...
        spiral2.start_pos(1), spiral2.start_pos(2))];
    gcode = [gcode sprintf('G1 Z%.1f F%.1f\n', spiral2.cut_depth, spiral2.feed_rate)];
    gcode = [gcode sprintf('G2 X%.1f Y%.1f I%.1f J%.1f L%d\n', ...
        spiral2.end_pos(1), spiral2.end_pos(2), ...
        spiral2.center_offset(1), spiral2.center_offset(2), ...
        spiral2.revolutions)];
    gcode = [gcode sprintf('G0 Z%.1f\n', abs(spiral2.start_pos(3)))];
    gcode = [gcode sprintf('M5\n')];
    gcode = [gcode sprintf('M30\n')];
    gcode = [gcode sprintf('%%')];
end