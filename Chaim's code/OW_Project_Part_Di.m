%% Ocean Wave Project Part D) i.
clear; clc; close all;

rho = 1025;
g = 9.81;


%% Import and fix the data
% A new column of data was added to include minutes in the year 2000 so we
% had to fix our set of data

data = readtable('44007_Combined_1982_2025.txt', "VariableNamingRule","preserve");

badRows = isnan(data.WVHT) | isnan(data.DPD) | (data.WVHT >= 99) | (data.DPD >= 99);
data(badRows, :) = [];

Hmo_all = data.WVHT;
Tp_all = data.DPD;

%% Find the sea state that is most likely to occur
% Separates the data into the bins to find the most frequent wave height 
% and peak frequency used to find the most commonly occurring sea state

hmoEdges = 0:0.25:10;
tpEdges = 2:1.0:22;
counts  = histcounts2(Hmo_all, Tp_all, hmoEdges, tpEdges);
[maxCount, linIdx] = max(counts(:));
[rIdx, cIdx] = ind2sub(size(counts), linIdx);

Hmo_rep   = 0.5 * (hmoEdges(rIdx) + hmoEdges(rIdx+1));
Tp_rep   = 0.5 * (tpEdges(cIdx) + tpEdges(cIdx+1));
prob_rep = maxCount / numel(Hmo_all);

fprintf('Modal Sea State: Hs = %.2f m, Tp = %.1f s (Probability = %.2f%%)\n', ...
    Hmo_rep, Tp_rep, prob_rep * 100);

%% Create the frequency range to be able to convert from the sigma 
% domain to the f domain
N_freq  = 500;
f_min   = 0.02;                     
f_max   = 0.60;                     
f       = linspace(f_min, f_max, N_freq)';
sigma   = 2 * pi * f;               
fp      = 1 / Tp_rep;               
sigma_p = 2 * pi / Tp_rep;

%% Define Bretschneider and Jonswap Spectra
S_BS_sigma = (5/16)* (Hmo_rep^2) * (sigma_p^4) .* (sigma.^-5) .* ...
    exp(-(5/4) * (sigma ./ sigma_p).^-4);

gamma   = 3.3;                     
A_gamma = 1 - 0.287 * log(gamma);
alpha = 0.09 * ones(size(sigma));
alpha(sigma <= sigma_p) = 0.07;
exponent  = exp(-0.5 * ((sigma - sigma_p) ./ (alpha * sigma_p)).^2);

S_J_sigma = A_gamma .* S_BS_sigma .* (gamma .^ exponent);

%% Convert to S(f) instead of S(sigmma)
S_BS_f = S_BS_sigma / (2*pi);
S_J_f  = S_J_sigma / (2*pi);


%% Plot the wave energy spectrum
figure('Color', 'w', 'Position', [120, 120, 750, 480]);

area(f, S_J_f, 'FaceColor', [0.82 0.90 0.98], 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
hold on;
plot(f, S_J_f, 'Color', [0.00 0.45 0.74], 'LineWidth', 2.2, ...
    'DisplayName', sprintf('JONSWAP S_J(f) (\\gamma = %.1f)', gamma));
plot(f, S_BS_f, '--', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.8, ...
    'DisplayName', 'Bretschneider S_{BS}(f)');
xline(fp, ':k', sprintf('f_p = %.3f Hz', fp), ...
    'LabelVerticalAlignment', 'top', 'LineWidth', 1.2, 'HandleVisibility', 'off');

grid on; box on;
xlabel('Frequency, f [Hz]', 'FontWeight', 'bold');
ylabel('Wave Energy Density, S(f) [m^2/Hz]', 'FontWeight', 'bold');
title(sprintf('Wave Energy Density Spectrum S(f) (H_s = %.2f m, T_p = %.1f s)', Hmo_rep, Tp_rep));
legend('Location', 'northeast');
xlim([0, 0.5]);

%% Print out important values to record in the report
fprintf('Valid Hourly Records:          %d\n', numel(Hmo_all));
fprintf('Peak Frequency fp:             %.4f Hz (sigma_p = %.4f rad/s)\n', fp, sigma_p);
fprintf('Normalization Constant A_gamma:%.4f\n', A_gamma);
fprintf('Peak Spectral Density S_J(fp): %.4f m^2/Hz\n', max(S_J_f));

%% Part D) ii

%% Buoy Geometry
h = 49.0;    
z_sensor = -1.0;    
D = 1.0;      
d_cylinder = 2.0;     

%% Time Series Plots

dsigma = sigma(2) - sigma(1);
t = (0:0.1:50)';
N_time = length(t);
phase  = 2 * pi * rand(N_freq, 1);
Hull_area = pi * (D / 2)^2;

k = zeros(N_freq, 1);

for n = 1:N_freq
    k_guess = (sigma(n)^2) / g;
    k(n) = fzero(@(k_val) g * k_val * tanh(k_val * h) ...
        - sigma(n)^2, k_guess);
end

eta = zeros(N_time, 1);
p_dynamic = zeros(N_time, 1);
F_excitation = zeros(N_time, 1);
        

for i = 1:N_time
    tn = t(i);
    eta_total = 0;
    p_total = 0;
    fexc_total = 0;

    for n = 1:N_freq
        An = sqrt(2*S_J_f(n)*dsigma);
        theta = -sigma(n)*tn + phase(n);

        %Free Surface
        eta_total = eta_total + An*cos(theta);

        %Pressure
        
        p_total = p_total + rho * g * An * cosh(k(n) * ...
            (h + z_sensor)) / cosh(k(n) * h) * cos(theta);

        %Force
        fexc_total = fexc_total + Hull_area * rho * g * An * cosh(k(n) * ...
            (h - d_cylinder)) / cosh(k(n) * h) * cos(theta);
    end

    eta(i) = eta_total;
    p_dynamic(i) = p_total;
    F_excitation(i) = fexc_total;
end

%% Part D) iii. Key Sea State Parameters Summary

% Incident wave power per unit crest length
sigma_p   = 2 * pi / Tp_rep;
k_guess_p = (sigma_p^2) / g;
k_p       = fzero(@(k_val) g * k_val * tanh(k_val * h) - sigma_p^2, k_guess_p);

Cg_p      = (sigma_p / k_p) * 0.5 * (1 + (2 * k_p * h) / sinh(2 * k_p * h));
J_power   = (1/16) * rho * g * (Hmo_rep^2) * Cg_p;            

% Expected extreme wave height in a 3-hour storm 
T_storm = 3 * 3600;                                    
Tz = 0.78 * Tp_rep;                                    
N_waves = T_storm / Tz;

gamma_EM  = 0.57721566;
H_max_3hr = Hmo_rep * (sqrt(0.5 * log(N_waves)) + gamma_EM / ...
    (2 * sqrt(2 * log(N_waves))));

%% Plot everything
% I used AI to help make the plots look nicer
figure('Color', 'w', 'Position', [100, 60, 820, 820]);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Free Surface elevation
nexttile;
plot(t, eta, 'LineWidth', 1.3);
grid on;
xlabel('Time, t [s]');
ylabel({'Free Surface', 'Elevation, \eta(t) [m]'});
title('Free Surface Elevation Time Series');

% Pressure
nexttile;
plot(t, p_dynamic / 1000, 'LineWidth', 1.3);
grid on;
xlabel('Time, t [s]');
ylabel({'Dynamic Pressure,', 'p_{dyn}(t) [kPa]'});
title('Expected Dynamic Pressure at Sensor (z = -1 m)');

% Force
nexttile;
plot(t, F_excitation / 1000, 'LineWidth', 1.3);
grid on;
xlabel('Time, t [s]');
ylabel({'Heave Excitation', 'Force, F_z(t) [kN]'});
title('WEC Vertical Excitation Force Time Series');

% Table
Parameter = { ...
    'Significant wave height (Hs)'; ...
    'Peak wave period (Tp)'; ...
    'Incident wave power per unit crest length (J)'; ...
    'Probability of occurrence'; ...
    'Expected extreme wave height in 3-hr storm (Hmax)'};

Value = [ ...
    Hmo_rep; ...
    Tp_rep; ...
    J_power / 1000; ...
    prob_rep * 100; ...
    H_max_3hr];

Units = {'m'; 's'; 'kW/m'; '%'; 'm'};

SummaryTable = table(Parameter, Value, Units);
disp('=== Part (d)(iii): Key Sea State Parameters ===');
disp(SummaryTable);


%% Animation
% This section is all code straight from AI but I changed a few parameters
% to speed it up and make it less blocky

gif_filename = 'WEC_Simulation.gif';
fig_anim = figure('Color', 'w', 'Position', [80, 80, 1120, 620]);

% Spatial grid for wave profile around the buoy (x = 0)
x_wave = linspace(-12, 12, 180);
An_vec = sqrt(2 * S_J_f * dsigma);

% Left panel (physical cross-section) and right panels (time series)
ax_phys = subplot(3, 2, [1, 3, 5]);
ax_eta  = subplot(3, 2, 2);
ax_p    = subplot(3, 2, 4);
ax_f    = subplot(3, 2, 6);

% Pre-plot background time series on right panels
plot(ax_eta, t, eta, 'Color', [0.75 0.85 0.95], 'LineWidth', 1.2); hold(ax_eta, 'on');
h_eta_line = plot(ax_eta, t(1), eta(1), 'Color', [0.00 0.45 0.74], 'LineWidth', 1.8);
h_eta_dot  = plot(ax_eta, t(1), eta(1), 'o', 'MarkerFaceColor', [0.85 0.33 0.10], 'MarkerEdgeColor', 'k');
grid(ax_eta, 'on'); ylabel(ax_eta, '\eta(t) [m]'); title(ax_eta, 'Free Surface Elevation');
xlim(ax_eta, [0 50]); ylim(ax_eta, [-0.15 0.15]);

plot(ax_p, t, p_dynamic/1000, 'Color', [0.75 0.85 0.95], 'LineWidth', 1.2); hold(ax_p, 'on');
h_p_line = plot(ax_p, t(1), p_dynamic(1)/1000, 'Color', [0.00 0.45 0.74], 'LineWidth', 1.8);
h_p_dot  = plot(ax_p, t(1), p_dynamic(1)/1000, 'o', 'MarkerFaceColor', [0.85 0.33 0.10], 'MarkerEdgeColor', 'k');
grid(ax_p, 'on'); ylabel(ax_p, 'p_{dyn}(t) [kPa]'); title(ax_p, 'Dynamic Pressure at Sensor (z = -1 m)');
xlim(ax_p, [0 50]); ylim(ax_p, [-1.2 1.2]);

plot(ax_f, t, F_excitation/1000, 'Color', [0.75 0.85 0.95], 'LineWidth', 1.2); hold(ax_f, 'on');
h_f_line = plot(ax_f, t(1), F_excitation(1)/1000, 'Color', [0.00 0.45 0.74], 'LineWidth', 1.8);
h_f_dot  = plot(ax_f, t(1), F_excitation(1)/1000, 'o', 'MarkerFaceColor', [0.85 0.33 0.10], 'MarkerEdgeColor', 'k');
grid(ax_f, 'on'); xlabel(ax_f, 'Time, t [s]'); ylabel(ax_f, 'F_z(t) [kN]'); title(ax_f, 'Heave Excitation Force (z = -2 m)');
xlim(ax_f, [0 50]); ylim(ax_f, [-0.8 0.8]);

% Semicircular WEC geometry (flat deck above SWL, curved hull submerged to -d_cylinder)
z_flat   = 0.45;                       % Flat top face sticking out of the water [m]
z_bot    = -d_cylinder;                % Lowest submerged point (-2.0 m)
R_vert   = z_flat - z_bot;             % Vertical semi-axis so bottom hits -d_cylinder
R_horiz  = 1.4;                        % Visual horizontal half-width for clear semicircle look
theta_sc = linspace(pi, 2*pi, 100);    % Lower semicircle arc from left to right
x_semi   = R_horiz * cos(theta_sc);
z_semi   = z_flat + R_vert * sin(theta_sc);

% Animate every 2nd time step
step_skip   = 7;
first_frame = true;

for i = 1:step_skip:N_time
    tn = t(i);
    
    % Compute spatial wave surface eta(x, tn)
    eta_x = zeros(size(x_wave));
    for n = 1:N_freq
        eta_x = eta_x + An_vec(n) * cos(k(n) * x_wave - sigma(n) * tn + phase(n));
    end
    
    cla(ax_phys);
    hold(ax_phys, 'on');
    
    % 1. Semi-transparent water body polygon
    fill(ax_phys, [x_wave, fliplr(x_wave)], [eta_x, -4.2*ones(size(x_wave))], ...
        [0.80 0.91 0.99], 'FaceAlpha', 0.65, 'EdgeColor', [0.00 0.45 0.74], 'LineWidth', 1.8);
    
    % 2. Still water line (z = 0)
    yline(ax_phys, 0, '--k', 'SWL (z = 0)', 'LabelHorizontalAlignment', 'left', 'FontSize', 8.5);
    
    % 3. Semicircular WEC Buoy (flat face on top at z = z_flat, curved hull below)
    fill(ax_phys, x_semi, z_semi, [0.95 0.74 0.20], 'EdgeColor', 'k', 'LineWidth', 1.6);
    plot(ax_phys, [-R_horiz, R_horiz], [z_flat, z_flat], 'k', 'LineWidth', 2.0);
    
    % Buoy label and draft callout
    text(ax_phys, 0, z_flat + 0.25, sprintf('WEC Buoy (D = %.1f m)', D), ...
        'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9);
    text(ax_phys, R_horiz + 0.35, -0.9, sprintf('Draft d = %.1f m', d_cylinder), ...
        'HorizontalAlignment', 'left', 'FontSize', 8.5, 'Color', [0.25 0.25 0.25]);
    
    % 4. Pressure Sensor at z = z_sensor = -1.0 m (halfway down the 2 m draft)
    plot(ax_phys, 0, z_sensor, 'rs', 'MarkerSize', 9, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k');
    plot(ax_phys, [-1.55, 0], [z_sensor, z_sensor], ':r', 'LineWidth', 1.1);
    text(ax_phys, -1.65, z_sensor, sprintf('Sensor (z = %.1f m)\np_{dyn} = %+.2f kPa', ...
        z_sensor, p_dynamic(i)/1000), 'HorizontalAlignment', 'right', 'FontSize', 8.5, 'Color', [0.75 0.1 0.1]);
    
    % 5. Vertical Excitation Force Arrow F_z(t) acting on the bottom (z = -2.0 m)
    arrow_scale = 1.6;
    fz_kN = F_excitation(i) / 1000;
    quiver(ax_phys, 0, z_bot - 0.12, 0, fz_kN * arrow_scale, 0, ...
        'Color', [0.85 0.15 0.15], 'LineWidth', 2.5, 'MaxHeadSize', 0.8);
    text(ax_phys, 0.75, z_bot - 0.45, sprintf('F_z = %+.2f kN', fz_kN), ...
        'Color', [0.85 0.15 0.15], 'FontWeight', 'bold', 'FontSize', 9.5);
    
    grid(ax_phys, 'on'); box(ax_phys, 'on');
    xlim(ax_phys, [-8, 8]);
    ylim(ax_phys, [-3.8, 1.4]);
    xlabel(ax_phys, 'Horizontal Position, x [m]');
    ylabel(ax_phys, 'Vertical Elevation, z [m]');
    title(ax_phys, sprintf('NDBC 44007 Sea State Simulation (t = %.1f s)', tn));
    
    % Update right-hand time-series cursors
    set(h_eta_line, 'XData', t(1:i), 'YData', eta(1:i));
    set(h_eta_dot,  'XData', t(i),   'YData', eta(i));
    
    set(h_p_line, 'XData', t(1:i), 'YData', p_dynamic(1:i)/1000);
    set(h_p_dot,  'XData', t(i),   'YData', p_dynamic(i)/1000);
    
    set(h_f_line, 'XData', t(1:i), 'YData', F_excitation(1:i)/1000);
    set(h_f_dot,  'XData', t(i),   'YData', F_excitation(i)/1000);
    
    drawnow;
    
    % Capture frame and write to GIF
    frame = getframe(fig_anim);
    [im, cm] = rgb2ind(frame2im(frame), 256);
    if first_frame
        imwrite(im, cm, gif_filename, 'gif', 'LoopCount', inf, 'DelayTime', 0.01);
        first_frame = false;
    else
        imwrite(im, cm, gif_filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.01);
    end
end
disp(['Saved presentation animation to: ', gif_filename]);