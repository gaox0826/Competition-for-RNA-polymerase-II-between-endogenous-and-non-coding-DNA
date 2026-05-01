%% RNA Polymerase II Binding Model
% This script analyzes RNAP II occupancy over yeast and YAC DNA, estimates
% relative binding affinity, fits supporting genome-copy/volume/nuclear-size
% models, and fits a compact occupancy model against the measured data.

clc; clear; close all;
load("color_rgb.mat", "color_rb");

%% Shared Inputs
G_yeast = 12.3;  % Total yeast genome size used by the model.
G_yac = 0.85;    % YAC size used by the model.
n_list = [1, 7, 15];
color_yac = [0.788, 0.737, 0.612];  % #C9BC9C

RNP_occu_cell = [0.999713715, 1.000286285;
                 1.132492398, 1.129379581;
                 1.270216458, 1.373685283]';

RNP_occu_yeast = [0.936118875, 0.944393447;
                  0.799292868, 0.814020633;
                  0.686513939, 0.718419441]';

RNP_occu_yac = RNP_occu_cell - RNP_occu_yeast;

%% RNAP Density
% Normalize RNAP occupancy by the effective DNA amount in yeast, YAC, and
% combined DNA compartments.
n = n_list;
RNAP_density_yeast = RNP_occu_yeast ./ G_yeast;
RNAP_density_yac = RNP_occu_yac ./ (G_yac .* n);
RNAP_density_total = RNP_occu_cell ./ (G_yeast + G_yac .* n);

[mean_yeast, err_low_yeast, err_high_yeast] = mean_range_error(RNAP_density_yeast);
[mean_yac, err_low_yac, err_high_yac] = mean_range_error(RNAP_density_yac);
[mean_total, err_low_total, err_high_total] = mean_range_error(RNAP_density_total);

% Normalize all density curves to the first total-density condition.
norm_factor = mean_total(1);
mean_yeast = mean_yeast / norm_factor;
mean_yac = mean_yac / norm_factor;
mean_total = mean_total / norm_factor;
err_low_yeast = err_low_yeast / norm_factor;
err_high_yeast = err_high_yeast / norm_factor;
err_low_yac = err_low_yac / norm_factor;
err_high_yac = err_high_yac / norm_factor;
err_low_total = err_low_total / norm_factor;
err_high_total = err_high_total / norm_factor;

figure; hold on;
errorbar(n, mean_yeast, err_low_yeast, err_high_yeast, '-o', ...
    'MarkerFaceColor', color_rb(2, :), 'MarkerEdgeColor', color_rb(2, :), ...
    'Color', color_rb(2, :), 'CapSize', 0, 'LineWidth', 1.5);
errorbar(n, mean_yac, err_low_yac, err_high_yac, '-o', ...
    'MarkerFaceColor', color_yac, 'MarkerEdgeColor', color_yac, ...
    'Color', color_yac, 'CapSize', 0, 'LineWidth', 1.5);
errorbar(n, mean_total, err_low_total, err_high_total, '-o', ...
    'MarkerFaceColor', color_rb(1, :), 'MarkerEdgeColor', color_rb(1, :), ...
    'Color', color_rb(1, :), 'CapSize', 0, 'LineWidth', 1.5);
xlabel('YAC copy number');
ylabel('RNAP density fold change');
axis([0 16 0 1.1]);
box on;
adjust_fig_nogrid;
legend({'Yeast DNA', 'YAC DNA', 'Total DNA'}, 'Location', 'best');

%% Fit Relative YAC/Yeast Binding Affinity
% Estimate Kd_yac / Kd_yeast from occupancy partitioning and propagate SEM
% from the cell and yeast occupancy measurements.
nrep = size(RNP_occu_cell, 1);
se_cell = std(RNP_occu_cell) / sqrt(nrep);
se_yeast = std(RNP_occu_yeast) / sqrt(nrep);

mean_cell = mean(RNP_occu_cell);
mean_yeast = mean(RNP_occu_yeast);
alpha = G_yac .* n_list / G_yeast;
Kdy_Kd = alpha .* mean_yeast ./ (mean_cell - mean_yeast);

dz_dy = alpha .* mean_cell ./ (mean_cell - mean_yeast).^2;
dz_dc = alpha .* mean_yeast ./ (mean_cell - mean_yeast).^2;
sem_Kdy_Kd = sqrt((dz_dy .* se_yeast).^2 + (dz_dc .* se_cell).^2);

figure; hold on;
errorbar(n_list, Kdy_Kd, sem_Kdy_Kd, ...
    'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k', ...
    'Color', 'k', 'CapSize', 0, 'LineWidth', 1.5);

[xData, yData] = prepareCurveData(n_list, Kdy_Kd);
ft = fittype('a*x+b', 'independent', 'x', 'dependent', 'y');
opts = fitoptions('Method', 'NonlinearLeastSquares', ...
    'StartPoint', [0.3112 0.1622], 'Display', 'Off');
[fitresult, ~] = fit(xData, yData, ft, opts);

h = plot(fitresult, xData, yData, 'predfunc', 0.9);
x_fill = [get(h(3), 'XData'), fliplr(get(h(4), 'XData'))];
y_fill = [get(h(3), 'YData'), fliplr(get(h(4), 'YData'))];
fillHandle = fill(x_fill, y_fill, color_rb(4, :), ...
    'EdgeColor', 'none', 'FaceAlpha', 0.3);
uistack(fillHandle, 'bottom');
set([h(3), h(4)], 'Visible', 'off');
h(1).Marker = 'none';
h(2).LineWidth = 2.5;
h(2).Color = color_rb(4, :);
xlabel('YAC copy');
ylabel('\it{K_d^{yac} / K_d^{yeast}}');
axis([0 15 0 2.5]);
adjust_fig_nogrid;
legend off;
set(gcf, 'Position', [100 100 380 330]);

%% Fit Genome Copy Number
% Linear model: genome copy number = a + b * YAC copy.
n_gc = [1; 4; 7; 10; 13; 15];
gc_data = [1.67, 1.64;
           1.67, 1.67;
           1.67, 1.67;
           1.67, 1.67;
           1.66, 1.66;
           1.66, 1.66];

gc_avg = mean(gc_data, 2);
mdl_gc = fitlm(n_gc, gc_avg);
para_gc = mdl_gc.Coefficients.Estimate(:)';

n_fit = linspace(0, 16, 200)';
[yhat_gc, yCI_gc] = predict(mdl_gc, n_fit, 'Alpha', 0.10);

figure('Color', 'w'); hold on;
plot(n_gc, gc_avg, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
fill([n_fit; flipud(n_fit)], [yCI_gc(:, 1); flipud(yCI_gc(:, 2))], color_rb(4, :), ...
    'EdgeColor', 'none', 'FaceAlpha', 0.25);
plot(n_fit, yhat_gc, '-', 'Color', color_rb(4, :), 'LineWidth', 2);
xlabel('YAC copy');
ylabel('genome copy number');
adjust_fig_nogrid;
set(gcf, 'Position', [100 100 380 330]);
axis([0 15 1 2]);

%% Fit Cell Volume
% Nonlinear saturating model: V(n) = A + B * n / (n + K).
n_volume = (0:15)';
volume_data = [58.59, 57.10, nan;
               63.02, 64.11, 63.72;
               64.10, 66.78, 66.87;
               69.96, 71.99, 69.92;
               75.31, 73.67, 75.92;
               80.37, 79.25, 79.78;
               82.32, 81.67, 82.04;
               83.68, 83.99, 82.41;
               86.96, 85.53, 87.19;
               88.66, 89.79, 88.73;
               93.20, 93.23, 95.12;
               93.23, 95.03, 98.54;
               98.59, 100.80, 101.00;
               97.01, 99.38, 97.84;
               102.30, 100.10, 99.19;
               92.81, 96.88, 92.43];

V_mean = mean(volume_data, 2, 'omitnan');
rep_cnt = sum(~isnan(volume_data), 2);
V_sem = std(volume_data, 0, 2, 'omitnan') ./ sqrt(rep_cnt);

[N_grid, ~] = ndgrid(n_volume, 1:size(volume_data, 2));
N_all = N_grid(:);
V_all = volume_data(:);
mask = ~isnan(V_all);
x_all = N_all(mask);
y_all = V_all(mask);

modelFun = @(b, x) b(1) + b(2) .* (x ./ (x + b(3)));
A0 = mean(volume_data(1, :), 'omitnan');
B0 = max(y_all) - A0;
K0 = 5;
mdl_vol = fitnlm(x_all, y_all, modelFun, [A0, B0, K0]);
para_volume = mdl_vol.Coefficients.Estimate(:)';

xq = (0:16)';
[yhat_v, yCI] = predict(mdl_vol, xq, 'Alpha', 0.10, 'Prediction', 'curve');

figure('Color', 'w'); hold on;
errorbar(n_volume, V_mean, V_sem, 'o', ...
    'Color', [0.25 0.25 0.25], 'MarkerFaceColor', [0.25 0.25 0.25], ...
    'MarkerSize', 6, 'LineWidth', 1.5, 'CapSize', 0, 'DisplayName', 'Mean +/- SEM');
fill([xq; flipud(xq)], [yCI(:, 1); flipud(yCI(:, 2))], [0.20 0.50 1.00], ...
    'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(xq, yhat_v, '-', 'Color', [0.20 0.50 1.00], 'LineWidth', 2, ...
    'DisplayName', 'fitnlm');

A = para_volume(1);
B = para_volume(2);
K = para_volume(3);
eqn_str = sprintf('V(n) = %.2f + %.2f*n/(n + %.2f)', A, B, K);
text(1, max(V_mean) + 5, eqn_str, 'FontSize', 10, 'Color', 'k');
xlabel('YAC copy');
ylabel('Volume (fL)');
legend('Location', 'northwest');
adjust_fig_nogrid;

%% Fit Nuclear Volume Fraction
n_nuclear = [1; 7; 15];
f_nuclear = [0.087; 0.077; 0.076];
f_sem = [0.002; 0.003; 0.002];

figure; hold on;
xpos = 1:numel(f_nuclear);
b = bar(xpos, f_nuclear, 'FaceColor', 'flat', 'EdgeColor', 'k');
b.CData = color_rb(1:3, :);
errorbar(xpos, f_nuclear, f_sem, 'k', ...
    'LineStyle', 'none', 'LineWidth', 1.5, 'CapSize', 6);
set(gca, 'XTick', xpos, 'XTickLabel', n_nuclear);
adjust_fig_nogrid;
xlabel('YAC copy');
ylabel('Nuclear volume fraction');
axis([0.2 3.8 0 0.1]);
hold off;
set(gcf, 'Position', [100 100 300 330]);

figure; hold on;
errorbar(n_nuclear, f_nuclear, f_sem, 'o', ...
    'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k', ...
    'MarkerSize', 5, 'LineWidth', 2, 'CapSize', 0);

n_fit = linspace(min(n_nuclear), max(n_nuclear), 100)';
mdl_nc = fitnlm(n_nuclear, f_nuclear, @(b, x) b(1) + b(2) * x, [0.05, -0.001], ...
    'Options', statset('Display', 'off'));
para_nc = mdl_nc.Coefficients.Estimate;
[ypred, yCI] = predict(mdl_nc, n_fit, 'Alpha', 0.1);

patch([n_fit; flipud(n_fit)], [yCI(:, 1); flipud(yCI(:, 2))], ...
    'r', 'FaceAlpha', 0.15, 'EdgeColor', 'none');
plot(n_fit, ypred, 'r-', 'LineWidth', 2);
xlabel('YAC copy');
ylabel('Nuclear volume fraction');
grid on;
adjust_fig_nogrid;
axis([0 15 0 0.15]);
set(gcf, 'Position', [100 100 380 330]);

%% Nuclear DNA Concentration
% Combine genome copy number, DNA amount, cell volume, and nuclear fraction
% to estimate DNA concentration inside the nucleus.
gc_data_nuclear = [1.67, 1.64;
                   1.67, 1.66;
                   1.66, 1.65];

yeast_DNA_amount = G_yeast * gc_data_nuclear;
yac_DNA_amount = n_nuclear .* G_yac .* gc_data_nuclear;

volume_data_nuclear = [63.02, 64.11, 63.72;
                       83.68, 83.99, 82.41;
                       92.81, 96.88, 92.43];

yeast_DNA_mean = mean(yeast_DNA_amount, 2);
yeast_DNA_sem = std(yeast_DNA_amount, 0, 2) ./ sqrt(size(yeast_DNA_amount, 2));
yac_DNA_mean = mean(yac_DNA_amount, 2);
yac_DNA_sem = std(yac_DNA_amount, 0, 2) ./ sqrt(size(yac_DNA_amount, 2));
vol_mean = mean(volume_data_nuclear, 2);
vol_sem = std(volume_data_nuclear, 0, 2) ./ sqrt(size(volume_data_nuclear, 2));

yeast_conc_mean = yeast_DNA_mean ./ (vol_mean .* f_nuclear);
yac_conc_mean = yac_DNA_mean ./ (vol_mean .* f_nuclear);

yeast_conc_sem = yeast_conc_mean .* sqrt((yeast_DNA_sem ./ yeast_DNA_mean).^2 + ...
    (vol_sem ./ vol_mean).^2 + (f_sem ./ f_nuclear).^2);
yac_conc_sem = yac_conc_mean .* sqrt((yac_DNA_sem ./ yac_DNA_mean).^2 + ...
    (vol_sem ./ vol_mean).^2 + (f_sem ./ f_nuclear).^2);
total_conc_mean = yeast_conc_mean + yac_conc_mean;
total_conc_sem = sqrt(yeast_conc_sem.^2 + yac_conc_sem.^2);

figure; hold on;
errorbar(n_list, yeast_conc_mean, yeast_conc_sem, 'o-', ...
    'Color', color_rb(2, :), 'MarkerFaceColor', color_rb(2, :), ...
    'MarkerEdgeColor', color_rb(2, :), 'MarkerSize', 5, ...
    'LineWidth', 2, 'CapSize', 0);
errorbar(n_list, yac_conc_mean, yac_conc_sem, 'o-', ...
    'Color', color_yac, 'MarkerFaceColor', color_yac, ...
    'MarkerEdgeColor', color_yac, 'MarkerSize', 5, ...
    'LineWidth', 2, 'CapSize', 0);
errorbar(n_list, total_conc_mean, total_conc_sem, 'o-', ...
    'Color', color_rb(1, :), 'MarkerFaceColor', color_rb(1, :), ...
    'MarkerEdgeColor', color_rb(1, :), 'MarkerSize', 5, ...
    'LineWidth', 2, 'CapSize', 0);
adjust_fig_nogrid;
legend('Yeast DNA', 'YAC DNA', 'Total DNA');
xlabel('YAC copy');
ylabel('Nuclear DNA concentration (A.U.)');
set(gcf, 'Position', [100 100 380 320]);

%% Fit Occupancy Model
% Fit a two-parameter model, c and K, to yeast and YAC occupancy means.
[occ_yeast_mean, err_lo_yeast, err_hi_yeast] = mean_range_error(RNP_occu_yeast);
[occ_yac_mean, err_lo_yac, err_hi_yac] = mean_range_error(RNP_occu_yac);
[occ_cell_mean, err_lo_cell, err_hi_cell] = mean_range_error(RNP_occu_cell);

X = [[n_list n_list]', [zeros(numel(n_list), 1); ones(numel(n_list), 1)]];
Y = [occ_yeast_mean'; occ_yac_mean'];
model_occu_ck = @(b, X) occupancyModel(b(1), X, b(2), ...
    G_yeast, G_yac, para_gc, para_volume, para_nc);

mdlCK = fitnlm(X, Y, model_occu_ck, [0.1, 10]);
best_c = mdlCK.Coefficients.Estimate(1);
best_K = mdlCK.Coefficients.Estimate(2);
ci90 = coefCI(mdlCK, 0.10);
ci_c = ci90(1, :);
ci_K = ci90(2, :);

fprintf('best_c = %.4f (90%% CI [%.4f, %.4f])\n', best_c, ci_c(1), ci_c(2));
fprintf('best_K = %.4f (90%% CI [%.4f, %.4f])\n', best_K, ci_K(1), ci_K(2));

n_yac_range = 0:16;
Xnew_yeast = [n_yac_range', zeros(numel(n_yac_range), 1)];
Xnew_yac = [n_yac_range', ones(numel(n_yac_range), 1)];
[ypred_y, yCI_y] = predict(mdlCK, Xnew_yeast, 'Alpha', 0.1, 'Prediction', 'curve');
[ypred_ya, yCI_ya] = predict(mdlCK, Xnew_yac, 'Alpha', 0.1, 'Prediction', 'curve');

lower_y = yCI_y(:, 1);
upper_y = yCI_y(:, 2);
lower_ya = yCI_ya(:, 1);
upper_ya = yCI_ya(:, 2);
ypred_tot = ypred_y + ypred_ya;
lower_tot = lower_y + lower_ya;
upper_tot = upper_y + upper_ya;

figure; hold on;
x_vec = n_yac_range;
Xc = [x_vec, fliplr(x_vec)];
fill(Xc, [lower_y', fliplr(upper_y')], color_rb(2, :), ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none');
fill(Xc, [lower_ya', fliplr(upper_ya')], color_yac, ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none');
fill(Xc, [lower_tot', fliplr(upper_tot')], color_rb(1, :), ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none');

h1 = plot(n_yac_range, ypred_y, 'LineWidth', 2, 'Color', color_rb(2, :));
h2 = plot(n_yac_range, ypred_ya, 'LineWidth', 2, 'Color', color_yac);
h3 = plot(n_yac_range, ypred_tot, 'LineWidth', 2, 'Color', color_rb(1, :));

errorbar(n_list, occ_yeast_mean, err_lo_yeast, err_hi_yeast, 'o', ...
    'MarkerFaceColor', color_rb(2, :), 'Color', color_rb(2, :), 'CapSize', 0);
errorbar(n_list, occ_yac_mean, err_lo_yac, err_hi_yac, 'o', ...
    'MarkerFaceColor', color_yac, 'Color', color_yac, 'CapSize', 0);
errorbar(n_list, occ_cell_mean, err_lo_cell, err_hi_cell, 'o', ...
    'MarkerFaceColor', color_rb(1, :), 'Color', color_rb(1, :), 'CapSize', 0);

xlabel('YAC copy');
ylabel('RNAP II occupancy');
legend([h1, h2, h3], {'Yeast', 'YAC', 'Total'}, 'Location', 'Best');
adjust_fig_nogrid;
hold off;
axis([0 16 0 1.5]);
set(gcf, 'Position', [100 100 380 320]);

%% Local Functions
function [mu, err_low, err_high] = mean_range_error(data)
    % Return column-wise mean and asymmetric errors based on min/max range.
    mu = mean(data, 1);
    err_low = mu - min(data, [], 1);
    err_high = max(data, [], 1) - mu;
end

function [occu_yeast, occu_yac, RNP_yeast_ratio, RNP_yac_ratio] = cal_occu_new(c, K, G_yeast, G_yac, n_yac, para_gc, para_volume, para_nc)
    % Predict yeast and YAC RNAP occupancy from concentration and affinity.
    gc = para_gc(1) + para_gc(2) .* n_yac;
    volume = para_volume(1) + para_volume(2) .* (n_yac ./ (n_yac + para_volume(3)));
    nucleus_ratio = para_nc(2) * n_yac + para_nc(1);

    Kd = K;
    Kdy = Kd * 1.1555;
    temp1 = Kd * nucleus_ratio * volume / (G_yeast * gc);
    temp2 = Kd * G_yac * n_yac / (Kdy * G_yeast);

    occu_yeast = c * volume / (1 + temp1 + temp2);
    occu_yac = occu_yeast * Kd * G_yac * n_yac / (Kdy * G_yeast);
    RNP_yeast_ratio = occu_yeast / (c * volume);
    RNP_yac_ratio = occu_yac / (c * volume);
end

function ypred = occupancyModel(c, X, K, G_yeast, G_yac, gc_fit, vol_fit, para_nc)
    % Vectorize occupancy predictions for fitnlm. X(:,2) selects yeast
    % occupancy when 0 and YAC occupancy when 1.
    n_vals = X(:, 1);
    type_vals = X(:, 2);
    ypred = zeros(numel(n_vals), 1);

    for i = 1:numel(n_vals)
        [o_ye, o_yac] = cal_occu_new( ...
            c, K, G_yeast, G_yac, n_vals(i), gc_fit, vol_fit, para_nc);
        ypred(i) = (type_vals(i) == 0) * o_ye + (type_vals(i) == 1) * o_yac;
    end
end
