%% Translation Model
% This script fits empirical trends for ribosome fraction and mRNA
% concentration as functions of YAC copy number, then uses those trends to
% predict growth rate and active ribosome fraction.

clc; clear; close all;
load('color_rgb.mat', 'color_rb');

%% Input Data
% Ribosome fraction replicates measured across YAC copy numbers.
n_ribo = [0; 1; 4; 7; 10; 11];
ribosome_content = [0.250761161, 0.263134770;
                    0.241216996, 0.238074196;
                    0.232549008, 0.236575867;
                    0.229913771, 0.228046146;
                    0.230622652, 0.226424157;
                    0.222214237, 0.219597392];

% mRNA concentration fold-change replicates across YAC copy numbers.
n_mRNA = [0; 1; 4; 7; 10; 13; 15];
mRNA_conc = [1.025402494, 0.968606343;
             0.999465418, 1.000534576;
             0.891835485, 0.896769387;
             0.773327012, 0.772948257;
             0.675204969, 0.698413936;
             0.628325535, 0.602349468;
             0.638253315, 0.642839533];

% Summary statistics used for fitting and plotting.
rib_mean  = mean(ribosome_content, 2);
rib_halfR = range(ribosome_content, 2) / 2;
mRNA_mean  = mean(mRNA_conc, 2);
mRNA_halfR = range(mRNA_conc, 2) / 2;

% Shared plotting colors.
c_ribo = color_rb(1, :);
c_mrna = color_rb(4, :);

%% Fit Ribosome Fraction
% Linear model: ribosome fraction = a_r + b_r * n.
T_r = table(n_ribo, rib_mean, 'VariableNames', {'x', 'y'});
mdl_r = fitlm(T_r, 'y ~ 1 + x');
a_r = mdl_r.Coefficients.Estimate(1);
b_r = mdl_r.Coefficients.Estimate(2);
ci_r = coefCI(mdl_r, 0.10); % 90% confidence interval.

xq = linspace(0, 15, 200)';
[yhat_r, yCI_r] = predict(mdl_r, table(xq, 'VariableNames', {'x'}), 'Alpha', 0.10);

figure('Color', 'w'); hold on;
errorbar(n_ribo, rib_mean, rib_halfR, 'o', ...
    'Color', c_ribo, 'MarkerFaceColor', c_ribo, 'MarkerEdgeColor', c_ribo, ...
    'MarkerSize', 6, 'LineWidth', 1.5, 'CapSize', 0);
fill([xq; flipud(xq)], [yCI_r(:, 1); flipud(yCI_r(:, 2))], c_ribo, ...
    'FaceAlpha', 0.18, 'EdgeColor', 'none');
plot(xq, yhat_r, '-', 'Color', c_ribo, 'LineWidth', 2);
xlabel('YAC copy');
ylabel('Ribosomal fraction');
adjust_fig_nogrid;
legend off;
set(gcf, 'Position', [100 100 380 330]);

fprintf('[Ribosome] y = a + b*n  ->  a = %.6f  (90%% CI: [%.6f, %.6f]),  b = %.6f  (90%% CI: [%.6f, %.6f])\n', ...
    a_r, ci_r(1, 1), ci_r(1, 2), b_r, ci_r(2, 1), ci_r(2, 2));

%% Fit mRNA Concentration
% Linear model: mRNA concentration = a_m + b_m * n.
T_m = table(n_mRNA, mRNA_mean, 'VariableNames', {'x', 'y'});
mdl_m = fitlm(T_m, 'y ~ 1 + x');
a_m = mdl_m.Coefficients.Estimate(1);
b_m = mdl_m.Coefficients.Estimate(2);
ci_m = coefCI(mdl_m, 0.10);

xq = linspace(min(n_mRNA), max(n_mRNA), 200)';
[yhat_m, yCI_m] = predict(mdl_m, table(xq, 'VariableNames', {'x'}), 'Alpha', 0.10);

figure('Color', 'w'); hold on;
errorbar(n_mRNA, mRNA_mean, mRNA_halfR, 'o', ...
    'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k', ...
    'MarkerSize', 6, 'LineWidth', 1.5, 'CapSize', 0);
fill([xq; flipud(xq)], [yCI_m(:, 1); flipud(yCI_m(:, 2))], c_mrna, ...
    'FaceAlpha', 0.18, 'EdgeColor', 'none');
plot(xq, yhat_m, '-', 'Color', c_mrna, 'LineWidth', 2);
xlabel('YAC copy');
ylabel('mRNA conc. fold change');
adjust_fig_nogrid;
axis([0 15 0 1.1]);
legend off;
set(gcf, 'Position', [100 100 330 280]);

fprintf('[mRNA]     y = a + b*n  ->  a = %.6f  (90%% CI: [%.6f, %.6f]),  b = %.6f  (90%% CI: [%.6f, %.6f])\n', ...
    a_m, ci_m(1, 1), ci_m(1, 2), b_m, ci_m(2, 1), ci_m(2, 2));

%% Fit Growth Rate Model
% Replicate doubling times in hours. Missing values are ignored when
% computing summary statistics.
n_gr = (0:15)';
dt = [1.387 1.368 nan
      1.415 1.336 1.421
      1.427 1.448 1.452
      1.478 1.468 1.445
      1.462 1.496 1.520
      1.589 1.544 1.539
      1.519 1.574 1.606
      1.533 1.571 1.567
      1.616 1.670 1.624
      1.614 1.681 1.706
      1.749 1.723 1.718
      1.793 1.757 1.751
      1.894 1.805 1.807
      1.922 1.817 1.925
      1.943 1.912 1.907
      1.921 1.952 1.964];

growth_rate = log(2) ./ dt;
gr_mean = mean(growth_rate, 2, 'omitnan');
n_rep = sum(~isnan(growth_rate), 2);
gr_sd = std(growth_rate, 0, 2, 'omitnan');
gr_sem = gr_sd ./ sqrt(n_rep);

% Fixed model constants from the original derivation.
gamma     = 24;
cp        = 9.5;
protein_0 = 24.7;
sec_per_h = 3600;
norm_fac  = 11984 / sec_per_h;

assert(exist('a_r', 'var') == 1 && exist('b_r', 'var') == 1 ...
    && exist('a_m', 'var') == 1 && exist('b_m', 'var') == 1, ...
    'a_r, b_r, a_m, and b_m must exist before fitting the growth model.');

% Fit alpha_0 as the only free parameter.
gr_model = @(beta, x) predict_gr_given_alpha0(x, beta(1), ...
    a_r, b_r, a_m, b_m, gamma, cp, protein_0, norm_fac);
alpha0_init = 2.06;
mdl = fitnlm(n_gr, gr_mean, gr_model, alpha0_init);

alpha0_hat = mdl.Coefficients.Estimate(1);
alpha0_CI  = coefCI(mdl, 0.10);
alpha0_lo  = alpha0_CI(1, 1);
alpha0_hi  = alpha0_CI(1, 2);

fprintf('Fitted alpha_0 = %.6f  (90%% CI: [%.6f, %.6f])\n', alpha0_hat, alpha0_lo, alpha0_hi);

xq = linspace(0, 15, 200)';
[yhat, yCI] = predict(mdl, xq, 'Alpha', 0.10);

figure('Color', 'w', 'Position', [100 100 460 360]); hold on;
errorbar(n_gr, gr_mean, gr_sem, 'o', ...
    'Color', 'k', 'MarkerFaceColor', 'k', ...
    'MarkerEdgeColor', 'k', 'MarkerSize', 6, ...
    'LineWidth', 1.5, 'CapSize', 0);
fill([xq; flipud(xq)], [yCI(:, 1); flipud(yCI(:, 2))], color_rb(1, :), ...
    'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(xq, yhat, '-', 'Color', color_rb(1, :), 'LineWidth', 2.2);
xlabel('YAC copy (n)');
ylabel('growth rate (1/h)');
adjust_fig_nogrid;
set(gcf, 'Position', [100 100 380 330]);

%% Predict Active Ribosome Fraction
% Use the fitted alpha_0 confidence interval to estimate uncertainty in the
% active ribosome fraction curve.
[~, af_hat] = predict_gr_given_alpha0(xq, alpha0_hat, ...
    a_r, b_r, a_m, b_m, gamma, cp, protein_0, norm_fac);
[~, af_lo] = predict_gr_given_alpha0(xq, alpha0_lo, ...
    a_r, b_r, a_m, b_m, gamma, cp, protein_0, norm_fac);
[~, af_hi] = predict_gr_given_alpha0(xq, alpha0_hi, ...
    a_r, b_r, a_m, b_m, gamma, cp, protein_0, norm_fac);

n_active = [1 7 15];
active_ribo_fraction = [79 66
                        63 71
                        65 54] / 100;

mean_val = mean(active_ribo_fraction, 2);
min_val  = min(active_ribo_fraction, [], 2);
max_val  = max(active_ribo_fraction, [], 2);
lower_err = mean_val - min_val;
upper_err = max_val - mean_val;

figure('Color', 'w', 'Position', [100 100 460 300]); hold on;
errorbar(n_active, mean_val, lower_err, upper_err, ...
    'o', 'MarkerSize', 6, 'MarkerFaceColor', 'k', ...
    'MarkerEdgeColor', 'k', 'Color', 'k', ...
    'LineWidth', 1.5, 'CapSize', 10);
fill([xq; flipud(xq)], [af_lo; flipud(af_hi)], color_rb(1, :), ...
    'FaceAlpha', 0.18, 'EdgeColor', 'none');
plot(xq, af_hat, '-', 'Color', color_rb(1, :), 'LineWidth', 2.2);
xlabel('YAC copy (n)');
ylabel('Active ribosome fraction (af)');
axis([0 15 0.2 1]);
adjust_fig_nogrid;
set(gcf, 'Position', [100 100 380 330]);

%% Growth Rate Heatmap
% Visualize model-predicted growth rate across mRNA concentration and
% ribosome fraction space.
mRNA_range = linspace(0.2, 1.1, 100);
ribo_range = linspace(0.1, 0.3, 100);
[MM, RR] = meshgrid(mRNA_range, ribo_range);

alpha_grid = MM .* alpha0_hat;
beta_grid  = RR .* protein_0;
AF_grid    = active_fraction(alpha_grid, beta_grid, gamma);
GR_grid    = cp .* AF_grid .* (beta_grid ./ protein_0) ./ norm_fac;

figure('Color', 'w'); hold on;
imagesc(mRNA_range, ribo_range, GR_grid);
set(gca, 'YDir', 'normal');
colormap(parula);
cb = colorbar;
cb.Label.String = 'growth rate (1/h)';
xlabel('mRNA conc.');
ylabel('Ribosomal fraction');

% Overlay the fitted trajectory through YAC copy number space.
nq = linspace(0, 15, 400);
mRNA_fit = a_m + b_m .* nq;
ribo_fit = a_r + b_r .* nq;
plot(mRNA_fit, ribo_fit, 'k-', 'LineWidth', 2);

[C, h] = contour(MM, RR, GR_grid, [0.2 0.3 0.4 0.5], '--', ...
    'LineColor', [150 150 150] / 255, 'LineWidth', 2);
clabel(C, h, 'FontSize', 10, 'Color', [0.2 0.2 0.2]);
colormap('redwhiteblue');
axis([0.2 1.1 0.1 0.3]);
adjust_fig_nogrid;

%% Local Functions
function [y, af] = predict_gr_given_alpha0(n_vec, alpha0, a_r, b_r, a_m, b_m, gamma, cp, protein_0, norm_fac)
    % Predict growth rate for each YAC copy number using one fitted alpha_0.
    n_vec = n_vec(:);
    mRNA_conc = a_m + b_m .* n_vec;
    ribo_content = a_r + b_r .* n_vec;
    alpha = mRNA_conc .* alpha0;
    beta = ribo_content .* protein_0;

    af = active_fraction(alpha, beta, gamma);
    y = cp .* af .* (beta ./ protein_0) ./ norm_fac;
end

function r = active_fraction(a, b, g)
    % Closed-form steady-state active ribosome fraction, vectorized over the
    % input arrays.
    term = a + b + g + a .* g;
    disc = term.^2 - 4 * a .* (b + b .* g);
    disc = max(disc, 0);
    y_low = (term - sqrt(disc)) ./ (2 * b .* (1 + g));
    x_low = y_low .* g;
    r = x_low + y_low;
end
