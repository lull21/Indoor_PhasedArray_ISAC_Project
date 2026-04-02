% =========================================================================
% 文件功能：核心测试用例4 —— 超分辨分离极限测试（突破瑞利限）
%           对应论文创新点2的核心验证：GANS 在角度间隔 ≤0.6倍瑞利限时
%           仍能有效分离两条路径，而 MUSIC/OMP 在瑞利限附近失效。
%           验收标准：角间隔=0.5×瑞利限时，GANS RMSE 优于 MUSIC ≥3dB。
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 测试设计：
%   固定 SNR=20dB，从 1.2 倍瑞利限扫描到 0.4 倍瑞利限，
%   统计各方法的成功解析概率 P_res 和 AoA RMSE，绘制分辨曲线。
% =========================================================================

clear; clc; close all;

project_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(project_root, 'Config'));
addpath(fullfile(project_root, 'Data_Generation'));
addpath(fullfile(project_root, 'Core_Algorithms'));
addpath(fullfile(project_root, 'Baselines', 'Resolution_Baselines'));
addpath(fullfile(project_root, 'Metrics'));

results_dir = fullfile(project_root, 'Results');
if ~exist(results_dir, 'dir'); mkdir(results_dir); end

fprintf('========================================================\n');
fprintf(' TestCase4：超分辨分离极限测试（突破瑞利限验证）\n');
fprintf('========================================================\n\n');

cfg = SystemConfig();
rng(cfg.rng_seed);

M     = cfg.M;
m_vec = (0:M-1)';
snr_dB  = 20;
snr_lin = 10^(snr_dB/10);
N_mc    = 200;    % 每个间距测试次数（正式实验1000次）

% 瑞利限（空间频率域 1/M，转换为角度域——在 0° 处近似）
% Δθ_Rayleigh ≈ arcsin(1/M) - arcsin(0) = arcsin(1/M)
rayleigh_sf   = cfg.rayleigh_limit_sf;              % = 1/M = 0.0625
rayleigh_deg  = rad2deg(asin(rayleigh_sf));          % ≈ 3.58° (对于M=16)
fprintf('16元ULA瑞利限：%.4f°（空间频率域 1/M=%.4f）\n\n', rayleigh_deg, rayleigh_sf);

% 测试间距比例：从 1.2 到 0.4 倍瑞利限
separation_ratios = cfg.metrics.resolution_test_ratios;   % [1.2, 1.0, 0.8, 0.6, 0.4]
n_ratios = length(separation_ratios);
separation_degs = separation_ratios * rayleigh_deg;

% 中心角度（固定为 5°，避免边界效应）
theta_center_deg = 5.0;

% 结果存储
pres_gans  = zeros(n_ratios, 1);
pres_music = zeros(n_ratios, 1);
pres_omp   = zeros(n_ratios, 1);
rmse_gans_arr  = zeros(n_ratios, 1);
rmse_music_arr = zeros(n_ratios, 1);
rmse_omp_arr   = zeros(n_ratios, 1);

fprintf('开始分辨极限扫描（%d 个间距点 × %d 次MC）...\n', n_ratios, N_mc);

for ri = 1:n_ratios
    sep_deg = separation_degs(ri);
    sep_ratio = separation_ratios(ri);

    % 两条路径的角度
    theta1_deg = theta_center_deg - sep_deg/2;
    theta2_deg = theta_center_deg + sep_deg/2;
    theta_true_deg = [theta1_deg; theta2_deg];
    theta_true_rad = deg2rad(theta_true_deg);

    % 蒙特卡洛
    est_gans_mc  = zeros(2, N_mc);
    est_music_mc = zeros(2, N_mc);
    est_omp_mc   = zeros(2, N_mc);
    rmse_g = zeros(N_mc,1); rmse_m = zeros(N_mc,1); rmse_o = zeros(N_mc,1);

    for mc = 1:N_mc
        % 生成双路径信号
        alpha_true = [1.0; 0.8] .* exp(1j*2*pi*rand(2,1));
        A_true = exp(1j * pi * m_vec * sin(theta_true_rad)');
        s_clean = A_true * alpha_true;
        noise_pwr = norm(s_clean)^2 / (M * snr_lin);
        sigma = sqrt(noise_pwr/2);
        y = s_clean + sigma*(randn(M,1)+1j*randn(M,1));

        % GANS
        try
            go = GANS_ADMM_Solver(y, cfg, 2);
            est_gans_mc(:,mc) = sort(go.theta_est_deg);
            [rr,~] = compute_aoa_rmse(go.theta_est_rad, theta_true_rad, cfg);
            rmse_g(mc) = rr;
        catch; rmse_g(mc) = pi/4; est_gans_mc(:,mc) = [NaN;NaN]; end

        % MUSIC
        try
            mo = Resolution_Baselines(y, cfg, 'music', 2);
            est_music_mc(:,mc) = sort(mo.theta_est_deg);
            [rr,~] = compute_aoa_rmse(mo.theta_est_rad, theta_true_rad, cfg);
            rmse_m(mc) = rr;
        catch; rmse_m(mc) = pi/4; est_music_mc(:,mc) = [NaN;NaN]; end

        % OMP
        try
            oo = Resolution_Baselines(y, cfg, 'omp', 2);
            est_omp_mc(:,mc) = sort(oo.theta_est_deg);
            [rr,~] = compute_aoa_rmse(oo.theta_est_rad, theta_true_rad, cfg);
            rmse_o(mc) = rr;
        catch; rmse_o(mc) = pi/4; est_omp_mc(:,mc) = [NaN;NaN]; end
    end

    % 成功解析概率（两条路径均在1°容差内）
    tol = cfg.metrics.angle_tolerance_deg;
    success_g = sum(all(abs(est_gans_mc  - theta_true_deg) < tol, 1)) / N_mc;
    success_m = sum(all(abs(est_music_mc - theta_true_deg) < tol, 1)) / N_mc;
    success_o = sum(all(abs(est_omp_mc   - theta_true_deg) < tol, 1)) / N_mc;

    pres_gans(ri)  = success_g;
    pres_music(ri) = success_m;
    pres_omp(ri)   = success_o;
    rmse_gans_arr(ri)  = rad2deg(sqrt(mean(rmse_g.^2)));
    rmse_music_arr(ri) = rad2deg(sqrt(mean(rmse_m.^2)));
    rmse_omp_arr(ri)   = rad2deg(sqrt(mean(rmse_o.^2)));

    fprintf('  间距=%.2f×RL(%.2f°): GANS P=%.2f, MUSIC P=%.2f, OMP P=%.2f\n', ...
        sep_ratio, sep_deg, success_g, success_m, success_o);
end

% -------------------------------------------------------------------------
% 验收判定（关键点：0.5×瑞利限处）
% -------------------------------------------------------------------------
target_ratio_idx = find(abs(separation_ratios - 0.5) < 0.01);
if ~isempty(target_ratio_idx)
    rmse_g_target = rmse_gans_arr(target_ratio_idx);
    rmse_m_target = rmse_music_arr(target_ratio_idx);
    gain_dB = 20*log10(rmse_m_target / (rmse_g_target + eps));
    fprintf('\n【验收判定】0.5×瑞利限处 GANS vs MUSIC RMSE 提升：%.2fdB  %s\n', ...
        gain_dB, tf2str(gain_dB >= 3));
end

% -------------------------------------------------------------------------
% 绘图：分辨概率曲线 + RMSE 曲线
% -------------------------------------------------------------------------
fig1 = figure('Name','TestCase4 - 超分辨分离曲线', 'Position',[50,50,900,420],'Color','white');

subplot(1,2,1);
hold on; grid on;
plot(separation_ratios, pres_gans,  'r-o', 'LineWidth',2.0,'MarkerSize',7,'DisplayName','GANS(本文)');
plot(separation_ratios, pres_music, 'b-s', 'LineWidth',1.5,'MarkerSize',7,'DisplayName','MUSIC');
plot(separation_ratios, pres_omp,   'g-^', 'LineWidth',1.5,'MarkerSize',7,'DisplayName','OMP(1°网格)');
xline(0.6, 'k--', '0.6×RL', 'LineWidth',1.2,'LabelHorizontalAlignment','left','FontSize',8);
xline(1.0, 'k:',  '1.0×RL', 'LineWidth',1.0,'FontSize',8);
yline(0.9, 'k:', '90%', 'LineWidth',0.8,'FontSize',7);
xlabel('角度间隔 / 瑞利限', 'FontSize',11,'FontWeight','bold');
ylabel('成功解析概率', 'FontSize',11,'FontWeight','bold');
title('超分辨分离成功概率', 'FontSize',11);
legend('Location','northwest','FontSize',9);
xlim([0.35, 1.25]); ylim([0, 1.05]); set(gca,'FontSize',10,'LineWidth',1.0); box on;

subplot(1,2,2);
hold on; grid on;
semilogy(separation_ratios, rmse_gans_arr,  'r-o', 'LineWidth',2.0,'MarkerSize',7,'DisplayName','GANS(本文)');
semilogy(separation_ratios, rmse_music_arr, 'b-s', 'LineWidth',1.5,'MarkerSize',7,'DisplayName','MUSIC');
semilogy(separation_ratios, rmse_omp_arr,   'g-^', 'LineWidth',1.5,'MarkerSize',7,'DisplayName','OMP(1°网格)');
xline(0.6, 'k--', '0.6×RL', 'LineWidth',1.2,'LabelHorizontalAlignment','left','FontSize',8);
xlabel('角度间隔 / 瑞利限', 'FontSize',11,'FontWeight','bold');
ylabel('AoA RMSE (deg, log轴)', 'FontSize',11,'FontWeight','bold');
title('AoA RMSE vs 角度间隔', 'FontSize',11);
legend('Location','northwest','FontSize',9);
xlim([0.35, 1.25]); set(gca,'FontSize',10,'LineWidth',1.0); box on;

sgtitle(sprintf('超分辨分离极限测试（M=%d, SNR=%ddB, 瑞利限=%.2f°）', ...
    M, snr_dB, rayleigh_deg), 'FontSize',12);

saveas(fig1, fullfile(results_dir, 'TC4_Fig1_resolution_curve.fig'));
save(fullfile(results_dir, 'TestCase4_results.mat'), ...
    'separation_ratios','separation_degs','pres_gans','pres_music','pres_omp',...
    'rmse_gans_arr','rmse_music_arr','rmse_omp_arr','rayleigh_deg');

fprintf('\n结果已保存至 Results/ 目录\n');
fprintf('========== TestCase4 执行完毕 ==========\n\n');

function s = tf2str(c); if c; s='[✓ 通过]'; else; s='[✗ 未通过]'; end; end
