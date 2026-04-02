% =========================================================================
% 文件功能：核心测试用例2 —— GANS 无网格精度验证（消除基不匹配误差）
%           对应论文创新点2的部分验证：在非整数网格角度处，
%           GANS 的 AoA 估计精度显著优于 OMP 网格基方法。
%           验收标准：GANS RMSE 相比 OMP 提升 ≥ 3dB（功率意义上的误差比）
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 测试设计：
%   刻意将真实 AoA 设置在 1° 网格的中间位置（+0.5° 偏移），
%   最大化 OMP 的基不匹配误差，直观展示 GANS 的无网格优势。
% =========================================================================

clear; clc; close all;

% -------------------------------------------------------------------------
% Step 0: 路径配置
% -------------------------------------------------------------------------
project_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(project_root, 'Config'));
addpath(fullfile(project_root, 'Data_Generation'));
addpath(fullfile(project_root, 'Core_Algorithms'));
addpath(fullfile(project_root, 'Baselines', 'Resolution_Baselines'));
addpath(fullfile(project_root, 'Metrics'));

results_dir = fullfile(project_root, 'Results');
if ~exist(results_dir, 'dir'); mkdir(results_dir); end

fprintf('========================================================\n');
fprintf(' TestCase2：GANS 无网格精度验证（消除基不匹配误差）\n');
fprintf('========================================================\n\n');

% -------------------------------------------------------------------------
% Step 1: 加载配置，设置双路径测试场景
%         两条路径故意设置在 1° 网格中间（±0.5° 偏移），最大化基不匹配
% -------------------------------------------------------------------------
cfg = SystemConfig();
rng(cfg.rng_seed);

M     = cfg.M;         % 16
m_vec = (0:M-1)';
snr_dB = 20;
snr_lin = 10^(snr_dB/10);

% 测试角度：落在 OMP 1°网格中间，GANS 无偏见
theta_true_deg = [15.5; -8.5];    % 刻意偏离整数网格 0.5°
theta_true_rad = deg2rad(theta_true_deg);
L_test = length(theta_true_deg);

fprintf('测试场景：%d 条路径（非整数网格角度，最大化基不匹配）\n', L_test);
fprintf('真实 AoA：'); fprintf('%.2f°  ', theta_true_deg); fprintf('\n');
fprintf('最近 OMP 网格点：'); fprintf('%.1f°  ', round(theta_true_deg)); fprintf('\n');
fprintf('OMP 基不匹配量：'); fprintf('%.2f°  ', abs(theta_true_deg - round(theta_true_deg))); fprintf('\n\n');

% -------------------------------------------------------------------------
% Step 2: 蒙特卡洛实验（N_mc 次，统计 RMSE）
% -------------------------------------------------------------------------
N_mc = 200;     % 快速验证用200次，正式实验用1000次

rmse_gans_trials = zeros(N_mc, 1);
rmse_music_trials = zeros(N_mc, 1);
rmse_omp_trials  = zeros(N_mc, 1);

% 存储单次估计结果（用于可视化）
theta_gans_sample  = [];
theta_music_sample = [];
theta_omp_sample   = [];

fprintf('蒙特卡洛实验进行中（%d 次）...\n', N_mc);

for mc = 1:N_mc
    % 生成测试信号（手动构造，精确控制角度）
    alpha_true = [1.0; 0.7] .* exp(1j * 2*pi*rand(L_test,1));  % 随机相位
    A_true = exp(1j * pi * m_vec * sin(theta_true_rad)');       % [M×L]
    signal_clean = A_true * alpha_true;                          % [M×1]

    noise_power = norm(signal_clean)^2 / (M * snr_lin);
    sigma = sqrt(noise_power / 2);
    noise = sigma * (randn(M,1) + 1j*randn(M,1));
    y = signal_clean + noise;

    % GANS 估计
    try
        gans_out   = GANS_ADMM_Solver(y, cfg, L_test);
        [rmse_r,~] = compute_aoa_rmse(gans_out.theta_est_rad, theta_true_rad, cfg);
        rmse_gans_trials(mc) = rmse_r;
        if mc == 1; theta_gans_sample = gans_out.theta_est_deg; end
    catch
        rmse_gans_trials(mc) = pi/4;   % 异常时填充大误差
    end

    % MUSIC 估计
    try
        music_out  = Resolution_Baselines(y, cfg, 'music', L_test);
        [rmse_r,~] = compute_aoa_rmse(music_out.theta_est_rad, theta_true_rad, cfg);
        rmse_music_trials(mc) = rmse_r;
        if mc == 1; theta_music_sample = music_out.theta_est_deg; end
    catch
        rmse_music_trials(mc) = pi/4;
    end

    % OMP 估计
    try
        omp_out    = Resolution_Baselines(y, cfg, 'omp', L_test);
        [rmse_r,~] = compute_aoa_rmse(omp_out.theta_est_rad, theta_true_rad, cfg);
        rmse_omp_trials(mc) = rmse_r;
        if mc == 1; theta_omp_sample = omp_out.theta_est_deg; end
    catch
        rmse_omp_trials(mc) = pi/4;
    end

    if mod(mc, 50) == 0
        fprintf('  进度：%d/%d\n', mc, N_mc);
    end
end

% -------------------------------------------------------------------------
% Step 3: 统计结果
% -------------------------------------------------------------------------
rmse_gans_deg  = rad2deg(sqrt(mean(rmse_gans_trials.^2)));
rmse_music_deg = rad2deg(sqrt(mean(rmse_music_trials.^2)));
rmse_omp_deg   = rad2deg(sqrt(mean(rmse_omp_trials.^2)));

% RMSE 提升（dB，误差功率比）
rmse_gain_vs_music_dB = 20*log10(rmse_music_deg / (rmse_gans_deg + eps));
rmse_gain_vs_omp_dB   = 20*log10(rmse_omp_deg   / (rmse_gans_deg + eps));

fprintf('\n============================================================\n');
fprintf('           TestCase2 量化结果（蒙特卡洛 N=%d）\n', N_mc);
fprintf('============================================================\n');
fprintf('%-12s %-14s %-14s\n', '方法', 'RMSE (deg)', 'vs GANS 提升(dB)');
fprintf('%s\n', repmat('-',1,43));
fprintf('%-12s %-14.4f %-14s\n', 'GANS(本文)', rmse_gans_deg, '基准');
fprintf('%-12s %-14.4f %-14.2f\n', 'MUSIC',      rmse_music_deg, -rmse_gain_vs_music_dB);
fprintf('%-12s %-14.4f %-14.2f\n', 'OMP(1°网格)', rmse_omp_deg,   -rmse_gain_vs_omp_dB);
fprintf('%s\n', repmat('=',1,43));

fprintf('\n【验收判定】\n');
cond_vs_music = rmse_gain_vs_music_dB >= 3;
cond_vs_omp   = rmse_gain_vs_omp_dB   >= 3;
fprintf('GANS vs MUSIC 提升 ≥3dB：%.2fdB  %s\n', rmse_gain_vs_music_dB, tf2str(cond_vs_music));
fprintf('GANS vs OMP   提升 ≥3dB：%.2fdB  %s\n', rmse_gain_vs_omp_dB,   tf2str(cond_vs_omp));

% -------------------------------------------------------------------------
% Step 4: RMSE 直方图对比图
% -------------------------------------------------------------------------
fig1 = figure('Name','TestCase2 - RMSE分布', 'Position',[50 50 900 420], 'Color','white');

edges = linspace(0, max([rmse_gans_trials; rmse_music_trials; rmse_omp_trials])*1.1+0.01, 40);
edges_deg = rad2deg(edges);

subplot(1,3,1);
histogram(rad2deg(rmse_gans_trials), edges_deg, 'FaceColor',[0.8 0.1 0.1], 'EdgeColor','none', 'Normalization','probability');
xline(rmse_gans_deg, 'r--', 'LineWidth', 1.5); grid on;
xlabel('RMSE (deg)'); ylabel('概率密度'); title(sprintf('GANS\nRMSE=%.4f°', rmse_gans_deg));
set(gca, 'FontSize', 9);

subplot(1,3,2);
histogram(rad2deg(rmse_music_trials), edges_deg, 'FaceColor',[0.1 0.5 0.8], 'EdgeColor','none', 'Normalization','probability');
xline(rmse_music_deg, 'b--', 'LineWidth', 1.5); grid on;
xlabel('RMSE (deg)'); title(sprintf('MUSIC\nRMSE=%.4f°', rmse_music_deg));
set(gca, 'FontSize', 9);

subplot(1,3,3);
histogram(rad2deg(rmse_omp_trials), edges_deg, 'FaceColor',[0.1 0.7 0.2], 'EdgeColor','none', 'Normalization','probability');
xline(rmse_omp_deg, 'g--', 'LineWidth', 1.5); grid on;
xlabel('RMSE (deg)'); title(sprintf('OMP(1°网格)\nRMSE=%.4f°', rmse_omp_deg));
set(gca, 'FontSize', 9);

sgtitle(sprintf('AoA RMSE 分布对比（N_{MC}=%d, SNR=%ddB, θ=[%.1f°,%.1f°]）', ...
    N_mc, snr_dB, theta_true_deg(1), theta_true_deg(2)), 'FontSize', 11);

% -------------------------------------------------------------------------
% Step 5: 单次估计可视化（谱对比）
% -------------------------------------------------------------------------
% 重新运行单次以获取完整谱输出
rng(cfg.rng_seed);
alpha_true_vis = [1.0; 0.7] .* exp(1j * 2*pi*rand(L_test,1));
A_true_vis = exp(1j * pi * m_vec * sin(theta_true_rad)');
signal_vis = A_true_vis * alpha_true_vis;
noise_power_vis = norm(signal_vis)^2 / (M * snr_lin);
sigma_vis = sqrt(noise_power_vis / 2);
y_vis = signal_vis + sigma_vis * (randn(M,1) + 1j*randn(M,1));

gans_vis  = GANS_ADMM_Solver(y_vis, cfg, L_test);
music_vis = Resolution_Baselines(y_vis, cfg, 'music', L_test);
omp_vis   = Resolution_Baselines(y_vis, cfg, 'omp', L_test);

fig2 = figure('Name','TestCase2 - 单次谱对比', 'Position',[80 80 900 480], 'Color','white');
theta_ax = cfg.das.theta_scan_deg;

hold on; grid on;
plot(theta_ax, music_vis.spectrum_dB, 'b-',  'LineWidth', 1.4, 'DisplayName','MUSIC伪谱');
plot(theta_ax, omp_vis.spectrum_dB,   'g--', 'LineWidth', 1.4, 'DisplayName','OMP相关谱');
plot(theta_ax, 10*log10(gans_vis.dual_poly_vals+eps)*20, 'r-', 'LineWidth', 2.2, 'DisplayName','GANS对偶多项式');

% 真实 AoA 标注
for l = 1:L_test
    xline(theta_true_deg(l), 'k-', 'LineWidth', 1.5, 'Alpha', 0.6);
    text(theta_true_deg(l)+0.5, 2, sprintf('真值\n%.1f°', theta_true_deg(l)), 'FontSize', 8, 'Color','k');
end

% 各方法估计值标注
for l = 1:L_test
    if ~isempty(gans_vis.theta_est_deg)
        scatter(gans_vis.theta_est_deg(l),  0, 80, 'rv', 'filled');
    end
    if ~isempty(music_vis.theta_est_deg)
        scatter(music_vis.theta_est_deg(l), 0, 80, 'b^', 'filled');
    end
    if ~isempty(omp_vis.theta_est_deg)
        scatter(omp_vis.theta_est_deg(l),   0, 80, 'gs', 'filled');
    end
end
scatter(NaN,NaN,80,'rv','filled','DisplayName','GANS估计值');
scatter(NaN,NaN,80,'b^','filled','DisplayName','MUSIC估计值');
scatter(NaN,NaN,80,'gs','filled','DisplayName','OMP估计值');

legend('Location','northeast','FontSize',9);
xlabel('到达角 θ (deg)', 'FontSize', 11, 'FontWeight','bold');
ylabel('归一化谱幅度 (dB)', 'FontSize', 11, 'FontWeight','bold');
title({'算法谱对比（单次实验，SNR=20dB）', ...
       '非整数网格角度场景 - 验证 GANS 基不匹配消除'}, 'FontSize', 11);
xlim([-60, 60]); ylim([-60, 10]);
set(gca, 'FontSize', 10, 'LineWidth', 1.0); box on;

% -------------------------------------------------------------------------
% Step 6: 保存结果
% -------------------------------------------------------------------------
saveas(fig1, fullfile(results_dir, 'TC2_Fig1_RMSE_distribution.fig'));
saveas(fig2, fullfile(results_dir, 'TC2_Fig2_spectrum_comparison.fig'));

tc2_results.theta_true_deg      = theta_true_deg;
tc2_results.rmse_gans_deg       = rmse_gans_deg;
tc2_results.rmse_music_deg      = rmse_music_deg;
tc2_results.rmse_omp_deg        = rmse_omp_deg;
tc2_results.rmse_gain_vs_music  = rmse_gain_vs_music_dB;
tc2_results.rmse_gain_vs_omp    = rmse_gain_vs_omp_dB;
tc2_results.pass_vs_music       = cond_vs_music;
tc2_results.pass_vs_omp         = cond_vs_omp;
save(fullfile(results_dir, 'TestCase2_results.mat'), 'tc2_results');

fprintf('\n结果已保存至 Results/ 目录\n');
fprintf('========== TestCase2 执行完毕 ==========\n\n');

function s = tf2str(c); if c; s='[✓ 通过]'; else; s='[✗ 未通过]'; end; end
