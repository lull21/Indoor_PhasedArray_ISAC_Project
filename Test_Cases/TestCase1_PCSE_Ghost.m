% =========================================================================
% 文件功能：核心测试用例1 —— PCSE 旁瓣净化与零分辨率代价测试
%           对应论文创新点1的完整量化验证：
%           ① PCSE 处理后旁瓣额外抑制 ≥20dB
%           ② 主瓣3dB宽度变化 <1%（零分辨率代价）
%           ③ 鬼影剔除率 GSR = 100%
%           同时横向对比 Hamming窗、Taylor窗、ZF迫零 三条基线的 PSLR/BW 折衷关系。
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 运行方式：在项目根目录执行 >> run('Test_Cases/TestCase1_PCSE_Ghost.m')
% 依赖模块：SystemConfig, SceneGenerator, ChannelGenerator,
%           PCSE_Filter, Sidelobe_Baselines, Sidelobe_Metrics
% 输出文件：Results/TestCase1_results.mat（数值结果）
%           Results/Fig1_PCSE_spectrum_comparison.pdf（IEEE规范图）
%           Results/Fig2_PCSE_GSR_sigma_sweep.pdf（σ参数敏感性）
% =========================================================================

clear; clc; close all;

% -------------------------------------------------------------------------
% Step 0: 路径配置
% -------------------------------------------------------------------------
project_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(project_root, 'Config'));
addpath(fullfile(project_root, 'Data_Generation'));
addpath(fullfile(project_root, 'Core_Algorithms'));
addpath(fullfile(project_root, 'Baselines', 'Sidelobe_Baselines'));
addpath(fullfile(project_root, 'Metrics'));

results_dir = fullfile(project_root, 'Results');
if ~exist(results_dir, 'dir'); mkdir(results_dir); end

fprintf('========================================================\n');
fprintf(' TestCase1：PCSE 旁瓣净化与零分辨率代价验证\n');
fprintf('========================================================\n\n');

% -------------------------------------------------------------------------
% Step 1: 加载全局配置与场景生成
% -------------------------------------------------------------------------
cfg   = SystemConfig();
scene = SceneGenerator(cfg);

% 固定测试 SNR = 20dB（高 SNR 场景，聚焦旁瓣抑制性能）
snr_dB = 20;
[channel, das_raw] = ChannelGenerator(cfg, scene, snr_dB);

% 提取关键信号
y              = channel.y_snapshot;        % [M×1] 接收快拍
theta_true_deg = channel.theta_true_deg;    % [L×1] 真实 AoA [deg]

fprintf('测试信号生成完成：SNR=%.0fdB，多径数L=%d\n', snr_dB, channel.L_paths);
fprintf('真实 AoA：'); fprintf('%.2f°  ', theta_true_deg); fprintf('\n');
fprintf('DAS 原始鬼影峰数：%d 个\n\n', das_raw.ghost_peaks.count);

% -------------------------------------------------------------------------
% Step 2: PCSE 算法执行（σ=4，论文推荐值）
% -------------------------------------------------------------------------
sigma_default = 4;
pcse_out = PCSE_Filter(y, cfg, sigma_default);

% -------------------------------------------------------------------------
% Step 3: 三条旁瓣基线执行
% -------------------------------------------------------------------------
fprintf('--- 旁瓣基线算法执行 ---\n');

% 基线1：Hamming 窗
hamming_out = Sidelobe_Baselines(y, cfg, 'hamming');

% 基线2：Taylor 窗
taylor_out  = Sidelobe_Baselines(y, cfg, 'taylor');

% 基线3：ZF 迫零（使用 DAS 检测到的鬼影方向作为干扰方向输入）
if das_raw.ghost_peaks.count > 0
    ghost_rad = deg2rad(das_raw.ghost_peaks.locs_deg(:));
    zf_out    = Sidelobe_Baselines(y, cfg, 'zf', ghost_rad);
else
    % 无鬼影时ZF无意义，用Hamming结果代替（避免空指针）
    zf_out    = hamming_out;
    zf_out.method_name = 'ZF(无干扰,退化至Hamming)';
    fprintf('[ZF] DAS 未检测到鬼影，ZF 自动跳过\n');
end

% -------------------------------------------------------------------------
% Step 4: 鬼影剔除率（GSR）计算
% -------------------------------------------------------------------------
n_ghost_das     = das_raw.ghost_peaks.count;   % DAS 原始鬼影数（基准）

% 对各方法计算处理后的鬼影数
metrics_pcse    = Sidelobe_Metrics(pcse_out.S_pcse,          cfg.das.theta_scan_deg, theta_true_deg, cfg);
metrics_hamming = Sidelobe_Metrics(hamming_out.S_filtered,   cfg.das.theta_scan_deg, theta_true_deg, cfg);
metrics_taylor  = Sidelobe_Metrics(taylor_out.S_filtered,    cfg.das.theta_scan_deg, theta_true_deg, cfg);
metrics_zf      = Sidelobe_Metrics(zf_out.S_filtered,        cfg.das.theta_scan_deg, theta_true_deg, cfg);
metrics_das     = Sidelobe_Metrics(das_raw.power_spec_lin,   cfg.das.theta_scan_deg, theta_true_deg, cfg);


% 计算 GSR（鬼影剔除率）
% =========================================================================
% 函数2：compute_GSR —— 鬼影剔除率计算
%   输入：
%     n_ghost_before  标量，DAS 原始鬼影峰数
%     n_ghost_after   标量，滤波后剩余鬼影峰数
%   输出：
%     gsr             标量，鬼影剔除率 [0,1]（1.0 = 100% 剔除）
% =========================================================================
function gsr = compute_GSR(n_ghost_before, n_ghost_after)
    if n_ghost_before == 0
        gsr = 1.0;   % 原本无鬼影，视为100%剔除
        return;
    end
    gsr = max(0, (n_ghost_before - n_ghost_after) / n_ghost_before);
end

gsr_pcse    = compute_GSR(n_ghost_das, metrics_pcse.ghost_count);
gsr_hamming = compute_GSR(n_ghost_das, metrics_hamming.ghost_count);
gsr_taylor  = compute_GSR(n_ghost_das, metrics_taylor.ghost_count);
gsr_zf      = compute_GSR(n_ghost_das, metrics_zf.ghost_count);

% -------------------------------------------------------------------------
% Step 5: 汇总结果表格
% -------------------------------------------------------------------------
fprintf('\n============================================================\n');
fprintf('             TestCase1 量化结果汇总\n');
fprintf('============================================================\n');
fprintf('%-18s %-12s %-14s %-10s %-8s\n', ...
    '方法', 'PSLR(dB)', '主瓣宽度(°)', '鬼影剔除率', '主瓣展宽');
fprintf('%s\n', repmat('-',1,65));

methods_name = {'DAS(基准)', 'Hamming窗', 'Taylor窗', 'ZF迫零', 'PCSE(本文)'};
pslr_vals    = [metrics_das.pslr_dB,  metrics_hamming.pslr_dB, ...
                metrics_taylor.pslr_dB, metrics_zf.pslr_dB,    metrics_pcse.pslr_dB];
bw_vals      = [metrics_das.mainlobe_bw_deg, metrics_hamming.mainlobe_bw_deg, ...
                metrics_taylor.mainlobe_bw_deg, metrics_zf.mainlobe_bw_deg, metrics_pcse.mainlobe_bw_deg];
gsr_vals     = [0, gsr_hamming, gsr_taylor, gsr_zf, gsr_pcse];
bw_das_ref   = metrics_das.mainlobe_bw_deg;

for k = 1:5
    bw_chg = (bw_vals(k) - bw_das_ref) / bw_das_ref * 100;
    fprintf('%-18s %-12.2f %-14.2f %-10s %-8s\n', ...
        methods_name{k}, pslr_vals(k), bw_vals(k), ...
        sprintf('%.1f%%', gsr_vals(k)*100), ...
        sprintf('%+.1f%%', bw_chg));
end
fprintf('%s\n', repmat('=',1,65));

% -------------------------------------------------------------------------
% Step 6: 验收判定
% -------------------------------------------------------------------------
fprintf('\n【验收判定】\n');

% 验收条件1：PSLR 额外抑制 ≥20dB
pslr_gain = metrics_pcse.pslr_dB - metrics_das.pslr_dB;
cond1 = pslr_gain <= -20;
fprintf('条件1 PSLR额外抑制 ≥20dB：%.2fdB  %s\n', abs(pslr_gain), tf2str(cond1));

% 验收条件2：主瓣宽度变化 <1%
bw_chg_pcse = abs(metrics_pcse.mainlobe_bw_deg - bw_das_ref) / bw_das_ref * 100;
cond2 = bw_chg_pcse < 1.0;
fprintf('条件2 主瓣宽度变化 <1%%：%.3f%%  %s\n', bw_chg_pcse, tf2str(cond2));

% 验收条件3：GSR = 100%（所有鬼影被剔除）
cond3 = gsr_pcse >= 1.0 || metrics_pcse.ghost_count == 0;
fprintf('条件3 鬼影剔除率 100%%：%.1f%%  %s\n', gsr_pcse*100, tf2str(cond3));

all_pass = cond1 && cond2 && cond3;
fprintf('\n总体验收：%s\n', ternary_str(all_pass, '【✓ 全部通过】', '【✗ 存在未通过项，请调整 σ 或检查信号质量】'));

% -------------------------------------------------------------------------
% Step 7: σ 参数敏感性扫描（σ = 1,2,3,4,6,8,10）
% -------------------------------------------------------------------------
fprintf('\n--- σ 参数敏感性扫描 ---\n');
sigma_range   = [1, 2, 3, 4, 6, 8, 10];
pslr_sigma    = zeros(length(sigma_range), 1);
bw_sigma      = zeros(length(sigma_range), 1);
gsr_sigma     = zeros(length(sigma_range), 1);

for si = 1:length(sigma_range)
    out_si  = PCSE_Filter(y, cfg, sigma_range(si));
    m_si    = Sidelobe_Metrics(out_si.S_pcse, cfg.das.theta_scan_deg, theta_true_deg, cfg);
    pslr_sigma(si) = m_si.pslr_dB;
    bw_sigma(si)   = m_si.mainlobe_bw_deg;
    gsr_sigma(si)  = compute_GSR(n_ghost_das, m_si.ghost_count);
end

fprintf('%-8s %-12s %-14s %-10s\n', 'σ值', 'PSLR(dB)', '主瓣宽度(°)', 'GSR');
fprintf('%s\n', repmat('-',1,48));
for si = 1:length(sigma_range)
    fprintf('%-8d %-12.2f %-14.2f %-10.1f%%\n', ...
        sigma_range(si), pslr_sigma(si), bw_sigma(si), gsr_sigma(si)*100);
end

% -------------------------------------------------------------------------
% Step 8: 绘图 —— 图1：功率谱四方法对比（IEEE规范）
% -------------------------------------------------------------------------
fig1 = figure('Name','Fig1 - 旁瓣抑制功率谱对比', 'Position',[50 50 960 580], 'Color','white');

theta_ax = cfg.das.theta_scan_deg;
line_styles = {'-', '--', '-.', '-'};
% colors = {[0.5 0.5 0.5], [0 0.6 0], [0.9 0.5 0], [0.5 0 0.5], [0.8 0 0]};
colors = {[0.5 0.5 0.5], [0 0.6 0], [0.9 0.5 0], [0.5 0 0.5]};
% line_widths = [1.2, 1.4, 1.4, 1.4, 2.2];
line_widths = [1.2, 1.4, 1.4, 2.2];

% spectra_dB = {das_raw.power_spec_dB, hamming_out.S_filtered_dB, ...
%               taylor_out.S_filtered_dB, zf_out.S_filtered_dB, pcse_out.S_pcse_dB};

spectra_dB = {das_raw.power_spec_dB, hamming_out.S_filtered_dB, ...
              taylor_out.S_filtered_dB, pcse_out.S_pcse_dB};

hold on; grid on;
% h_lines = gobjects(5,1);
h_lines = gobjects(4,1);
% for k = 1:5
for k = 1:4
    h_lines(k) = plot(theta_ax, spectra_dB{k}, ...
        'Color', colors{k}, 'LineStyle', line_styles{k}, 'LineWidth', line_widths(k));
end

% 标注检测门限
yline(cfg.detect.gamma_norm_dB, 'k:', 'LineWidth', 1.0, ...
    'Label', sprintf('检测门限γ=%ddB', cfg.detect.gamma_norm_dB), ...
    'LabelHorizontalAlignment', 'left', 'FontSize', 8);

% % 标注真实路径位置（绿色竖线）
% for l = 1:channel.L_paths
%     xline(theta_true_deg(l), 'g-', 'LineWidth', 0.8, 'Alpha', 0.5);
%     text(theta_true_deg(l)+0.5, 1, sprintf('θ_%d', l), 'FontSize', 7, 'Color',[0 0.5 0]);
% end
% 
% % 标注 DAS 鬼影峰位置（红色竖线）
% for k = 1:das_raw.ghost_peaks.count
%     xline(das_raw.ghost_peaks.locs_deg(k), 'r--', 'LineWidth', 0.8, 'Alpha', 0.6);
%     text(das_raw.ghost_peaks.locs_deg(k)+0.5, -5, '👻', 'FontSize', 9, 'Color',[0.8 0 0]);
% end

legend(h_lines, methods_name, 'Location','southeast', 'FontSize', 9, 'NumColumns', 2);
xlabel('到达角 \theta (deg)', 'FontSize', 12, 'FontWeight','bold');
ylabel('归一化功率谱 (dB)', 'FontSize', 12, 'FontWeight','bold');
title({'旁瓣抑制方法对比：空间功率谱', ...
       sprintf('(SNR=%.0fdB, M=%d, σ=%d)', snr_dB, cfg.M, sigma_default)}, ...
      'FontSize', 11);
xlim([-90, 90]); ylim([-55, 5]);
xticks(-90:15:90);
set(gca, 'FontSize', 10, 'LineWidth', 1.0); box on;

% -------------------------------------------------------------------------
% Step 9: 绘图 —— 图2：σ 参数敏感性曲线
% -------------------------------------------------------------------------
fig2 = figure('Name','Fig2 - σ参数敏感性', 'Position',[80 80 800 450], 'Color','white');

yyaxis left
plot(sigma_range, pslr_sigma, 'b-o', 'LineWidth', 1.8, 'MarkerSize', 7, 'DisplayName','PSLR');
ylabel('PSLR (dB)', 'FontSize', 11, 'FontWeight','bold');
yline(-cfg.pcse.sidelobe_target_dB, 'b--', ...
    'Label','验收阈值-20dB', 'LabelHorizontalAlignment','right', 'FontSize', 8);

yyaxis right
plot(sigma_range, bw_sigma, 'r-s', 'LineWidth', 1.8, 'MarkerSize', 7, 'DisplayName','主瓣宽度');
ylabel('主瓣3dB宽度 (deg)', 'FontSize', 11, 'FontWeight','bold');
yline(bw_das_ref, 'r--', 'Label','DAS基准', 'LabelHorizontalAlignment','right', 'FontSize', 8);

grid on;
xlabel('灵敏度系数 σ', 'FontSize', 11, 'FontWeight','bold');
title('PCSE σ 参数对 PSLR 与主瓣宽度的影响', 'FontSize', 11);
legend({'PSLR (左轴)', '主瓣宽度 (右轴)'}, 'Location','east', 'FontSize', 9);
xticks(sigma_range);
set(gca, 'FontSize', 10, 'LineWidth', 1.0); box on;

% -------------------------------------------------------------------------
% Step 10: 绘图 —— 图3：PCF 相干因子谱（展示 PCSE 工作机制）
% -------------------------------------------------------------------------
fig3 = figure('Name','Fig3 - PCF相干因子谱', 'Position',[110 110 800 420], 'Color','white');

yyaxis left
plot(theta_ax, pcse_out.S_das_dB, 'b-', 'LineWidth', 1.5, 'DisplayName','DAS功率谱');
ylabel('功率谱 (dB)', 'FontSize', 11, 'FontWeight','bold');

yyaxis right
plot(theta_ax, pcse_out.pcf_spectrum, 'r-', 'LineWidth', 1.8, 'DisplayName','PCF相干因子');
ylabel('相位相干因子 PCF(θ)', 'FontSize', 11, 'FontWeight','bold');
ylim([0, 1.1]);

% 标注真实路径位置（PCF≈1）
for l = 1:channel.L_paths
    xline(theta_true_deg(l), 'g-', 'LineWidth', 1.0, 'Alpha', 0.7);
end

% 标注鬼影峰位置（PCF≈0）
for k = 1:das_raw.ghost_peaks.count
    xline(das_raw.ghost_peaks.locs_deg(k), 'r--', 'LineWidth', 0.8, 'Alpha', 0.5);
end

grid on;
xlabel('到达角 \theta (deg)', 'FontSize', 11, 'FontWeight','bold');
title({'相位相干因子 PCF(θ) 工作机制示意', ...
       '（真实路径 PCF→1，旁瓣鬼影 PCF→0）'}, 'FontSize', 11);
legend({'DAS功率谱 (左轴)', 'PCF相干因子 (右轴)'}, 'Location','northwest', 'FontSize', 9);
xlim([-90, 90]); xticks(-90:15:90);
set(gca, 'FontSize', 10, 'LineWidth', 1.0); box on;

% -------------------------------------------------------------------------
% Step 11: 保存图片与数据
% -------------------------------------------------------------------------
saveas(fig1, fullfile(results_dir, 'Fig1_PCSE_spectrum_comparison.fig'));
saveas(fig2, fullfile(results_dir, 'Fig2_PCSE_sigma_sweep.fig'));
saveas(fig3, fullfile(results_dir, 'Fig3_PCF_mechanism.fig'));

% 尝试保存 PDF（需要打印机支持，不可用时跳过）
try
    print(fig1, fullfile(results_dir, 'Fig1_PCSE_spectrum_comparison'), '-dpdf', '-r600');
    print(fig2, fullfile(results_dir, 'Fig2_PCSE_sigma_sweep'), '-dpdf', '-r600');
    print(fig3, fullfile(results_dir, 'Fig3_PCF_mechanism'), '-dpdf', '-r600');
catch
    fprintf('[提示] PDF 导出跳过（当前环境无打印机），.fig 文件已保存\n');
end

% 保存数值结果
tc1_results.cfg            = cfg;
tc1_results.scene          = scene;
tc1_results.channel        = channel;
tc1_results.pcse_out       = pcse_out;
tc1_results.hamming_out    = hamming_out;
tc1_results.taylor_out     = taylor_out;
tc1_results.zf_out         = zf_out;
tc1_results.metrics_pcse   = metrics_pcse;
tc1_results.metrics_das    = metrics_das;
tc1_results.gsr_pcse       = gsr_pcse;
tc1_results.sigma_sweep.sigma_range = sigma_range;
tc1_results.sigma_sweep.pslr        = pslr_sigma;
tc1_results.sigma_sweep.bw          = bw_sigma;
tc1_results.sigma_sweep.gsr         = gsr_sigma;
tc1_results.pass_all       = all_pass;

save(fullfile(results_dir, 'TestCase1_results.mat'), 'tc1_results');
fprintf('\n数值结果已保存至 Results/TestCase1_results.mat\n');
fprintf('图片已保存至 Results/ 目录\n');
fprintf('\n========== TestCase1 执行完毕 ==========\n\n');


% =========================================================================
% 局部辅助函数
% =========================================================================
function s = tf2str(cond)
    if cond; s = '[✓ 通过]'; else; s = '[✗ 未通过]'; end
end

function s = ternary_str(cond, s_true, s_false)
    if cond; s = s_true; else; s = s_false; end
end
