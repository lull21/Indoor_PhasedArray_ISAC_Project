% =========================================================================
% 文件功能：第一阶段验收脚本
%           运行 SystemConfig → SceneGenerator → ChannelGenerator 完整流程，
%           通过DAS波束扫描验证"旁瓣鬼影现象"，输出空间功率谱图（含鬼影标注）。
%           验收标准：空间功率谱中出现幅值 > 阈值γ 的虚假散射峰（Ghost Peaks）。
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% =========================================================================

clear; clc; close all;

% -------------------------------------------------------------------------
% 路径配置（将Config和Data_Generation加入MATLAB路径）
% -------------------------------------------------------------------------
project_root = fileparts(mfilename('D:\\桌面\\paper\\code\\Indoor_PhasedArray_ISAC_Project\\'));
addpath(fullfile(project_root, 'Config'));
addpath(fullfile(project_root, 'Data_Generation'));
addpath(fullfile(project_root, 'Metrics'));
addpath(fullfile(project_root, 'Visualization'));

% -------------------------------------------------------------------------
% Step 1: 加载全局配置
% -------------------------------------------------------------------------
cfg = SystemConfig();
fprintf('【配置中心】SystemConfig 加载完成，随机种子: %d\n', cfg.rng_seed);

% -------------------------------------------------------------------------
% Step 2: 室内场景建模
% -------------------------------------------------------------------------
scene = SceneGenerator(cfg);

% -------------------------------------------------------------------------
% Step 3: 生成多径信道信号（SNR = 20dB）
% -------------------------------------------------------------------------
snr_test_dB = 20;
[channel, das] = ChannelGenerator(cfg, scene, snr_test_dB);

% -------------------------------------------------------------------------
% Step 4: 验收检查 —— 鬼影峰数量验证
% -------------------------------------------------------------------------
fprintf('\n========== 【验收检查】旁瓣鬼影现象验证 ==========\n');
fprintf('检测门限γ：%.0f dB（归一化功率谱）\n', cfg.detect.gamma_norm_dB);
fprintf('真实多径AoA：');
fprintf('%.2f° ', channel.theta_true_deg);
fprintf('\n');
fprintf('检测到鬼影峰数量：%d 个\n', das.ghost_peaks.count);

if das.ghost_peaks.count > 0
    fprintf('✓ 验收通过：旁瓣鬼影现象已成功复现\n');
    fprintf('  鬼影峰位置：');
    fprintf('%.2f° ', das.ghost_peaks.locs_deg);
    fprintf('\n  鬼影峰功率：');
    fprintf('%.1f dB ', das.ghost_peaks.power_dB);
    fprintf('\n');
else
    fprintf('✗ 警告：未检测到鬼影峰，请检查场景参数或降低SNR\n');
end
fprintf('====================================================\n\n');

% -------------------------------------------------------------------------
% Step 5: 绘制空间功率谱（IEEE论文规范格式）
% -------------------------------------------------------------------------
figure('Name','Phase1 - DAS空间功率谱（旁瓣鬼影验证）', ...
       'Position',[100 100 800 500], 'Color','white');

% 主图：空间功率谱
plot(das.theta_scan_deg, das.power_spec_dB, 'b-', 'LineWidth', 1.5);
hold on; grid on;

% 标注检测门限线
yline(cfg.detect.gamma_norm_dB, 'k--', 'LineWidth', 1.2, ...
      'Label', sprintf('门限γ = %d dB', cfg.detect.gamma_norm_dB), ...
      'LabelHorizontalAlignment','right');

% 标注真实路径峰（绿色三角）
for l = 1:channel.L_paths
    [~, idx] = min(abs(das.theta_scan_deg - channel.theta_true_deg(l)));
    pk_val = das.power_spec_dB(idx);
    scatter(channel.theta_true_deg(l), pk_val, 80, 'g^', ...
            'filled', 'LineWidth', 1.5, 'DisplayName', '');
end
% 图例用代理点
scatter(NaN, NaN, 80, 'g^', 'filled', 'DisplayName', '真实多径 (Ground Truth)');

% 标注鬼影峰（红色叉）
if das.ghost_peaks.count > 0
    for k = 1:das.ghost_peaks.count
        [~, idx] = min(abs(das.theta_scan_deg - das.ghost_peaks.locs_deg(k)));
        scatter(das.ghost_peaks.locs_deg(k), das.power_spec_dB(idx), ...
                100, 'rx', 'LineWidth', 2.5, 'DisplayName', '');
    end
end
scatter(NaN, NaN, 100, 'rx', 'LineWidth', 2.5, 'DisplayName', '旁瓣鬼影 (Ghost Peak)');

% 添加文字标注
for l = 1:channel.L_paths
    [~, idx] = min(abs(das.theta_scan_deg - channel.theta_true_deg(l)));
    text(channel.theta_true_deg(l)+1, das.power_spec_dB(idx)+1, ...
         sprintf('θ_{%d}=%.1f°', l, channel.theta_true_deg(l)), ...
         'FontSize', 8, 'Color', [0 0.5 0]);
end
for k = 1:das.ghost_peaks.count
    [~, idx] = min(abs(das.theta_scan_deg - das.ghost_peaks.locs_deg(k)));
    text(das.ghost_peaks.locs_deg(k)+1, das.power_spec_dB(idx)+1, ...
         sprintf('Ghost\n%.1f°', das.ghost_peaks.locs_deg(k)), ...
         'FontSize', 8, 'Color', [0.8 0 0]);
end

% 图形美化（IEEE规范）
xlabel('到达角 θ (deg)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('归一化功率谱 S(θ) (dB)', 'FontSize', 12, 'FontWeight', 'bold');
title({'16元ULA DAS波束扫描空间功率谱', ...
       sprintf('(SNR=%.0fdB, M=%d, fc=%.0fGHz, 鬼影峰数=%d)', ...
               snr_test_dB, cfg.M, cfg.fc/1e9, das.ghost_peaks.count)}, ...
      'FontSize', 11);
legend('DAS功率谱', '真实多径 (Ground Truth)', '旁瓣鬼影 (Ghost Peak)', ...
       'Location', 'northeast', 'FontSize', 9);
xlim([-90, 90]);
ylim([-45, 5]);
xticks(-90:15:90);
set(gca, 'FontSize', 10, 'LineWidth', 1.0);
box on;

fprintf('空间功率谱图绘制完成。\n');
fprintf('【阶段1输出】channel 和 das 结构体已生成，可供后续模块使用。\n');
