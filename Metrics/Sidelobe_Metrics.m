% =========================================================================
% 文件功能：旁瓣抑制性能指标计算模块
%           计算论文定义的旁瓣量化指标：PSLR（峰值旁瓣比）和 GSR（鬼影剔除率）。
%           为 TestCase1 提供标准化指标计算接口。
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 函数1：compute_sidelobe_metrics —— 计算单次实验的完整旁瓣指标
% 函数2：compute_GSR              —— 计算鬼影剔除率 GSR
% 函数3：compute_PSLR             —— 计算峰值旁瓣比 PSLR（供外部调用）
% =========================================================================

% =========================================================================
% 主函数：Sidelobe_Metrics/compute_sidelobe_metrics
%   输入：
%     power_spec  [Nscan×1] 归一化功率谱（线性）
%     theta_scan_deg [Nscan×1] 扫描角度 [deg]
%     theta_true_deg [L×1]   真实路径 AoA [deg]（地面真值）
%     cfg         SystemConfig 结构体
%   输出：
%     metrics     结构体，包含 PSLR、GSR、主瓣宽度等字段
% =========================================================================
function metrics = Sidelobe_Metrics(power_spec, theta_scan_deg, theta_true_deg, cfg)

gamma_lin      = cfg.detect.gamma_norm;              % 检测门限（线性）
angle_tol_deg  = cfg.metrics.angle_tolerance_deg;    % 角度匹配容差 [deg]

% -------------------------------------------------------------------------
% 1. 峰值旁瓣比 PSLR
% -------------------------------------------------------------------------
metrics.pslr_dB = compute_PSLR(power_spec, theta_scan_deg);

% -------------------------------------------------------------------------
% 2. 主瓣3dB宽度
% -------------------------------------------------------------------------
metrics.mainlobe_bw_deg = compute_mainlobe_BW(power_spec, theta_scan_deg);

% -------------------------------------------------------------------------
% 3. 峰值检测（用于 GSR 计算）
% -------------------------------------------------------------------------
[pks, locs] = findpeaks(power_spec, ...
    'MinPeakHeight',   gamma_lin, ...
    'MinPeakDistance', 4);

L_true   = length(theta_true_deg);
n_true_detected  = 0;    % 被正确检测到的真实路径数
n_ghost_detected = 0;    % 检测到的鬼影峰数
ghost_angles = [];
ghost_powers = [];

for k = 1:length(locs)
    peak_angle = theta_scan_deg(locs(k));
    is_true    = false;
    for l = 1:L_true
        if abs(peak_angle - theta_true_deg(l)) <= angle_tol_deg
            is_true = true;
            n_true_detected = n_true_detected + 1;
            break;
        end
    end
    if ~is_true
        n_ghost_detected = n_ghost_detected + 1;
        ghost_angles(end+1) = peak_angle;
        ghost_powers(end+1) = 10*log10(pks(k) + eps);
    end
end

metrics.n_peaks_total    = length(locs);
metrics.n_true_detected  = n_true_detected;
metrics.n_ghost_detected = n_ghost_detected;
metrics.ghost_angles_deg = ghost_angles;
metrics.ghost_powers_dB  = ghost_powers;

% -------------------------------------------------------------------------
% 4. 鬼影剔除率 GSR（Ghost Suppression Rate）
%    GSR = 1 - (滤波后鬼影数 / DAS原始鬼影数)
%    此处返回当前方法检测到的鬼影数，GSR 的完整计算需在 TestCase 中比较
% -------------------------------------------------------------------------
metrics.ghost_count    = n_ghost_detected;

% 虚警率 FAR = n_ghost / (总检测峰数)
if metrics.n_peaks_total > 0
    metrics.far = n_ghost_detected / metrics.n_peaks_total;
else
    metrics.far = 0;
end

end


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


% =========================================================================
% 函数3：compute_PSLR（供 PCSE_Filter 等外部模块调用）
%   与 PCSE_Filter 内部辅助函数逻辑完全一致，提供独立可调用版本
% =========================================================================
function pslr_dB = compute_PSLR(power_spec, theta_deg)
    [~, main_peak_idx] = max(power_spec);
    half_power = 0.5;
    Nscan = length(power_spec);
    left_idx = main_peak_idx;
    while left_idx > 1 && power_spec(left_idx) > half_power
        left_idx = left_idx - 1;
    end
    right_idx = main_peak_idx;
    while right_idx < Nscan && power_spec(right_idx) > half_power
        right_idx = right_idx + 1;
    end
    margin = max(3, round((right_idx - left_idx) * 0.5));
    sl = [power_spec(1:max(1,left_idx-margin)); power_spec(min(Nscan,right_idx+margin):end)];
    if isempty(sl) || max(sl) < eps
        pslr_dB = -60; return;
    end
    pslr_dB = 10 * log10(max(sl) + eps);
end


% =========================================================================
% 函数4：compute_mainlobe_BW（内部辅助）
% =========================================================================
function bw_deg = compute_mainlobe_BW(power_spec, theta_deg)
    [~, main_peak_idx] = max(power_spec);
    half_power = 0.5;
    Nscan = length(power_spec);
    left_idx = main_peak_idx;
    while left_idx > 1 && power_spec(left_idx) > half_power; left_idx = left_idx - 1; end
    if left_idx > 1
        t = (half_power - power_spec(left_idx+1)) / (power_spec(left_idx) - power_spec(left_idx+1) + eps);
        al = theta_deg(left_idx+1) + t*(theta_deg(left_idx)-theta_deg(left_idx+1));
    else; al = theta_deg(1); end
    right_idx = main_peak_idx;
    while right_idx < Nscan && power_spec(right_idx) > half_power; right_idx = right_idx + 1; end
    if right_idx < Nscan
        t = (half_power - power_spec(right_idx-1)) / (power_spec(right_idx) - power_spec(right_idx-1) + eps);
        ar = theta_deg(right_idx-1) + t*(theta_deg(right_idx)-theta_deg(right_idx-1));
    else; ar = theta_deg(end); end
    bw_deg = abs(ar - al);
end
