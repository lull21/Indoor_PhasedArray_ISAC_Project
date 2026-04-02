% =========================================================================
% 文件功能：多径估计性能指标计算模块
%           计算角度 RMSE、成功解析概率，支撑 TestCase2/3/4 的量化评估。
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 函数列表：
%   compute_aoa_rmse     —— 单次实验角度 RMSE（匈牙利匹配）
%   compute_resolution_prob —— 多次蒙特卡洛成功解析概率
%   compute_crb_aoa      —— 克拉美-罗界（CRB）理论下界
% =========================================================================

% =========================================================================
% 函数1：compute_aoa_rmse —— 单次实验 AoA RMSE
%   使用最优匈牙利分配（Hungarian matching）解决估计值与真值的排列对齐问题
%
%   输入：
%     theta_est_rad  [L_est×1] 估计 AoA [rad]
%     theta_true_rad [L×1]    真实 AoA [rad]（地面真值）
%     cfg            SystemConfig 结构体
%   输出：
%     rmse_rad  标量，RMSE [rad]
%     rmse_deg  标量，RMSE [deg]
%     matched_pairs [min(L,L_est)×2] 匹配对矩阵（[真值索引, 估计索引]）
% =========================================================================
function [rmse_rad, rmse_deg, matched_pairs] = compute_aoa_rmse(theta_est_rad, theta_true_rad, cfg)

L_true = length(theta_true_rad);
L_est  = length(theta_est_rad);
L_min  = min(L_true, L_est);

% 构造代价矩阵（L_true × L_est）：各真值-估计对的角度误差平方
cost_matrix = zeros(L_true, L_est);
for i = 1:L_true
    for j = 1:L_est
        cost_matrix(i,j) = (theta_true_rad(i) - theta_est_rad(j))^2;
    end
end

% 匈牙利算法（最优分配）
% MATLAB 内置 matchpairs (R2021b+) 或使用简化贪婪匹配
try
    % 尝试 matchpairs（需 R2021b+）
    [assignment, ~] = matchpairs(cost_matrix, 1e6);   % 代价矩阵，不匹配代价
    matched_pairs = assignment;
catch
    % 降级：逐步贪婪匹配
    matched_pairs = zeros(L_min, 2);
    avail_est = true(1, L_est);
    for i = 1:L_min
        cost_row = cost_matrix(i, :);
        cost_row(~avail_est) = Inf;
        [~, best_j] = min(cost_row);
        matched_pairs(i,:) = [i, best_j];
        avail_est(best_j) = false;
    end
end

% 计算匹配对的 RMSE
n_match = size(matched_pairs, 1);
sq_errors = zeros(n_match, 1);
for k = 1:n_match
    i = matched_pairs(k,1);   % 真值索引
    j = matched_pairs(k,2);   % 估计索引
    sq_errors(k) = (theta_true_rad(i) - theta_est_rad(j))^2;
end

rmse_rad = sqrt(mean(sq_errors));
rmse_deg = rad2deg(rmse_rad);

end


% =========================================================================
% 函数2：compute_resolution_prob —— 成功解析概率（超分辨验收核心指标）
%   判据：估计的两条路径 AoA 都在真值的 angle_tol 范围内，视为成功解析
%   应用于 TestCase4（角度间隔从 1.2 到 0.4 倍瑞利限的分辨率测试）
%
%   输入：
%     theta_est_deg_trials  [L×N_trial] 每次蒙特卡洛的估计 AoA [deg]
%     theta_true_deg        [L×1] 真实 AoA [deg]
%     cfg                   SystemConfig 结构体
%   输出：
%     prob  标量，成功解析概率 [0,1]
% =========================================================================
function prob = compute_resolution_prob(theta_est_deg_trials, theta_true_deg, cfg)

N_trial   = size(theta_est_deg_trials, 2);
tol_deg   = cfg.metrics.angle_tolerance_deg;   % 角度匹配容差（默认1°）
L         = length(theta_true_deg);
success   = 0;

for n = 1:N_trial
    theta_est_n = theta_est_deg_trials(:, n);
    all_matched = true;

    for l = 1:L
        % 检查真值 θ_l 是否有对应的估计值在容差范围内
        min_err = min(abs(theta_est_n - theta_true_deg(l)));
        if min_err > tol_deg
            all_matched = false;
            break;
        end
    end

    if all_matched
        success = success + 1;
    end
end

prob = success / N_trial;

end


% =========================================================================
% 函数3：compute_crb_aoa —— 单信源 AoA 估计的克拉美-罗界
%   CRB(θ) = σ²_n / (2 * SNR * ||∂a(θ)/∂θ||² - ||∂a(θ)/∂θ||² * 2/M² ...)
%   简化版（单信源，M元ULA，单快拍）：
%   CRB(θ) = 6 / (π²·cos²θ · (M²-1) · M · SNR)  [rad²]
%   参考：Stoica & Nehorai (1990)
%
%   输入：
%     theta_rad  标量，信源方向 [rad]
%     snr_lin    标量，信噪比（线性）
%     M          标量，阵元数
%   输出：
%     crb_rad    标量，CRB [rad²]
%     crb_std_deg  标量，CRB 标准差（√CRB）[deg]，用于与RMSE对比
% =========================================================================
function [crb_rad, crb_std_deg] = compute_crb_aoa(theta_rad, snr_lin, M)

% ULA AoA 估计 CRB（单快拍，单信源，Stoica-Nehorai 公式）
% CRB = 6 / (π² · cos²(θ) · (M²-1) · M · SNR)  [rad²]
cos2_theta = cos(theta_rad)^2;
crb_rad    = 6 / (pi^2 * cos2_theta * (M^2 - 1) * M * snr_lin + eps);
crb_std_deg = rad2deg(sqrt(crb_rad));

end
