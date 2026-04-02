% =========================================================================
% 文件功能：多径分离基线算法库
%           封装两种传统多径分离方案：MUSIC 子空间法、OMP 网格基压缩感知。
%           输入输出接口与 GANS_ADMM_Solver.m 完全一致，支持公平对照测试。
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 函数签名：
%   baseline_out = Resolution_Baselines(y, cfg, method, L_est)
%
% 输入参数：
%   y        [M×1] 复数，接收快拍信号矢量
%   cfg      SystemConfig() 返回的全局参数结构体
%   method   字符串：'music' | 'omp'
%   L_est    标量（可选），预估路径数，默认从 cfg 读取
%
% 输出参数（与 GANS_ADMM_Solver 接口一致）：
%   baseline_out - 结构体：
%     .theta_est_rad   [L×1] 估计 AoA [rad]
%     .theta_est_deg   [L×1] 估计 AoA [deg]
%     .alpha_est       [L×1] 复数，估计路径复增益
%     .L_detected      标量，检测到的路径数
%     .spectrum        [Nscan×1] 空间谱（MUSIC伪谱 或 OMP残差功率）
%     .spectrum_dB     [Nscan×1] 空间谱 [dB]
%     .theta_scan_deg  [Nscan×1] 扫描角度 [deg]
%     .admm_iters      标量，设为 NaN（基线无ADMM）
%     .solve_time_s    标量，求解耗时 [s]
%     .method_name     字符串
%
% 基线说明：
%   MUSIC：利用信号/噪声子空间正交性构建伪谱，子空间维度划分依赖 L_est
%          理论分辨限 = 瑞利限，密集多径（角间距<瑞利限）时性能急剧退化
%   OMP：  在 1° 步长离散网格上贪婪匹配，每次迭代选取最大投影列
%          基不匹配误差：当真实角度落在网格间时，估计值被强制对齐到最近网格点
% =========================================================================

function baseline_out = Resolution_Baselines(y, cfg, method, L_est)

% 可选参数处理
if nargin < 4 || isempty(L_est)
    L_est = cfg.channel.L_paths;
end

assert(iscolumn(y), 'Resolution_Baselines: y 必须为列向量 [M×1]');
assert(length(y) == cfg.M, 'Resolution_Baselines: y 维度与 cfg.M 不符');

M              = cfg.M;
m_vec          = (0:M-1)';
theta_scan_rad = cfg.das.theta_scan_rad;
theta_scan_deg = cfg.das.theta_scan_deg;
Nscan          = cfg.das.num_scan_pts;
A_scan         = exp(1j * pi * m_vec * sin(theta_scan_rad)');  % [M×Nscan]

t_start = tic;

switch lower(method)

    % =====================================================================
    % 基线1：MUSIC（Multiple Signal Classification）
    %   核心：信号子空间与噪声子空间正交 → 真实 AoA 处伪谱趋于无穷
    %   步骤：① 构造协方差矩阵 R̂ = y·y^H（单快拍版本）
    %         ② 特征值分解，前 L 个特征向量 → 信号子空间 Es
    %         ③ 噪声子空间 En = 正交补
    %         ④ MUSIC伪谱 P(θ) = 1 / ||En^H · a(θ)||²
    %         ⑤ 峰值检测提取 L 个 AoA 估计
    % =====================================================================
    case 'music'
        % 单快拍协方差矩阵（秩1，需正则化才能分解）
        % 实际仿真中使用过采样近似：对 Ns 次快拍取样本协方差
        % 此处使用单快拍+向量外积，加载量 diagonal loading
        R_hat = y * y';                          % [M×M]，秩1外积
        delta_load = real(trace(R_hat)) / M * 0.01;  % 对角加载量（1%）
        R_hat = R_hat + delta_load * eye(M);     % 正则化，使特征值可分

        % 特征值分解（按降序）
        [Eigvec, Eigval_diag] = eig(R_hat);
        eigvals = real(diag(Eigval_diag));
        [~, sort_idx] = sort(eigvals, 'descend');
        Eigvec_sorted = Eigvec(:, sort_idx);

        % 划分信号/噪声子空间
        % 噪声子空间：特征值最小的 (M - L_est) 个特征向量
        En = Eigvec_sorted(:, L_est+1:end);      % [M×(M-L)] 噪声子空间

        % MUSIC 伪谱
        spectrum = zeros(Nscan, 1);
        for k = 1:Nscan
            a_k = A_scan(:, k);                  % [M×1] 扫描导向矢量
            En_proj = En' * a_k;                 % 噪声子空间投影
            spectrum(k) = 1 / (real(En_proj' * En_proj) + eps);
        end

        % 归一化
        spectrum     = spectrum / max(spectrum);
        spectrum_dB  = 10 * log10(spectrum + eps);
        method_name  = 'MUSIC';

        % 峰值检测提取 L_est 个 AoA
        theta_est_rad = peaks_to_angles(spectrum, theta_scan_rad, L_est);

    % =====================================================================
    % 基线2：OMP（Orthogonal Matching Pursuit，1°步长网格基）
    %   核心痛点：网格步长 1°，基不匹配误差最大可达 0.5°
    %   步骤：① 在 cfg.baseline.omp_grid_deg 步长网格上构造字典矩阵 D
    %         ② 初始化残差 r = y
    %         ③ 贪婪迭代 L_est 次：选最大相关列，更新支撑集，投影更新残差
    %         ④ 最终 LS 求解整个支撑集上的系数
    % =====================================================================
    case 'omp'
        % 构造 OMP 字典矩阵（1° 步长，范围与 DAS 扫描范围一致）
        omp_grid_deg = cfg.baseline.omp_grid_deg;   % 1°
        theta_omp_deg = (cfg.das.scan_range_deg(1) : omp_grid_deg : ...
                         cfg.das.scan_range_deg(2))';
        theta_omp_rad = deg2rad(theta_omp_deg);
        N_grid = length(theta_omp_rad);

        % 字典矩阵 D [M×N_grid]，每列为一个网格点的导向矢量
        D = exp(1j * pi * m_vec * sin(theta_omp_rad)');   % [M×N_grid]

        % 列归一化（OMP 标准要求字典列为单位向量）
        D_norm = D ./ vecnorm(D, 2, 1);   % [M×N_grid]

        % OMP 贪婪迭代
        r = y;                             % 残差，初始化为 y
        support = zeros(1, L_est);        % 支撑集（选中的网格点索引）
        A_selected = zeros(M, L_est);     % 选中列组成的子矩阵

        omp_residual_power = zeros(N_grid, 1);   % 记录各网格点的残差相关功率

        for iter = 1:L_est
            % 计算残差与字典各列的相关（内积模平方）
            correlations = abs(D_norm' * r).^2;  % [N_grid×1]

            % 选取最大相关的列（贪婪准则）
            [~, max_idx] = max(correlations);

            % 更新支撑集和子矩阵
            support(iter) = max_idx;
            A_selected(:, iter) = D(:, max_idx);   % 使用原始（未归一化）列

            % 最小二乘投影：更新系数估计
            % 解 min ||y - A_sel * c||² → c = pinv(A_sel) * y
            A_sel_iter = A_selected(:, 1:iter);
            c_est = (A_sel_iter' * A_sel_iter) \ (A_sel_iter' * y);

            % 更新残差
            r = y - A_sel_iter * c_est;
        end

        % 提取估计 AoA（支撑集对应的网格角度）
        theta_est_rad = theta_omp_rad(support);  % [L_est×1]，网格对齐，存在基不匹配

        % 最终 LS 系数（完整支撑集）
        alpha_est_omp = (A_selected' * A_selected) \ (A_selected' * y);

        % 生成 OMP 功率谱（显示各网格点的相关功率，用于可视化）
        spectrum_omp = abs(D_norm' * y).^2;  % [N_grid×1]
        % 插值到 DAS 扫描网格（用于统一绘图）
        spectrum = interp1(theta_omp_deg, spectrum_omp, theta_scan_deg, 'linear', 0);
        spectrum = spectrum / max(spectrum + eps);
        spectrum_dB = 10 * log10(spectrum + eps);
        method_name  = sprintf('OMP(网格%.1f°)', omp_grid_deg);

    otherwise
        error('Resolution_Baselines: 未知方法 "%s"，请选择 music/omp', method);
end

solve_time = toc(t_start);

% -------------------------------------------------------------------------
% 公共后处理：最小二乘细化复增益
% -------------------------------------------------------------------------
A_est = exp(1j * pi * m_vec * sin(theta_est_rad)');   % [M×L_est]
lambda_ls = 1e-6 * norm(A_est)^2;
if strcmp(lower(method), 'omp')
    alpha_est = alpha_est_omp;  % OMP 已有 LS 估计，直接使用
else
    alpha_est = (A_est' * A_est + lambda_ls * eye(L_est)) \ (A_est' * y);
end

% -------------------------------------------------------------------------
% 封装输出（与 GANS 接口一致）
% -------------------------------------------------------------------------
baseline_out.theta_est_rad  = theta_est_rad;
baseline_out.theta_est_deg  = rad2deg(theta_est_rad);
baseline_out.alpha_est      = alpha_est;
baseline_out.L_detected     = L_est;
baseline_out.spectrum       = spectrum;
baseline_out.spectrum_dB    = spectrum_dB;
baseline_out.theta_scan_deg = theta_scan_deg;
baseline_out.admm_iters     = NaN;   % 基线无ADMM，填NaN
baseline_out.solve_time_s   = solve_time;
baseline_out.method_name    = method_name;

fprintf('[基线-%s] 估计完成 | 耗时=%.3fs | AoA：', method_name, solve_time);
fprintf('%.2f° ', rad2deg(theta_est_rad)); fprintf('\n');

end


% =========================================================================
% 辅助函数：从谱中提取 L 个最大峰对应的角度
% =========================================================================
function theta_est = peaks_to_angles(spectrum, theta_rad, L)
    [pks, locs] = findpeaks(spectrum, 'MinPeakDistance', 3, 'SortStr', 'descend');
    if length(locs) >= L
        theta_est = theta_rad(locs(1:L));
    else
        % 峰不足 L 个时，补充全局最大值位置
        [~, sort_idx] = sort(spectrum, 'descend');
        theta_est = theta_rad(sort_idx(1:L));
    end
    theta_est = sort(theta_est);   % 按角度升序排列
end
