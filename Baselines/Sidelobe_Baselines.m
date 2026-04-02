% =========================================================================
% 文件功能：旁瓣抑制基线算法库
%           封装三种传统旁瓣抑制方案：Hamming窗、Taylor窗、ZF迫零法。
%           所有基线算法的输入输出接口与 PCSE_Filter.m 完全一致，
%           便于在 TestCase1 中进行公平对照测试。
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 输入参数（三种基线统一接口）：
%   y        [M×1] 复数，阵列接收快拍信号矢量
%   cfg      SystemConfig() 返回的全局参数结构体
%   method   字符串，指定基线方法：'hamming' | 'taylor' | 'zf'
%   varargin 可选参数（ZF方法需额外提供干扰方向）：
%            ZF: theta_interference_rad [Ng×1] 干扰（鬼影）方向 [rad]
%
% 输出参数：
%   baseline_out - 结构体，包含以下字段（与 PCSE_Filter 输出接口一致）：
%     .y_purified    [M×1] 复数，加窗/迫零处理后的等效信号矢量
%     .S_filtered    [Nscan×1] 归一化滤波后功率谱（线性）
%     .S_filtered_dB [Nscan×1] 滤波后功率谱 [dB]
%     .S_das         [Nscan×1] DAS 原始功率谱（线性，用于对比）
%     .S_das_dB      [Nscan×1] DAS 原始功率谱 [dB]
%     .theta_scan_deg [Nscan×1] 扫描角度 [deg]
%     .window_weights [M×1] 阵列权重向量（Hamming/Taylor为实数，ZF为复数）
%     .pslr_baseline_dB  标量，基线方法的 PSLR [dB]
%     .mainlobe_bw_deg   标量，基线方法的主瓣3dB宽度 [deg]
%     .pslr_das_dB   标量，DAS 基准 PSLR [dB]
%     .mainlobe_bw_das_deg 标量，DAS 基准主瓣宽度 [deg]
%     .method_name   字符串，当前基线方法名称
%
% 基线算法说明：
%   Hamming窗：w(m) = 0.54 - 0.46*cos(2π*m/(M-1))，典型PSLR约-43dB，主瓣展宽约50%
%   Taylor窗： 基于Chebyshev多项式设计，精确控制旁瓣电平（可设定-30dB目标）
%   ZF迫零法： 在已知干扰方向时，通过零空间投影置零特定方向的响应
%              代价：每置零一个方向消耗1个自由度，等效孔径M减少
% =========================================================================

function baseline_out = Sidelobe_Baselines(y, cfg, method, varargin)

% 参数校验
assert(iscolumn(y), 'Sidelobe_Baselines: y 必须为列向量 [M×1]');
assert(length(y) == cfg.M, 'Sidelobe_Baselines: y 维度与 cfg.M 不符');

M              = cfg.M;
m_vec          = (0:M-1)';
theta_scan_rad = cfg.das.theta_scan_rad;
theta_scan_deg = cfg.das.theta_scan_deg;
Nscan          = cfg.das.num_scan_pts;

% 构造阵列流形矩阵 [M×Nscan]
A_scan = exp(1j * pi * m_vec * sin(theta_scan_rad)');

% -------------------------------------------------------------------------
% 计算 DAS 基准（无加窗）
% -------------------------------------------------------------------------
das_out = abs(A_scan' * y).^2;           % [Nscan×1]
S_das   = das_out / max(das_out);        % 归一化
S_das_dB = 10 * log10(S_das + eps);

% -------------------------------------------------------------------------
% 根据 method 分支选择基线算法
% -------------------------------------------------------------------------
switch lower(method)

    % =====================================================================
    % 基线1：Hamming 窗加权
    %   设计原理：余弦型幅度加权，减小阵列孔径边缘权重以降低旁瓣
    %   优点：实现简单，旁瓣抑制约-43dB
    %   缺点：主瓣展宽约50%（主瓣面积增大），角分辨率损失显著
    % =====================================================================
    case 'hamming'
        % 生成 M 点 Hamming 窗权重（MATLAB内置，归一化到单位增益）
        w_raw    = hamming(M);                   % [M×1] 实数
        w_hamming = w_raw / sum(w_raw) * M;      % 归一化：保持波束形成增益

        % 加权接收信号（等效对阵列孔径施加幅度加权）
        y_weighted = y .* w_hamming;             % [M×1]

        % 加权后波束扫描功率谱
        S_raw    = abs(A_scan' * y_weighted).^2; % [Nscan×1]
        S_filt   = S_raw / max(S_raw);

        window_weights    = w_hamming;
        method_name       = 'Hamming窗';

    % =====================================================================
    % 基线2：Taylor 窗加权
    %   设计原理：Taylor窗基于Dolph-Chebyshev近似，
    %             在保证最大旁瓣电平不超过设定值的前提下最小化主瓣展宽
    %   参数：nbar（均匀旁瓣数）, SLL（旁瓣电平目标dB）
    %   注意：MATLAB Phased Array Toolbox 提供 taylorwin()
    % =====================================================================
    case 'taylor'
        nbar     = cfg.baseline.taylor_nbar;    % 均匀旁瓣数（默认4）
        sll_dB   = cfg.baseline.taylor_sll;     % 旁瓣电平目标（默认-30dB）

        % 生成 Taylor 窗（需 Phased Array System Toolbox）
        try
            w_raw = taylorwin(M, nbar, sll_dB);  % [M×1]
        catch
            % 若工具箱不可用，使用等效 Chebyshev 多项式近似手动实现
            w_raw = taylor_window_manual(M, nbar, sll_dB);
        end
        w_taylor = w_raw / sum(w_raw) * M;      % 归一化

        y_weighted = y .* w_taylor;
        S_raw    = abs(A_scan' * y_weighted).^2;
        S_filt   = S_raw / max(S_raw);

        window_weights    = w_taylor;
        method_name       = sprintf('Taylor窗(nbar=%d,SLL=%ddB)', nbar, sll_dB);

    % =====================================================================
    % 基线3：ZF 迫零法（零点强制，Zero-Forcing）
    %   设计原理：在已知干扰/鬼影方向 θ_g 的前提下，
    %             设计最优权矢量 w，使得在 θ_g 处的阵列响应精确置零，
    %             同时保持在目标方向 θ_t 处的最大增益。
    %   方法：投影矩阵法
    %         P_null = I - A_g(A_g^H A_g)^{-1} A_g^H
    %         其中 A_g 为干扰方向导向矢量矩阵
    %   代价：每置零1个方向消耗1个自由度（等效阵列孔径缩减）
    % =====================================================================
    case 'zf'
        % 提取干扰（鬼影）方向参数
        if isempty(varargin)
            error('ZF 基线：必须提供干扰方向参数 theta_interference_rad');
        end
        theta_interference_rad = varargin{1};   % [Ng×1]，鬼影峰方向 [rad]
        Ng = length(theta_interference_rad);

        % 自由度检查：干扰数量不能超过 M-1
        assert(Ng < M, 'ZF: 干扰方向数 (%d) 不得超过 M-1 (%d)', Ng, M-1);

        % 构造干扰方向导向矢量矩阵 A_g [M×Ng]
        A_g = exp(1j * pi * m_vec * sin(theta_interference_rad)');

        % 零空间投影矩阵（将阵列权值投影到干扰方向的零空间）
        % P_null = I_M - A_g (A_g^H A_g)^{-1} A_g^H
        P_null = eye(M) - A_g * ((A_g' * A_g) \ A_g');   % [M×M]

        % 对接收信号施加零空间投影（等效滤除干扰方向的贡献）
        y_projected = P_null * y;   % [M×1]

        % 投影后的波束扫描
        S_raw  = abs(A_scan' * y_projected).^2;
        S_filt = S_raw / max(S_raw);

        % ZF 等效权矢量（随目标方向变化；此处记录在 LoS 方向的等效权）
        window_weights = diag(P_null);     % 记录投影矩阵对角线作为权重参考
        method_name    = sprintf('ZF迫零(%d个零点)', Ng);

    otherwise
        error('Sidelobe_Baselines: 未知方法 "%s"，请选择 hamming/taylor/zf', method);
end

% -------------------------------------------------------------------------
% 计算公共性能指标（复用 PCSE_Filter 中相同的 PSLR/BW 计算逻辑）
% -------------------------------------------------------------------------
pslr_baseline_dB = compute_PSLR_baseline(S_filt, theta_scan_deg);
pslr_das_dB      = compute_PSLR_baseline(S_das,  theta_scan_deg);
mainlobe_bw_deg  = compute_mainlobe_BW_baseline(S_filt, theta_scan_deg);
mainlobe_bw_das_deg = compute_mainlobe_BW_baseline(S_das, theta_scan_deg);

% 主瓣宽度相对展宽
bw_change_pct = (mainlobe_bw_deg - mainlobe_bw_das_deg) / mainlobe_bw_das_deg * 100;

% -------------------------------------------------------------------------
% 封装输出（接口与 PCSE_Filter 一致）
% -------------------------------------------------------------------------
% 构造等效净化信号矢量：以滤波后的谱重构空间域信号（与PCSE保持接口一致）
delta_theta      = abs(theta_scan_rad(2) - theta_scan_rad(1));
amplitude_weight = sqrt(S_filt)';
y_purified       = A_scan * (amplitude_weight * delta_theta)';   % [M×1]
energy_in  = norm(y)^2;
energy_out = norm(y_purified)^2;
if energy_out > eps
    y_purified = y_purified * sqrt(energy_in / energy_out);
end

baseline_out.y_purified         = y_purified;
baseline_out.S_filtered         = S_filt;
baseline_out.S_filtered_dB      = 10 * log10(S_filt + eps);
baseline_out.S_das              = S_das;
baseline_out.S_das_dB           = S_das_dB;
baseline_out.theta_scan_deg     = theta_scan_deg;
baseline_out.window_weights     = window_weights;
baseline_out.pslr_baseline_dB   = pslr_baseline_dB;
baseline_out.mainlobe_bw_deg    = mainlobe_bw_deg;
baseline_out.pslr_das_dB        = pslr_das_dB;
baseline_out.mainlobe_bw_das_deg = mainlobe_bw_das_deg;
baseline_out.bw_change_pct      = bw_change_pct;
baseline_out.method_name        = method_name;

% -------------------------------------------------------------------------
% 打印基线性能摘要
% -------------------------------------------------------------------------
fprintf('[基线-%s] PSLR=%.2fdB（DAS基准=%.2fdB） | 主瓣宽度=%.2f°（展宽%.1f%%）\n', ...
    method_name, pslr_baseline_dB, pslr_das_dB, mainlobe_bw_deg, bw_change_pct);

end


% =========================================================================
% 辅助函数：Taylor 窗手动实现（当 Phased Array Toolbox 不可用时的降级方案）
%   基于 Dolph-Chebyshev 近似，生成旁瓣等波纹窗
%   参考：Harris, F.J. (1978). "On the Use of Windows for Harmonic Analysis
%         with the Discrete Fourier Transform"
% =========================================================================
function w = taylor_window_manual(M, nbar, sll_dB)
    % 将旁瓣电平转换为线性比值
    R     = 10^(-sll_dB / 20);   % 旁瓣电平线性比（|sll_dB|>0，R>1）
    A     = acosh(R) / pi;        % Dolph-Chebyshev 参数 A

    % Taylor 级数展开系数
    % 参考频率点 fm = m/M，m = ±1, ±2, ...±(nbar-1)
    F_n = zeros(1, nbar-1);
    for m = 1:nbar-1
        num_prod = 1;
        den_prod = 1;
        for i = 1:nbar-1
            if i ~= m
                num_prod = num_prod * (1 - m^2 / (A^2 + (i-0.5)^2));
                den_prod = den_prod * (1 - m^2 / i^2);
            end
        end
        F_n(m) = (-1)^(m+1) * num_prod / den_prod;
    end

    % 生成窗函数
    n = (0:M-1)';
    w = ones(M, 1);
    for m = 1:nbar-1
        w = w + 2 * F_n(m) * cos(2*pi*m*(n - (M-1)/2) / M);
    end
    w = w / max(w);   % 归一化
end


% =========================================================================
% 辅助函数：PSLR 计算（局部副本，保持模块独立性）
% =========================================================================
function pslr_dB = compute_PSLR_baseline(power_spec, theta_deg)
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
    sidelobe_region = [power_spec(1:max(1, left_idx-margin)); ...
                       power_spec(min(Nscan, right_idx+margin):end)];
    if isempty(sidelobe_region) || max(sidelobe_region) < eps
        pslr_dB = -60;
        return;
    end
    pslr_dB = 10 * log10(max(sidelobe_region) + eps);
end


% =========================================================================
% 辅助函数：主瓣3dB宽度计算（局部副本）
% =========================================================================
function bw_deg = compute_mainlobe_BW_baseline(power_spec, theta_deg)
    [~, main_peak_idx] = max(power_spec);
    half_power = 0.5;
    Nscan = length(power_spec);

    left_idx = main_peak_idx;
    while left_idx > 1 && power_spec(left_idx) > half_power
        left_idx = left_idx - 1;
    end
    if left_idx > 1
        t = (half_power - power_spec(left_idx+1)) / ...
            (power_spec(left_idx) - power_spec(left_idx+1) + eps);
        angle_left = theta_deg(left_idx+1) + t*(theta_deg(left_idx)-theta_deg(left_idx+1));
    else
        angle_left = theta_deg(1);
    end

    right_idx = main_peak_idx;
    while right_idx < Nscan && power_spec(right_idx) > half_power
        right_idx = right_idx + 1;
    end
    if right_idx < Nscan
        t = (half_power - power_spec(right_idx-1)) / ...
            (power_spec(right_idx) - power_spec(right_idx-1) + eps);
        angle_right = theta_deg(right_idx-1) + t*(theta_deg(right_idx)-theta_deg(right_idx-1));
    else
        angle_right = theta_deg(end);
    end

    bw_deg = abs(angle_right - angle_left);
end
