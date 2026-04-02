% =========================================================================
% 文件功能：相位相干旁瓣抑制（PCSE）核心算法模块
%           实现论文 Section III-B 定义的相位相干滤波器。
%           核心思想：利用真实信源经导向矢量补偿后各阵元相位高度一致的特性，
%           构造相位相干因子（PCF）作为非线性空间滤波掩模，
%           在不展宽主瓣的前提下将旁瓣鬼影能量抑制 ≥20dB。
%           输出的净化信号矢量 ỹ 维度与输入 y 完全一致，作为 GANS 模块的输入。
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 输入参数：
%   y        [M×1] 复数，阵列接收快拍信号矢量（来自 ChannelGenerator）
%   cfg      SystemConfig() 返回的全局参数结构体
%   sigma    标量（可选），PCF 灵敏度系数 σ ≥ 1，默认值为 4
%            σ 越大，对相位非相干旁瓣的抑制越强，但对噪声也越敏感
%
% 输出参数：
%   pcse_out - 结构体，包含以下字段：
%     .y_purified    [M×1] 复数，PCSE 净化后的信号矢量 ỹ（论文公式3.4）
%     .pcf_spectrum  [Nscan×1] 实数，各扫描角度上的 PCF 值（论文公式3.2）
%     .S_das         [Nscan×1] 实数，归一化 DAS 原始功率谱（线性）
%     .S_pcse        [Nscan×1] 实数，PCSE 增强后归一化功率谱（线性）
%     .S_das_dB      [Nscan×1] 实数，DAS 功率谱 [dB]
%     .S_pcse_dB     [Nscan×1] 实数，PCSE 功率谱 [dB]
%     .theta_scan_deg [Nscan×1] 扫描角度序列 [deg]
%     .sigma_used    标量，实际使用的灵敏度系数 σ
%     .pslr_das_dB   标量，DAS 峰值旁瓣比 PSLR [dB]（用于基线对比）
%     .pslr_pcse_dB  标量，PCSE 峰值旁瓣比 PSLR [dB]
%     .mainlobe_bw_das_deg   标量，DAS 主瓣3dB宽度 [deg]
%     .mainlobe_bw_pcse_deg  标量，PCSE 主瓣3dB宽度 [deg]
%     .ghost_suppression_dB  [1×Ng] PCSE 对各鬼影峰的抑制量 [dB]
%
% 论文公式对应：
%   公式(3.1)：导向矢量补偿 ỹ_m(θ) = y_m · exp(-jπ(m-1)sinθ)
%   公式(3.2)：相位相干因子 PCF(θ) = |1/M Σ ỹ_m/|ỹ_m||^σ
%   公式(3.3)：增强谱 S_PCSE(θ) = S(θ) · PCF(θ)
%   公式(3.4)：空间域信号重构 ỹ_m = ∫ √S_PCSE(θ) · e^{jπ(m-1)sinθ} dθ
%
% 核心步骤：
%   Step 1: 构建扫描角度网格，预计算 sin(θ) 查找表
%   Step 2: 逐角计算导向补偿信号 ỹ_m(θ)（公式3.1）
%   Step 3: 提取单位相位矢量，计算 PCF(θ)（公式3.2）
%   Step 4: 计算 DAS 原始功率谱 S(θ)
%   Step 5: 构造 PCSE 增强功率谱 S_PCSE(θ)（公式3.3）
%   Step 6: 信号重构（公式3.4的离散近似积分）
%   Step 7: 计算 PSLR、主瓣宽度等性能指标
% =========================================================================

function pcse_out = PCSE_Filter(y, cfg, sigma)

% -------------------------------------------------------------------------
% 可选参数默认值
% -------------------------------------------------------------------------
if nargin < 3 || isempty(sigma)
    sigma = cfg.pcse.sensitivity_sigma;   % 从配置读取，后面需确认键名
    % 防御性处理：若配置中未定义该字段，使用默认值4
    if ~isfield(cfg.pcse, 'sensitivity_sigma')
        sigma = 4;
    end
end

% 参数校验
assert(iscolumn(y), 'PCSE_Filter: 输入 y 必须为列向量 [M×1]');
assert(length(y) == cfg.M, 'PCSE_Filter: y 维度 (%d) 与 cfg.M (%d) 不符', length(y), cfg.M);
assert(sigma >= 1, 'PCSE_Filter: 灵敏度系数 σ 必须 ≥ 1');

M          = cfg.M;                         % 阵元数 = 16
m_vec      = (0:M-1)';                      % 阵元索引 [0,1,...,M-1]（公式从m=1起，此处索引修正见Step2）
theta_scan_rad = cfg.das.theta_scan_rad;    % 扫描角度 [rad]，来自配置中心
theta_scan_deg = cfg.das.theta_scan_deg;    % 扫描角度 [deg]
Nscan      = cfg.das.num_scan_pts;          % 扫描点数

% -------------------------------------------------------------------------
% Step 1: 预计算 sin(θ) 查找表，向量化加速
% -------------------------------------------------------------------------
sin_theta = sin(theta_scan_rad);            % [Nscan×1] 预计算，避免循环内重复调用

% 构造阵列流形矩阵 A_scan [M×Nscan]
% A_scan(:,k) = a(θ_k) = exp(jπ·m·sinθ_k)，m = 0,...,M-1
% 注意：论文公式(2.2)阵元索引从0到M-1（exp(jπ(m-1)sinθ)，m=1,...,M，与此处等价）
A_scan = exp(1j * pi * m_vec * sin_theta');   % [M×Nscan]，外积广播

% -------------------------------------------------------------------------
% Step 2: 导向矢量补偿 —— 计算各扫描角度的补偿信号矩阵
%         公式(3.1)：ỹ_m(θ) = y_m · exp(-jπ(m-1)sinθ)
%         矩阵形式：Y_comp(:,k) = y .* conj(A_scan(:,k))
%         Y_comp [M×Nscan]，第k列为扫描角θ_k对应的补偿信号
% -------------------------------------------------------------------------
% 向量化计算：对所有扫描角度同时进行补偿
Y_comp = y .* conj(A_scan);    % [M×Nscan]，逐列补偿（Hadamard积广播）

% -------------------------------------------------------------------------
% Step 3: 计算相位相干因子 PCF(θ)
%         公式(3.2)：PCF(θ) = |1/M · Σ_m ỹ_m(θ)/|ỹ_m(θ)| |^σ
%         步骤：先归一化幅度（提取单位相位矢量），再对M个阵元求和取模
% -------------------------------------------------------------------------
% 3a: 幅度归一化（提取单位相位矢量），加 eps 防止除零
Y_comp_norm = Y_comp ./ (abs(Y_comp) + eps);   % [M×Nscan]，单位模

% 3b: 对M个阵元求向量和（列方向均值），结果为 [1×Nscan]
phase_vector_sum = mean(Y_comp_norm, 1);        % [1×Nscan]

% 3c: 取模并施加 σ 次幂
% |相位矢量和|∈[0,1]：完全相干→1，完全非相干→≈0
pcf_spectrum = (abs(phase_vector_sum).^sigma)'; % [Nscan×1]，转为列向量

% -------------------------------------------------------------------------
% Step 4: 计算 DAS 原始功率谱 S(θ)
%         S(θ) = |a^H(θ) · y|² = |Σ_m ỹ_m(θ)|²（补偿后求和等价于波束形成）
%         向量化：S_vec = sum(Y_comp,1)，再取模平方
% -------------------------------------------------------------------------
das_bf_output = sum(Y_comp, 1);                 % [1×Nscan]，波束形成输出（复数）
S_das_raw     = abs(das_bf_output).^2;          % [1×Nscan]，功率谱（未归一化）
S_das         = (S_das_raw / max(S_das_raw))';  % [Nscan×1]，归一化到[0,1]

% -------------------------------------------------------------------------
% Step 5: PCSE 增强功率谱（公式3.3）
%         S_PCSE(θ) = S(θ) · PCF(θ)
%         PCF 作为逐点非线性权重，压制相位非相干的旁瓣能量
% -------------------------------------------------------------------------
S_pcse_raw = S_das .* pcf_spectrum;             % [Nscan×1]，逐点相乘
S_pcse     = S_pcse_raw / max(S_pcse_raw);      % [Nscan×1]，重新归一化

% 转换为 dB（+eps 防止 log(0)）
S_das_dB  = 10 * log10(S_das  + eps);
S_pcse_dB = 10 * log10(S_pcse + eps);

% -------------------------------------------------------------------------
% Step 6: 净化信号重构（公式3.4的离散近似积分）
%         ỹ_m = ∫ √S_PCSE(θ) · e^{jπ(m-1)sinθ} dθ
%         离散近似：ỹ_m = Σ_k √S_PCSE(θ_k) · A_scan(m,k) · Δθ
%
%         物理含义：以 PCSE 增强谱的平方根作为角域幅度权重，
%         通过逆阵列流形变换将角域信息映射回阵元域，
%         重构的 ỹ 已剔除鬼影旁瓣的相干贡献，保留真实路径成分。
% -------------------------------------------------------------------------
% 角度步长（积分权重）[rad]，用于数值积分归一化
% 扫描步长从配置中心读取（均匀网格）
delta_theta = abs(theta_scan_rad(2) - theta_scan_rad(1));   % [rad]，积分步长

% 角域幅度权重：√S_PCSE(θ_k)，shape [1×Nscan]
amplitude_weight = sqrt(S_pcse)';    % [1×Nscan]

% 逆变换积分：ỹ_m = A_scan * (amplitude_weight .* delta_theta)'
% A_scan [M×Nscan]，逐列加权求和
y_purified = A_scan * (amplitude_weight * delta_theta)';    % [M×1]

% 幅度归一化：使净化信号与输入信号能量匹配（保持量纲一致）
% 以输入信号总能量为基准重新缩放
energy_in  = norm(y)^2;
energy_out = norm(y_purified)^2;
if energy_out > eps
    y_purified = y_purified * sqrt(energy_in / energy_out);
end

% -------------------------------------------------------------------------
% Step 7: 计算性能指标
% -------------------------------------------------------------------------
% 7a: 峰值旁瓣比 PSLR（Peak Sidelobe Level Ratio）
%     PSLR = 最大旁瓣峰值 / 主瓣峰值（dB）
pcse_out.pslr_das_dB  = compute_PSLR(S_das,  theta_scan_deg);
pcse_out.pslr_pcse_dB = compute_PSLR(S_pcse, theta_scan_deg);

% 7b: 主瓣3dB宽度（验收标准：PCSE主瓣宽度与DAS偏差 < 1%）
pcse_out.mainlobe_bw_das_deg  = compute_mainlobe_BW(S_das,  theta_scan_deg);
pcse_out.mainlobe_bw_pcse_deg = compute_mainlobe_BW(S_pcse, theta_scan_deg);

% 7c: 主瓣宽度相对变化（验收检查）
bw_change_pct = abs(pcse_out.mainlobe_bw_pcse_deg - pcse_out.mainlobe_bw_das_deg) ...
                / pcse_out.mainlobe_bw_das_deg * 100;

% 7d: PSLR 额外抑制量（验收标准：≥20dB）
pslr_improvement_dB = pcse_out.pslr_das_dB - pcse_out.pslr_pcse_dB;

% -------------------------------------------------------------------------
% Step 8: 封装输出结构体
% -------------------------------------------------------------------------
pcse_out.y_purified       = y_purified;
pcse_out.pcf_spectrum     = pcf_spectrum;
pcse_out.S_das            = S_das;
pcse_out.S_pcse           = S_pcse;
pcse_out.S_das_dB         = S_das_dB;
pcse_out.S_pcse_dB        = S_pcse_dB;
pcse_out.theta_scan_deg   = theta_scan_deg;
pcse_out.sigma_used       = sigma;
pcse_out.bw_change_pct    = bw_change_pct;
pcse_out.pslr_improvement_dB = pslr_improvement_dB;

% 初始化鬼影抑制字段（由外部TestCase填充具体峰位信息）
pcse_out.ghost_suppression_dB = [];

% -------------------------------------------------------------------------
% Step 9: 打印性能摘要
% -------------------------------------------------------------------------
fprintf('\n========== PCSE 算法执行完成 ==========\n');
fprintf('灵敏度系数 σ：%d\n', sigma);
fprintf('%-28s %-10s %-10s\n', '指标', 'DAS基线', 'PCSE');
fprintf('%s\n', repmat('-', 1, 50));
fprintf('%-28s %-10.2f %-10.2f\n', 'PSLR (dB)', ...
    pcse_out.pslr_das_dB, pcse_out.pslr_pcse_dB);
fprintf('%-28s %-10.2f %-10.2f\n', '主瓣3dB宽度 (deg)', ...
    pcse_out.mainlobe_bw_das_deg, pcse_out.mainlobe_bw_pcse_deg);
fprintf('%s\n', repmat('-', 1, 50));
fprintf('PSLR 抑制增益：%.2f dB  ', pslr_improvement_dB);
if pslr_improvement_dB >= 20
    fprintf('[✓ 满足 ≥20dB 验收标准]\n');
else
    fprintf('[✗ 未达 ≥20dB，当前 σ=%.0f 可适当增大]\n', sigma);
end
fprintf('主瓣宽度变化：%.3f%%  ', bw_change_pct);
if bw_change_pct < 1.0
    fprintf('[✓ 满足 <1%% 验收标准]\n');
else
    fprintf('[✗ 主瓣展宽超限，检查信号质量]\n');
end
fprintf('=========================================\n\n');

end


% =========================================================================
% 辅助函数1：计算峰值旁瓣比 PSLR
%   输入：power_spec [Nscan×1] 归一化功率谱（线性），theta_deg [Nscan×1]
%   输出：pslr_dB 标量 [dB]
%   算法：找主峰位置 → 确定主瓣区域（3dB边界外为旁瓣区）→ 找最大旁瓣
% =========================================================================
function pslr_dB = compute_PSLR(power_spec, theta_deg)

% 找主峰（全局最大值）
[~, main_peak_idx] = max(power_spec);

% 确定主瓣3dB边界：从主峰向两侧延伸，找到下降到0.5（-3dB）的位置
half_power = 0.5;   % -3dB对应线性值0.5（归一化后）

% 向左侧搜索3dB下降点
left_idx = main_peak_idx;
while left_idx > 1 && power_spec(left_idx) > half_power
    left_idx = left_idx - 1;
end

% 向右侧搜索3dB下降点
right_idx = main_peak_idx;
Nscan = length(power_spec);
while right_idx < Nscan && power_spec(right_idx) > half_power
    right_idx = right_idx + 1;
end

% 主瓣区域外的最大旁瓣（添加一个安全边距，避免主瓣过渡区干扰）
margin = max(3, round((right_idx - left_idx) * 0.5));   % 安全边距
sidelobe_region = [power_spec(1:max(1,left_idx-margin)); ...
                   power_spec(min(Nscan,right_idx+margin):end)];

if isempty(sidelobe_region) || max(sidelobe_region) < eps
    pslr_dB = -60;   % 无旁瓣或旁瓣极小，返回极低值
    return;
end

max_sidelobe = max(sidelobe_region);
pslr_dB = 10 * log10(max_sidelobe + eps);   % 已归一化，主峰=0dB，直接取旁瓣dB值

end


% =========================================================================
% 辅助函数2：计算主瓣3dB宽度
%   输入：power_spec [Nscan×1] 归一化功率谱（线性），theta_deg [Nscan×1]
%   输出：bw_deg 标量，主瓣3dB宽度 [deg]
% =========================================================================
function bw_deg = compute_mainlobe_BW(power_spec, theta_deg)

[~, main_peak_idx] = max(power_spec);
half_power = 0.5;
Nscan = length(power_spec);

% 左侧3dB点（插值精确化）
left_idx = main_peak_idx;
while left_idx > 1 && power_spec(left_idx) > half_power
    left_idx = left_idx - 1;
end
% 线性插值确定精确3dB角度
if left_idx > 1
    t_left = (half_power - power_spec(left_idx+1)) / ...
             (power_spec(left_idx) - power_spec(left_idx+1) + eps);
    angle_left = theta_deg(left_idx+1) + t_left * (theta_deg(left_idx) - theta_deg(left_idx+1));
else
    angle_left = theta_deg(1);
end

% 右侧3dB点（插值精确化）
right_idx = main_peak_idx;
while right_idx < Nscan && power_spec(right_idx) > half_power
    right_idx = right_idx + 1;
end
if right_idx < Nscan
    t_right = (half_power - power_spec(right_idx-1)) / ...
              (power_spec(right_idx) - power_spec(right_idx-1) + eps);
    angle_right = theta_deg(right_idx-1) + t_right * (theta_deg(right_idx) - theta_deg(right_idx-1));
else
    angle_right = theta_deg(end);
end

bw_deg = abs(angle_right - angle_left);

end
