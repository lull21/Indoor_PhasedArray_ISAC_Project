% =========================================================================
% 文件功能：多径信道信号生成模块
%           根据 SceneGenerator 输出的室内场景几何参数，生成16元ULA阵列接收的
%           多径叠加基带信号矢量 y ∈ C^{M×1}（论文公式2.1），并实现DAS波束扫描，
%           输出空间功率谱 S(θ) 以展示旁瓣鬼影现象。
%           实现论文公式 (2.1)~(2.3) 的信号模型。
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 输入参数：
%   cfg      - SystemConfig() 返回的全局参数结构体
%   scene    - SceneGenerator() 返回的室内场景结构体
%   snr_dB   - 标量，当前仿真信噪比 [dB]（参考LoS路径信噪比）
%              可选参数，默认值为20dB
%
% 输出参数：
%   channel  - 结构体，包含：
%     .y_array      [M×Ns] 阵列接收信号矩阵（Ns帧快拍）
%     .y_snapshot   [M×1]  单次快拍（空间快拍，用于角度估计）
%     .alpha        [L×1]  各路径复增益（含路径损耗和反射系数）
%     .tau          [L×1]  各路径传播时延 [s]
%     .theta_true   [L×1]  各路径真实AoA [rad]（地面真值，用于评估）
%     .theta_true_deg [L×1] 各路径真实AoA [deg]
%     .A_matrix     [M×L]  阵列流形矩阵（各路径导向矢量组成）
%     .noise_power  标量   实际噪声功率 [W]
%     .snr_dB       标量   实际SNR [dB]
%   das      - 结构体，包含DAS波束扫描结果：
%     .theta_scan_deg  [Nscan×1] 扫描角度 [deg]
%     .power_spec_dB   [Nscan×1] 归一化空间功率谱 [dB]（旁瓣鬼影可在此观测）
%     .power_spec_lin  [Nscan×1] 归一化空间功率谱（线性）
%     .ghost_peaks     结构体，检测到的鬼影峰信息
%
% 核心步骤：
%   Step 1: 计算各路径复增益（路径损耗 + 反射系数 + 初始相位）
%   Step 2: 生成ULA阵列导向矢量（论文公式2.2）
%   Step 3: 生成发射ISAC基带信号 s(t)
%   Step 4: 按论文公式(2.1)叠加多径信号，添加AWGN噪声
%   Step 5: DAS波束扫描，生成空间功率谱 S(θ)
%   Step 6: 鬼影峰检测（论文公式2.4）
% =========================================================================

function [channel, das] = ChannelGenerator(cfg, scene, snr_dB)

% -------------------------------------------------------------------------
% 可选参数默认值处理
% -------------------------------------------------------------------------
if nargin < 3
    snr_dB = 20;   % 默认SNR = 20dB
end

% -------------------------------------------------------------------------
% Step 0: 固定随机种子（IEEE可复现性要求）
% -------------------------------------------------------------------------
rng(cfg.rng_seed);

L = scene.L_paths;   % 实际多径数
M = cfg.M;           % 阵元数 = 16
Ns = cfg.Ns;         % 采样点数

% -------------------------------------------------------------------------
% Step 1: 计算各路径复增益 α_l（含路径损耗 + 材料反射系数 + 随机相位）
%         对应论文公式(2.3) α_l 的物理含义
% -------------------------------------------------------------------------
alpha = zeros(L, 1);   % 复增益向量

for l = 1:L
    p = scene.paths(l);

    % 1a: 自由空间路径损耗（Friis公式，用幅度衰减系数表示）
    %     FSPL(幅度) = λ/(4π*d)，d为传播总距离
    fspl_amplitude = cfg.lambda / (4 * pi * p.total_dist);

    % 1b: 材料反射系数（LoS路径无反射损耗）
    switch p.reflect_type
        case 'concrete'
            reflect_amp = cfg.channel.reflect_coef.concrete;
        case 'glass'
            reflect_amp = cfg.channel.reflect_coef.glass;
        case 'wood'
            reflect_amp = cfg.channel.reflect_coef.wood;
        case 'metal'
            reflect_amp = cfg.channel.reflect_coef.metal;
        otherwise
            reflect_amp = 1.0;   % LoS路径，无反射损耗
    end

    % 1c: 随机初始相位（均匀分布在[0, 2π)）
    %     模拟室内多径的随机相位扩散
    phi_rand = 2 * pi * rand();

    % 1d: 合成复增益
    alpha(l) = fspl_amplitude * reflect_amp * exp(1j * phi_rand);
end

% LoS路径设置为参考，其他路径增益归一化（保持相对幅度关系）
% 以LoS增益幅度为基准，换算SNR
alpha_los_power = abs(alpha(1))^2;

% 根据目标SNR调整噪声方差（参考LoS路径功率 × M个天线合并增益）
% SNR定义：LoS路径在单天线端的接收信噪比
snr_lin      = 10^(snr_dB / 10);
noise_power  = alpha_los_power / snr_lin;   % 单天线噪声功率 [归一化单位]
sigma        = sqrt(noise_power / 2);       % 每维（实部/虚部）标准差

% -------------------------------------------------------------------------
% Step 2: 生成ULA阵列导向矢量（论文公式2.2）
%         a(θ) = [1, e^{jπsinθ}, ..., e^{jπ(M-1)sinθ}]^T
% -------------------------------------------------------------------------

% 计算各路径导向矢量的函数句柄
% 参数：theta [rad]，阵元索引 m = 0,1,...,M-1
m_vec = (0:M-1)';   % 阵元索引列向量 [M×1]

% 存储各路径真实AoA和导向矢量
theta_true     = zeros(L, 1);
theta_true_deg = zeros(L, 1);
A_matrix       = zeros(M, L);   % 阵列流形矩阵 [M×L]

for l = 1:L
    theta_true(l)     = scene.paths(l).aoa_rad;
    theta_true_deg(l) = scene.paths(l).aoa_deg;

    % 论文公式(2.2)：导向矢量，归一化阵元间距 d/λ = 0.5
    % a(θ) = exp(j*2π*d/λ * m * sinθ) = exp(j*π * m * sinθ)
    A_matrix(:, l) = exp(1j * pi * m_vec * sin(theta_true(l)));
end

% -------------------------------------------------------------------------
% Step 3: 生成传播时延 τ_l = total_dist / c
% -------------------------------------------------------------------------
tau = zeros(L, 1);
for l = 1:L
    tau(l) = scene.paths(l).total_dist / cfg.c;   % 传播时延 [s]
end

% -------------------------------------------------------------------------
% Step 4: 生成发射ISAC基带信号 s(t)（归一化单位功率）
%         使用恒包络OFDM-like宽带信号（实际感知中常用的ISAC波形）
%         满足 ∫|s(t)|² dt = 1 的归一化条件
% -------------------------------------------------------------------------
t_vec   = (0:Ns-1)' / cfg.fs;     % 时间轴 [s]，长度Ns=256

% 生成随机QPSK调制的多载波信号（宽带ISAC典型波形）
num_subcarriers = 64;   % 子载波数
subcarrier_freqs = linspace(-cfg.BW/2, cfg.BW/2, num_subcarriers);

s_baseband = zeros(Ns, 1);
% QPSK符号（±1±j，均匀随机选取）
qpsk_symbols = (2*randi([0,1],num_subcarriers,1)-1) + ...
               1j*(2*randi([0,1],num_subcarriers,1)-1);

for k = 1:num_subcarriers
    s_baseband = s_baseband + qpsk_symbols(k) * exp(1j*2*pi*subcarrier_freqs(k)*t_vec);
end

% 归一化使单位能量
s_baseband = s_baseband / norm(s_baseband);   % 满足 ∫|s(t)|²dt = 1

% -------------------------------------------------------------------------
% Step 5: 按论文公式(2.1) 叠加多径接收信号
%         y(t) = Σ α_l * a(θ_l) * s(t - τ_l) + n(t)
% -------------------------------------------------------------------------
y_array = zeros(M, Ns);   % 阵列接收信号矩阵 [M×Ns]

for l = 1:L
    % 计算时延对应的样本偏移（取整，简化窄带近似）
    delay_samples = round(tau(l) * cfg.fs);
    delay_samples = min(delay_samples, Ns-1);   % 限制在帧长范围内

    % 时延后的信号
    s_delayed = circshift(s_baseband, delay_samples);   % 循环移位近似时延

    % 多径信号叠加：α_l * a(θ_l) * s(t-τ_l)
    y_array = y_array + alpha(l) * A_matrix(:,l) * s_delayed';
end

% 添加AWGN噪声 n(t) ~ CN(0, σ²*I_M)
noise_matrix = sigma * (randn(M, Ns) + 1j * randn(M, Ns));
y_array      = y_array + noise_matrix;

% 单次快拍（对时域进行相关压缩，提取空间维信息）
% 将接收信号与发射信号相关，压缩到空间快拍向量
y_snapshot = y_array * s_baseband;   % [M×1]，匹配滤波输出

% -------------------------------------------------------------------------
% Step 6: DAS波束扫描生成空间功率谱 S(θ)（论文公式2.4基础）
%         S(θ) = |a^H(θ) * y_snapshot|²
% -------------------------------------------------------------------------
Nscan    = cfg.das.num_scan_pts;
theta_scan_rad = cfg.das.theta_scan_rad;

power_spec_lin = zeros(Nscan, 1);   % 线性功率谱

for k = 1:Nscan
    % 扫描导向矢量
    a_scan = exp(1j * pi * m_vec * sin(theta_scan_rad(k)));   % [M×1]

    % DAS波束形成输出功率（无窗，均匀加权）
    power_spec_lin(k) = abs(a_scan' * y_snapshot)^2;
end

% 归一化（相对最大峰值）
power_spec_lin = power_spec_lin / max(power_spec_lin);
power_spec_dB  = 10 * log10(power_spec_lin + eps);   % 转dB，+eps防止log(0)

% -------------------------------------------------------------------------
% Step 7: 鬼影峰检测（实现论文公式2.4的判断逻辑）
%         鬼影定义：θ_g ∉ {θ_l}，但 S(θ_g) > γ
% -------------------------------------------------------------------------
gamma = cfg.detect.gamma_norm;   % 检测门限（线性，相对最大值）

% 局部极大值检测（峰值检测）
[pks, locs] = findpeaks(power_spec_lin, ...
    'MinPeakHeight',   gamma, ...         % 幅度门限
    'MinPeakDistance', 5);                % 最小峰间距（防止相邻采样点误判）

% 对每个检测峰，判断是否为真实路径（与地面真值AoA对比）
angle_tol_rad = deg2rad(cfg.metrics.angle_tolerance_deg);   % 容差

ghost_peaks.locs_deg = [];   % 鬼影峰角度位置 [deg]
ghost_peaks.power    = [];   % 鬼影峰功率（线性）
ghost_peaks.power_dB = [];   % 鬼影峰功率（dB）

true_peaks.locs_deg = [];    % 真实峰角度位置 [deg]
true_peaks.power    = [];

for k = 1:length(locs)
    peak_angle_rad = theta_scan_rad(locs(k));
    peak_angle_deg = cfg.das.theta_scan_deg(locs(k));

    % 检查是否与任意真实路径AoA匹配
    is_true_path = false;
    for l = 1:L
        if abs(peak_angle_rad - theta_true(l)) < angle_tol_rad
            is_true_path = true;
            break;
        end
    end

    if is_true_path
        true_peaks.locs_deg(end+1) = peak_angle_deg;
        true_peaks.power(end+1)    = pks(k);
    else
        % 判定为鬼影峰（满足论文公式2.4的定义）
        ghost_peaks.locs_deg(end+1) = peak_angle_deg;
        ghost_peaks.power(end+1)    = pks(k);
        ghost_peaks.power_dB(end+1) = 10*log10(pks(k));
    end
end

ghost_peaks.count = length(ghost_peaks.locs_deg);   % 鬼影总数

% -------------------------------------------------------------------------
% Step 8: 封装输出结构体
% -------------------------------------------------------------------------
channel.y_array       = y_array;
channel.y_snapshot    = y_snapshot;
channel.alpha         = alpha;
channel.tau           = tau;
channel.theta_true    = theta_true;
channel.theta_true_deg = theta_true_deg;
channel.A_matrix      = A_matrix;
channel.noise_power   = noise_power;
channel.snr_dB        = snr_dB;
channel.sigma2        = noise_power;
channel.L_paths       = L;
channel.s_baseband    = s_baseband;
channel.t_vec         = t_vec;

das.theta_scan_deg   = cfg.das.theta_scan_deg;
das.power_spec_dB    = power_spec_dB;
das.power_spec_lin   = power_spec_lin;
das.ghost_peaks      = ghost_peaks;
das.true_peaks       = true_peaks;

% -------------------------------------------------------------------------
% Step 9: 打印信道生成摘要
% -------------------------------------------------------------------------
fprintf('\n========== 多径信道信号生成完成 ==========\n');
fprintf('SNR（参考LoS路径，单天线）：%.1f dB\n', snr_dB);
fprintf('噪声功率（归一化）：%.2e\n', noise_power);
fprintf('%-5s %-12s %-15s %-10s\n', '路径#', 'AoA(deg)', '|α_l|(归一化)', '时延(ns)');
fprintf('%s\n', repmat('-',1,45));
for l = 1:L
    fprintf('%-5d %-12.2f %-15.4f %-10.2f\n', ...
        l, theta_true_deg(l), abs(alpha(l))/abs(alpha(1)), tau(l)*1e9);
end
fprintf('\nDAS波束扫描：检测到 %d 个峰值（门限 %.0f dB）\n', ...
    length([ghost_peaks.locs_deg, true_peaks.locs_deg]), cfg.detect.gamma_norm_dB);
fprintf('  - 真实路径峰：%d 个\n', length(true_peaks.locs_deg));
fprintf('  - 旁瓣鬼影峰：%d 个 ← 核心现象验证\n', ghost_peaks.count);
if ghost_peaks.count > 0
    fprintf('    鬼影角度：');
    fprintf('%.1f° ', ghost_peaks.locs_deg);
    fprintf('\n');
end
fprintf('===========================================\n\n');

end
