% =========================================================================
% 文件功能：无网格原子范数分离（GANS）ADMM 求解器
%           实现论文 Section IV 完整算法：
%           ① 将原子范数最小化（ANM）转化为半定规划（SDP）标准型（公式4.3）
%           ② 手写 ADMM 迭代求解，直接输出迭代次数（支撑创新点3验收）
%           ③ 对偶多项式求根提取连续域 AoA（无网格，消除基不匹配误差）
%           ④ 最小二乘细化复增益 α_l
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 输入参数：
%   y_tilde  [M×1] 复数，PCSE 净化后的信号矢量 ỹ（或原始 y，用于对比测试）
%   cfg      SystemConfig() 返回的全局参数结构体
%   L_est    标量（可选），预估路径数，默认从 cfg 读取
%
% 输出参数：
%   gans_out - 结构体，包含：
%     .theta_est_rad  [L_est×1] 估计 AoA [rad]（连续域，无网格）
%     .theta_est_deg  [L_est×1] 估计 AoA [deg]
%     .alpha_est      [L_est×1] 复数，估计路径复增益
%     .L_detected     标量，检测到的有效路径数
%     .u_opt          [M×1] 复数，最优 Toeplitz 生成向量
%     .T_opt          [M×M] 复数，最优 Toeplitz 矩阵 Toep(u)
%     .dual_poly_vals [Nscan×1] 对偶多项式模值 |Q(θ)|（用于可视化）
%     .admm_iters     标量，ADMM 实际迭代次数（创新点3核心指标）
%     .admm_residuals 结构体，收敛曲线数据
%     .converged      逻辑值，是否正常收敛
%     .solve_time_s   标量，求解耗时 [s]
%
% 论文公式对应：
%   公式(4.1)：原子范数定义
%   公式(4.2)：AST 优化问题
%   公式(4.3)：SDP 等价转化
%   ADMM 子步骤：Section IV-C 推导（见本文件 Step 2-6）
%
% 核心步骤：
%   Step 1:  参数初始化，构造 Toeplitz 提取算子
%   Step 2:  ADMM 主循环 —— x 更新（闭式 A1）
%   Step 3:  ADMM 主循环 —— u 更新（Toeplitz 对角均值 A2）
%   Step 4:  ADMM 主循环 —— t 更新（标量闭式 A3）
%   Step 5:  ADMM 主循环 —— Z 更新（PSD 锥投影 A4）
%   Step 6:  ADMM 主循环 —— 对偶乘子更新（A5）
%   Step 7:  收敛判据检验（原始残差 + 对偶残差双准则）
%   Step 8:  对偶多项式构造与求根（Vandermonde 方法）
%   Step 9:  最小二乘细化复增益
%   Step 10: 封装输出
% =========================================================================

function gans_out = GANS_ADMM_Solver(y_tilde, cfg, L_est)

% -------------------------------------------------------------------------
% 可选参数处理
% -------------------------------------------------------------------------
if nargin < 3 || isempty(L_est)
    L_est = cfg.channel.L_paths;   % 使用配置中的路径数作为默认估计
end

% 输入校验
assert(iscolumn(y_tilde), 'GANS_ADMM_Solver: y_tilde 必须为列向量 [M×1]');
assert(length(y_tilde) == cfg.M, 'GANS_ADMM_Solver: y_tilde 维度与 cfg.M 不符');

t_start = tic;   % 计时开始

% =========================================================================
% Step 1: 参数初始化
% =========================================================================
M    = cfg.M;                       % 阵元数 = 16
tau  = cfg.gans.lambda_reg;         % 原子范数正则化参数 τ
rho  = cfg.gans.rho_admm;           % ADMM 增广拉格朗日惩罚参数 ρ
max_iter = cfg.gans.num_iter_max;   % ADMM 最大迭代次数
eps_prim = cfg.gans.convergence_thr;  % 原始残差收敛阈值
eps_dual = cfg.gans.convergence_thr;  % 对偶残差收敛阈值

% ------------------------------------------------------------------
% Toeplitz 提取算子：构建从 (M+1)×(M+1) 矩阵提取第 k 条对角线元素
% 的索引，用于 u 更新步骤中的对角线均值计算（公式 A2）
% diag_indices{k+1} 存储第 k 条上对角线（k=0,...,M-1）的线性索引
% ------------------------------------------------------------------
diag_indices = cell(M, 1);
for k = 0:M-1
    % 第 k 条上对角线：行 i=1,...,M-k，列 j=i+k
    rows = (1:M-k)';
    cols = rows + k;
    diag_indices{k+1} = sub2ind([M, M], rows, cols);  % 线性索引
end

% ------------------------------------------------------------------
% 初始化 ADMM 变量
% W = [Toep(u), x; x^H, t]，维度 (M+1)×(M+1)
% Z：辅助变量（PSD 锥约束），初始化为单位阵
% Lambda：对偶乘子，初始化为零矩阵
% ------------------------------------------------------------------
n_blk = M + 1;              % 分块矩阵维度

% 初始化 x（信号估计），u（Toeplitz 生成向量），t（标量）
x_k = y_tilde;              % [M×1]，初始化为输入信号
u_k = zeros(M, 1);          % [M×1]，Toeplitz 向量，u(1)=实数
u_k(1) = real(mean(abs(y_tilde).^2));  % u(1) 初始化为信号功率估计（实数约束）
t_k = 1.0;                  % 标量，初始化为1

% 构造初始 W 矩阵（分块结构）
W_k = build_W(x_k, u_k, t_k, M);   % [（M+1）×(M+1)]

% Z 和 Lambda 初始化
Z_k      = eye(n_blk);      % [（M+1）×(M+1)]，初始为单位阵（PSD）
Lambda_k = zeros(n_blk);    % [（M+1）×(M+1)]，对偶乘子初始化为零

% 残差记录（用于收敛曲线绘图）
res_prim_hist = zeros(max_iter, 1);
res_dual_hist = zeros(max_iter, 1);
obj_hist      = zeros(max_iter, 1);

% =========================================================================
% Step 2-7: ADMM 主迭代循环
% =========================================================================
converged  = false;
iter_count = 0;

for iter = 1:max_iter
    iter_count = iter;
    Z_prev = Z_k;   % 保存上一步 Z，用于对偶残差计算

    % ------------------------------------------------------------------
    % Step 2: x 更新（闭式解 A1）
    %   min_x  (1/2)||ỹ - x||² + <Lambda(1:M,M+1), x> + (ρ/2)||x - Z(1:M,M+1)||²
    %   ∂/∂x = 0 → (1+ρ)x = ỹ + ρ·Z(1:M,M+1) - Lambda(1:M,M+1)
    % ------------------------------------------------------------------
    x_k = (y_tilde + rho * Z_k(1:M, M+1) - Lambda_k(1:M, M+1)) / (1 + rho);

    % ------------------------------------------------------------------
    % Step 3: u 更新（Toeplitz 对角均值，闭式解 A2）
    %   对每个自由参数 u_k（第 k 条对角线，k=0,...,M-1）：
    %   min_u  (τ/(2M))·Re(u_0) + <Lambda(1:M,1:M), Toep(u)> + (ρ/2)||Toep(u)-Z(1:M,1:M)||²
    %   利用 Toeplitz 矩阵线性性，对每条对角线独立求最优值
    % ------------------------------------------------------------------
    T_target = Z_k(1:M, 1:M) - Lambda_k(1:M, 1:M) / rho;   % [M×M]，目标矩阵
    u_new = zeros(M, 1);

    for k = 0:M-1
        idx = diag_indices{k+1};   % 第 k 条上对角线的线性索引

        % 从目标矩阵提取第 k 条上对角线元素（均值投影）
        % Toeplitz 矩阵对称性：上对角 = 下对角的共轭
        upper_diag = T_target(idx);                % 上对角线元素 [（M-k）×1]

        if k > 0
            % 下对角线索引
            lower_idx = sub2ind([M,M], (1+k:M)', (1:M-k)');
            lower_diag = conj(T_target(lower_idx));    % 下对角 = conj(上对角)
            u_new(k+1) = mean([upper_diag; lower_diag]);
        else
            % k=0：主对角线，u(1) 为实数（Hermitian Toeplitz 约束）
            % 附加正则化项 τ/(2M) 对应公式(4.3)中的 Tr(Toep(u))/M 项
            reg_shift = tau / (2 * M * rho);
            u_new(1)  = real(mean(upper_diag)) - reg_shift;
            u_new(1)  = max(u_new(1), eps);   % 保持 u(1)>0（PSD 必要条件）
        end
    end
    u_k = u_new;

    % ------------------------------------------------------------------
    % Step 4: t 更新（标量闭式解 A3）
    %   min_t  (τ/2)·t + Lambda(M+1,M+1)·t + (ρ/2)(t - Z(M+1,M+1))²
    %   ∂/∂t = 0 → t = Z(M+1,M+1) - Lambda(M+1,M+1)/ρ - τ/(2ρ)
    % ------------------------------------------------------------------
    t_k = real(Z_k(M+1, M+1) - Lambda_k(M+1, M+1)/rho - tau/(2*rho));
    t_k = max(t_k, 0);   % t ≥ 0（物理约束：信号功率非负）

    % 重新构造更新后的 W 矩阵
    W_k = build_W(x_k, u_k, t_k, M);

    % ------------------------------------------------------------------
    % Step 5: Z 更新（PSD 锥投影，闭式解 A4）
    %   Z = Π_{S+}(W + Lambda/ρ)
    %   PSD 投影：特征值分解后截断负特征值为零
    % ------------------------------------------------------------------
    V_proj = W_k + Lambda_k / rho;          % 投影目标矩阵
    V_proj = (V_proj + V_proj') / 2;        % 强制 Hermitian 对称（消除数值误差）

    [Eigvec, Eigval_diag] = eig(V_proj);    % 特征值分解
    eigvals = real(diag(Eigval_diag));      % 特征值（取实部消除微小虚部误差）
    eigvals_clipped = max(eigvals, 0);      % 截断负特征值（PSD 投影核心）
    Z_k = Eigvec * diag(eigvals_clipped) * Eigvec';   % [（M+1）×(M+1)]
    Z_k = (Z_k + Z_k') / 2;                % 再次强制 Hermitian（数值稳定）

    % ------------------------------------------------------------------
    % Step 6: 对偶乘子更新（A5）
    %   Lambda ← Lambda + ρ·(W - Z)
    % ------------------------------------------------------------------
    Lambda_k = Lambda_k + rho * (W_k - Z_k);

    % ------------------------------------------------------------------
    % Step 7: 收敛判据（原始残差 + 对偶残差双准则）
    % ------------------------------------------------------------------
    res_prim = norm(W_k - Z_k, 'fro');              % 原始残差
    res_dual = rho * norm(Z_k - Z_prev, 'fro');     % 对偶残差

    res_prim_hist(iter) = res_prim;
    res_dual_hist(iter) = res_dual;

    % 目标函数值（用于监控）
    Toep_u = build_toeplitz(u_k, M);
    obj_hist(iter) = 0.5 * norm(y_tilde - x_k)^2 + ...
                     tau/2 * (real(trace(Toep_u))/M + t_k);

    % 自适应 ρ 调整（加速收敛，标准 ADMM 实践）
    if mod(iter, 10) == 0
        if res_prim > 10 * res_dual
            rho = rho * 2;
            Lambda_k = Lambda_k / 2;
        elseif res_dual > 10 * res_prim
            rho = rho / 2;
            Lambda_k = Lambda_k * 2;
        end
        % 防止 ρ 超出合理范围
        rho = max(min(rho, 1e4), 1e-4);
    end

    % 检查收敛
    if res_prim < eps_prim && res_dual < eps_dual
        converged = true;
        break;
    end
end

solve_time = toc(t_start);

% =========================================================================
% Step 8: 对偶多项式构造与 AoA 提取
%   对偶多项式：Q(θ) = a^H(θ) · q，其中 q 从最优 Toeplitz 矩阵导出
%   满足 |Q(θ)| = 1 的角度即为超分辨 AoA 估计
%   实现方法：Vandermonde 分解 + 根搜索
% =========================================================================
% 提取最优 Toeplitz 矩阵
T_opt = build_toeplitz(u_k, M);    % [M×M] Hermitian Toeplitz
T_opt = (T_opt + T_opt') / 2;      % 强制 Hermitian

% 构造对偶变量 q（从 Z 的最后一列，对应 x 与 Toep(u) 的耦合项）
% q = Z(1:M, M+1)（SDP 最优条件下的对偶变量）
q_dual = Z_k(1:M, M+1);           % [M×1]

% 在扫描网格上计算对偶多项式 |Q(θ)|
theta_scan_rad = cfg.das.theta_scan_rad;
m_vec = (0:M-1)';
A_scan = exp(1j * pi * m_vec * sin(theta_scan_rad)');   % [M×Nscan]
dual_poly_vals = abs(A_scan' * q_dual);                  % [Nscan×1]

% 归一化对偶多项式（理想情况下最大值=1，对应信号方向）
dual_poly_norm_factor = max(dual_poly_vals);
if dual_poly_norm_factor > eps
    dual_poly_vals_norm = dual_poly_vals / dual_poly_norm_factor;
else
    dual_poly_vals_norm = dual_poly_vals;
end

% ------------------------------------------------------------------
% 精确 AoA 提取：MUSIC-root 风格多项式求根（高精度，无网格）
% 利用 Toeplitz 矩阵的 Vandermonde 结构，通过 ESPRIT 方法
% 从最优 Toeplitz 矩阵提取连续域角频率
% ------------------------------------------------------------------
theta_est_rad = extract_AoA_from_toeplitz(T_opt, L_est, cfg);

% =========================================================================
% Step 9: 最小二乘细化复增益
%   已知 θ̂_l，构造阵列流形矩阵 Â，通过 LS 求解 α̂
%   ỹ ≈ Â · α̂  →  α̂ = (Â^H Â)^{-1} Â^H ỹ
% =========================================================================
A_est = exp(1j * pi * m_vec * sin(theta_est_rad)');   % [M×L_est]
% 最小二乘估计（当 M >> L 时过定，正则化增强数值稳定性）
lambda_ls = 1e-6 * norm(A_est)^2;
alpha_est = (A_est' * A_est + lambda_ls * eye(L_est)) \ (A_est' * y_tilde);

% =========================================================================
% Step 10: 封装输出
% =========================================================================
gans_out.theta_est_rad    = theta_est_rad;
gans_out.theta_est_deg    = rad2deg(theta_est_rad);
gans_out.alpha_est        = alpha_est;
gans_out.L_detected       = L_est;
gans_out.u_opt            = u_k;
gans_out.T_opt            = T_opt;
gans_out.x_opt            = x_k;
gans_out.dual_poly_vals   = dual_poly_vals_norm;
gans_out.theta_scan_deg   = cfg.das.theta_scan_deg;
gans_out.admm_iters       = iter_count;
gans_out.converged        = converged;
gans_out.solve_time_s     = solve_time;
gans_out.admm_residuals.prim = res_prim_hist(1:iter_count);
gans_out.admm_residuals.dual = res_dual_hist(1:iter_count);
gans_out.admm_residuals.obj  = obj_hist(1:iter_count);

% 输出摘要
fprintf('\n========== GANS-ADMM 求解完成 ==========\n');
fprintf('ADMM 迭代次数：%d / %d  [%s]\n', iter_count, cfg.gans.num_iter_max, ...
    ternary(converged,'✓ 收敛','✗ 未收敛（达最大迭代次数）'));
fprintf('求解耗时：%.3f s\n', solve_time);
fprintf('估计路径数：%d\n', L_est);
fprintf('%-5s %-14s %-14s\n', '路径#', 'AoA估计(deg)', '|α|估计');
fprintf('%s\n', repmat('-',1,36));
[~, sort_idx] = sort(abs(alpha_est), 'descend');
for k = 1:L_est
    ii = sort_idx(k);
    fprintf('%-5d %-14.4f %-14.4f\n', k, rad2deg(theta_est_rad(ii)), abs(alpha_est(ii)));
end
fprintf('=========================================\n\n');

end


% =========================================================================
% 内部辅助函数1：构造分块矩阵 W
%   W = [Toep(u),  x  ]
%       [x^H,      t  ]
% =========================================================================
function W = build_W(x, u, t, M)
    T = build_toeplitz(u, M);
    W = [T, x; x', t];
end


% =========================================================================
% 内部辅助函数2：从向量 u 构造 Hermitian Toeplitz 矩阵
%   Toep(u)_{i,j} = u(|i-j|+1)，u(1) 为实数（主对角线）
%   u(k+1) 为第 k 条对角线的复数值（k=1,...,M-1）
% =========================================================================
function T = build_toeplitz(u, M)
    u_row = conj(u(:)');           % 第一行：conj(u)
    u_col = u(:);                  % 第一列：u
    T = toeplitz(u_col, u_row);    % MATLAB 内置 toeplitz 函数
    T = (T + T') / 2;              % 强制 Hermitian（消除 u(1) 虚部影响）
end


% =========================================================================
% 内部辅助函数3：从最优 Toeplitz 矩阵提取 AoA（ESPRIT 方法）
%   利用 Toeplitz 矩阵的 Vandermonde 结构：T = V * diag(|α|²) * V^H
%   其中 V = [a(θ_1), ..., a(θ_L)]，通过旋转不变性提取 θ_l
% =========================================================================
function theta_est = extract_AoA_from_toeplitz(T_opt, L, cfg)

M = size(T_opt, 1);

% 对 Toeplitz 矩阵进行特征值分解，取最大 L 个特征向量作为信号子空间
[Eigvec, Eigval_diag] = eig(T_opt);
eigvals = real(diag(Eigval_diag));

% 按特征值降序排列
[~, sort_idx] = sort(eigvals, 'descend');
Es = Eigvec(:, sort_idx(1:L));    % [M×L]，信号子空间

% ESPRIT 旋转不变性：
% E1 = Es(1:M-1, :)，E2 = Es(2:M, :)
% Es(2:M) ≈ Es(1:M-1) * Phi，Phi = diag(exp(jπ sinθ_l))
E1 = Es(1:M-1, :);
E2 = Es(2:M, :);

% 求解旋转矩阵 Phi（LS 解）
Phi = (E1' * E1) \ (E1' * E2);   % [L×L]

% Phi 的特征值即为 exp(jπ sinθ_l)
eig_phi = eig(Phi);

% 从特征值提取 sinθ_l，并转换为角度
sin_theta_est = angle(eig_phi) / pi;    % sinθ = angle(λ) / π
sin_theta_est = real(sin_theta_est);    % 取实部消除数值误差
sin_theta_est = max(min(sin_theta_est, 0.9999), -0.9999);   % 限制在 [-1,1]

theta_est = asin(sin_theta_est);        % [L×1] rad

% 按估计增益降序排列（与信号子空间特征值对应）
[~, amp_idx] = sort(abs(sin_theta_est), 'ascend');
theta_est = theta_est(amp_idx);

end


% =========================================================================
% 内部辅助函数4：三目运算符（简化条件字符串输出）
% =========================================================================
function s = ternary(cond, s_true, s_false)
    if cond; s = s_true; else; s = s_false; end
end
