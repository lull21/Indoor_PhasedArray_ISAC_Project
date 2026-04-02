% =========================================================================
% 文件功能：室内几何场景建模模块
%           根据10m×8m×3m办公室尺寸，建立BS/UE坐标系，计算墙体一次反射散射点，
%           生成用于信道建模的室内几何路径参数（AoA、传播距离、反射类型）。
%           本模块输出是 ChannelGenerator.m 的前置输入。
%
% 作者：    ISAC仿真团队
% 创建时间：2026-04-01
% 修改时间：2026-04-01
%
% 输入参数：
%   cfg      - SystemConfig() 返回的全局参数结构体
%
% 输出参数：
%   scene    - 结构体，包含以下字段：
%     .bs_pos        [1×3] BS三维坐标 [m]
%     .ue_pos        [1×3] UE三维坐标 [m]
%     .paths         [1×L] 结构体数组，每条路径包含：
%       .type        字符串，'LoS'或'NLoS'
%       .aoa_deg     水平到达角AoA [deg]，相对BS阵列法线方向（Y轴）
%       .aoa_rad     水平到达角AoA [rad]
%       .total_dist  总传播距离（用于时延和路损计算）[m]
%       .reflect_type 反射材料类型字符串（NLoS路径有效）
%       .scatter_pos  散射/反射点坐标 [1×3]（NLoS路径有效）
%     .room_walls    结构体，包含四面墙体几何参数
%
% 核心步骤：
%   Step 1: 建立坐标系，放置BS和UE
%   Step 2: 计算LoS路径几何参数
%   Step 3: 计算四面墙体的镜像反射点（一次反射NLoS路径）
%   Step 4: 筛选物理上有效的NLoS路径（反射点必须在墙面内）
%   Step 5: 按路径增益排序，选取最强的L-1条NLoS路径
%   Step 6: 生成包含强散射体的场景（用于复现旁瓣鬼影）
% =========================================================================

function scene = SceneGenerator(cfg)

% -------------------------------------------------------------------------
% Step 0: 初始化随机数生成器（场景模块确定性生成，不依赖随机数）
% -------------------------------------------------------------------------
% 场景几何完全由确定性几何关系决定，无随机成分
% 随机种子仅在ChannelGenerator中用于噪声

% -------------------------------------------------------------------------
% Step 1: 建立坐标系，记录BS和UE位置
% -------------------------------------------------------------------------
% 坐标系定义：
%   X轴：房间长度方向（0~10m）
%   Y轴：房间宽度方向（0~8m）
%   Z轴：垂直方向（0~3m）
% ULA阵列沿Y轴方向排列，阵列法线指向X轴正方向
% AoA定义：相对阵列法线（X轴）的水平方向角，正角度为Y轴正方向偏转

scene.bs_pos  = cfg.bs.pos;    % BS位置 [0, 4, 1.5]（房间左端中央，高1.5m）
scene.ue_pos  = cfg.ue.pos;    % UE位置 [8, 6, 1.5]（房间右端偏上，高1.5m）

% 房间几何边界
scene.room.x_min = 0;
scene.room.x_max = cfg.room.length;   % 10m
scene.room.y_min = 0;
scene.room.y_max = cfg.room.width;    % 8m
scene.room.z_min = 0;
scene.room.z_max = cfg.room.height;   % 3m

% -------------------------------------------------------------------------
% Step 2: 计算LoS路径几何参数（路径索引 l=1）
% -------------------------------------------------------------------------
% LoS路径：BS直视UE
los_vec       = scene.ue_pos - scene.bs_pos;  % BS到UE的方向矢量 [dx, dy, dz]
los_horiz_vec = los_vec(1:2);                  % 水平分量 [dx, dy]
los_dist      = norm(los_vec);                 % 总传播距离 [m]

% AoA计算：相对BS阵列法线（X轴正方向）的水平偏转角
% atan2(dy, dx) 给出以X轴为基准的角度，正值表示Y轴正方向偏转
los_aoa_rad = atan2(los_horiz_vec(2), los_horiz_vec(1));
los_aoa_deg = rad2deg(los_aoa_rad);

% LoS路径结构体赋值
paths(1).type         = 'LoS';
paths(1).aoa_deg      = los_aoa_deg;       % LoS方向角，约36.87°（atan2(2,8/2)）
paths(1).aoa_rad      = los_aoa_rad;
paths(1).total_dist   = los_dist;
paths(1).reflect_type = 'none';
paths(1).scatter_pos  = [];
paths(1).path_idx     = 1;

% -------------------------------------------------------------------------
% Step 3: 四面墙体的镜像反射点计算（一次反射NLoS路径）
% -------------------------------------------------------------------------
% 使用镜像法：对四面墙体，计算BS或UE关于墙面的镜像点，
% 反射点即为镜像点-真实点连线与墙面的交点

% 定义四面墙体（2D水平面，忽略天花板和地板）
% wall_id  墙体编号（1:左墙x=0, 2:右墙x=10, 3:下墙y=0, 4:上墙y=8）
walls(1) = struct('id',1,'normal','x','coord',scene.room.x_min,'material','concrete');
walls(2) = struct('id',2,'normal','x','coord',scene.room.x_max,'material','concrete');
walls(3) = struct('id',3,'normal','y','coord',scene.room.y_min,'material','glass');
walls(4) = struct('id',4,'normal','y','coord',scene.room.y_max,'material','glass');

scene.room_walls = walls;

% BS和UE的2D水平坐标（忽略高度计算AoA）
bs_2d = scene.bs_pos(1:2);   % [0, 4]
ue_2d = scene.ue_pos(1:2);   % [8, 6]

nlos_paths = struct('type',{},'aoa_deg',{},'aoa_rad',{},'total_dist',{},...
                    'reflect_type',{},'scatter_pos',{},'path_idx',{});
nlos_count = 0;

for w = 1:4
    wall = walls(w);

    % 计算UE关于当前墙体的镜像点（镜像UE法）
    ue_mirror_2d = ue_2d;
    if strcmp(wall.normal, 'x')
        % 垂直于X轴的墙（x = const）
        ue_mirror_2d(1) = 2 * wall.coord - ue_2d(1);   % 关于x=wall.coord镜像
    else
        % 垂直于Y轴的墙（y = const）
        ue_mirror_2d(2) = 2 * wall.coord - ue_2d(2);   % 关于y=wall.coord镜像
    end

    % 计算BS到镜像UE的方向向量，找到与墙面的交点（即反射点）
    dir_vec = ue_mirror_2d - bs_2d;   % BS到镜像UE的方向

    % 参数化线段：P(t) = bs_2d + t * dir_vec，求与墙面的交点参数t
    if strcmp(wall.normal, 'x')
        if abs(dir_vec(1)) < 1e-10
            continue   % 方向与墙面平行，无交点
        end
        t = (wall.coord - bs_2d(1)) / dir_vec(1);
    else
        if abs(dir_vec(2)) < 1e-10
            continue
        end
        t = (wall.coord - bs_2d(2)) / dir_vec(2);
    end

    % 交点坐标（反射点）
    reflect_2d = bs_2d + t * dir_vec;

    % 验证反射点是否在墙面物理范围内（t必须在[0,1]之间，且点在墙面边界内）
    if t <= 0 || t >= 1
        continue   % 交点不在BS到镜像UE的线段上
    end

    % 验证反射点在房间边界内
    if reflect_2d(1) < scene.room.x_min - 1e-6 || reflect_2d(1) > scene.room.x_max + 1e-6
        continue
    end
    if reflect_2d(2) < scene.room.y_min - 1e-6 || reflect_2d(2) > scene.room.y_max + 1e-6
        continue
    end

    % 计算总传播距离：BS→反射点 + 反射点→UE
    dist_bs_to_reflect = norm(reflect_2d - bs_2d);
    dist_reflect_to_ue = norm(ue_2d - reflect_2d);
    total_dist_nlos    = dist_bs_to_reflect + dist_reflect_to_ue;

    % 计算NLoS路径的AoA（从反射点到达BS阵列的方向角）
    % 注意：AoA是入射波在BS端的方向，即从散射点指向BS的方向反向
    arr_vec   = reflect_2d - bs_2d;   % BS到反射点的方向（等同于信号到达BS的方向）
    nlos_aoa_rad = atan2(arr_vec(2), arr_vec(1));
    nlos_aoa_deg = rad2deg(nlos_aoa_rad);

    % 记录NLoS路径
    nlos_count = nlos_count + 1;
    scatter_pos_3d = [reflect_2d, (scene.bs_pos(3) + scene.ue_pos(3))/2]; % 近似高度取平均

    nlos_paths(nlos_count).type         = 'NLoS';
    nlos_paths(nlos_count).aoa_deg      = nlos_aoa_deg;
    nlos_paths(nlos_count).aoa_rad      = nlos_aoa_rad;
    nlos_paths(nlos_count).total_dist   = total_dist_nlos;
    nlos_paths(nlos_count).reflect_type = wall.material;
    nlos_paths(nlos_count).scatter_pos  = scatter_pos_3d;
    nlos_paths(nlos_count).path_idx     = nlos_count + 1;
end

% -------------------------------------------------------------------------
% Step 4: 添加额外强散射体（金属文件柜等），用于增强旁瓣鬼影现象
%          这些散射体刻意设置在接近旁瓣方向的位置，
%          是验证用例1（PCSE旁瓣鬼影剔除）的关键场景元素
% -------------------------------------------------------------------------
% 强散射体1：金属文件柜（房间中部偏左），会在非整数倍间距产生旁瓣干扰
scatter_metal_1 = [5, 1.5, 1.0];    % 金属文件柜位置 [m]
metal_vec_1     = scatter_metal_1(1:2) - bs_2d;
metal_aoa_1_rad = atan2(metal_vec_1(2), metal_vec_1(1));
metal_aoa_1_deg = rad2deg(metal_aoa_1_rad);
metal_dist_1    = norm(scatter_metal_1 - scene.bs_pos);

nlos_count = nlos_count + 1;
nlos_paths(nlos_count).type         = 'NLoS';
nlos_paths(nlos_count).aoa_deg      = metal_aoa_1_deg;
nlos_paths(nlos_count).aoa_rad      = metal_aoa_1_rad;
nlos_paths(nlos_count).total_dist   = metal_dist_1 * 2;  % 往返距离
nlos_paths(nlos_count).reflect_type = 'metal';
nlos_paths(nlos_count).scatter_pos  = scatter_metal_1;
nlos_paths(nlos_count).path_idx     = nlos_count + 1;

% 强散射体2：金属门框（房间右侧，产生近旁瓣方向的散射）
scatter_metal_2 = [9, 2, 1.2];      % 金属门框位置 [m]
metal_vec_2     = scatter_metal_2(1:2) - bs_2d;
metal_aoa_2_rad = atan2(metal_vec_2(2), metal_vec_2(1));
metal_aoa_2_deg = rad2deg(metal_aoa_2_rad);
metal_dist_2    = norm(scatter_metal_2 - scene.bs_pos);

nlos_count = nlos_count + 1;
nlos_paths(nlos_count).type         = 'NLoS';
nlos_paths(nlos_count).aoa_deg      = metal_aoa_2_deg;
nlos_paths(nlos_count).aoa_rad      = metal_aoa_2_rad;
nlos_paths(nlos_count).total_dist   = metal_dist_2 * 2;
nlos_paths(nlos_count).reflect_type = 'metal';
nlos_paths(nlos_count).scatter_pos  = scatter_metal_2;
nlos_paths(nlos_count).path_idx     = nlos_count + 1;

% -------------------------------------------------------------------------
% Step 5: 合并LoS和NLoS路径，按路径总距离（增益）排序，选取最强L条
% -------------------------------------------------------------------------
all_paths = [paths, nlos_paths];
L_total   = length(all_paths);
L_select  = min(cfg.channel.L_paths, L_total);  % 选取路径数不超过可用路径总数

% 按传播距离升序排列（距离越短，路径损耗越小，增益越强）
% LoS路径强制保留（索引=1）
dist_array = arrayfun(@(p) p.total_dist, all_paths);
[~, sort_idx] = sort(dist_array, 'ascend');

% 确保LoS路径（原始paths(1)）排在第一位
los_in_all = 1;   % paths(1)是all_paths中的第1个
sort_idx_no_los = sort_idx(sort_idx ~= los_in_all);
final_idx = [los_in_all, sort_idx_no_los(1:L_select-1)];

% 更新path_idx为最终路径编号
for k = 1:L_select
    all_paths(final_idx(k)).path_idx = k;
end

scene.paths   = all_paths(final_idx);   % 最终选用的L条路径
scene.L_paths = L_select;               % 实际路径数

% -------------------------------------------------------------------------
% Step 6: 输出场景摘要（调试/验证用）
% -------------------------------------------------------------------------
scene.summary.aoa_deg_list = arrayfun(@(p) p.aoa_deg, scene.paths)';
scene.summary.dist_list    = arrayfun(@(p) p.total_dist, scene.paths)';
scene.summary.type_list    = {scene.paths.type}';

% -------------------------------------------------------------------------
% Step 7: 可选 – 绘制场景几何图（调试/可视化）
% -------------------------------------------------------------------------
if isfield(cfg, 'plot_scene') && cfg.plot_scene
    figure('Name', '室内场景几何图', 'NumberTitle', 'off');
    hold on; grid on; axis equal;
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    view(45, 30);   % 设置三维视角
    
    % 绘制房间外框（底面和顶面矩形 + 竖直棱线）
    x_min = scene.room.x_min; x_max = scene.room.x_max;
    y_min = scene.room.y_min; y_max = scene.room.y_max;
    z_min = scene.room.z_min; z_max = scene.room.z_max;
    
    % 底面矩形
    floor_x = [x_min, x_max, x_max, x_min, x_min];
    floor_y = [y_min, y_min, y_max, y_max, y_min];
    floor_z = repmat(z_min, 1, 5);
    plot3(floor_x, floor_y, floor_z, 'k-', 'LineWidth', 1);
    
    % 顶面矩形
    ceil_z = repmat(z_max, 1, 5);
    plot3(floor_x, floor_y, ceil_z, 'k--', 'LineWidth', 1);
    
    % 竖直棱线（4条）
    for x = [x_min, x_max]
        for y = [y_min, y_max]
            plot3([x, x], [y, y], [z_min, z_max], 'k-', 'LineWidth', 0.5);
        end
    end
    
    % 绘制墙体表面（半透明，可选）
    % 可添加 patch 来填充墙面，但为了清晰，此处仅用边框
    
    % 绘制 BS 和 UE
    plot3(scene.bs_pos(1), scene.bs_pos(2), scene.bs_pos(3), ...
        'rs', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'DisplayName', 'BS');
    plot3(scene.ue_pos(1), scene.ue_pos(2), scene.ue_pos(3), ...
        'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b', 'DisplayName', 'UE');
    
    % 绘制所有 NLoS 路径的散射/反射点
    scatter_points = [];
    for p = scene.paths
        if strcmp(p.type, 'NLoS') && ~isempty(p.scatter_pos)
            scatter_points = [scatter_points; p.scatter_pos]; %#ok<AGROW>
        end
    end
    if ~isempty(scatter_points)
        plot3(scatter_points(:,1), scatter_points(:,2), scatter_points(:,3), ...
            'g^', 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'DisplayName', '散射点');
    end
    
    % 绘制所有路径（LoS + NLoS）
    for k = 1:length(scene.paths)
        p = scene.paths(k);
        if strcmp(p.type, 'LoS')
            % LoS 路径：BS -> UE
            line_pts = [scene.bs_pos; scene.ue_pos];
            plot3(line_pts(:,1), line_pts(:,2), line_pts(:,3), ...
                'b-', 'LineWidth', 1.5, 'DisplayName', 'LoS路径');
        else
            % NLoS 路径：BS -> 散射点 -> UE
            if ~isempty(p.scatter_pos)
                pts = [scene.bs_pos; p.scatter_pos; scene.ue_pos];
                plot3(pts(:,1), pts(:,2), pts(:,3), ...
                    'm--', 'LineWidth', 1.2, 'DisplayName', 'NLoS路径');
            end
        end
    end
    
    % 防止图例重复，只显示一次（MATLAB 自动合并相同 DisplayName）
    legend('Location', 'best');
    title('室内多径几何模型');
    hold off;
    
    % 可选：保存图片
    % saveas(gcf, 'scene_geometry.png');
end

% 打印场景摘要
fprintf('\n========== 室内场景几何建模完成 ==========\n');
fprintf('BS位置：[%.1f, %.1f, %.1f] m\n', scene.bs_pos);
fprintf('UE位置：[%.1f, %.1f, %.1f] m\n', scene.ue_pos);
fprintf('有效多径数量：%d 条\n', scene.L_paths);
fprintf('%-5s %-6s %-12s %-10s %-12s\n','路径#','类型','AoA(deg)','距离(m)','材质');
fprintf('%s\n', repmat('-',1,50));
for k = 1:scene.L_paths
    p = scene.paths(k);
    fprintf('%-5d %-6s %-12.2f %-10.2f %-12s\n', ...
        k, p.type, p.aoa_deg, p.total_dist, p.reflect_type);
end
fprintf('===========================================\n\n');

end
