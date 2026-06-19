function info = plot_xz_section(a,b,c,h,alpha_deg,npts, doContour)  % 主函数：绘制 y=0 的 xz 截面椭圆，标注中心、±x 接触点与接触角，并新增“主轴/次轴”显示
% a,b,c       : 椭球三主半轴（x,y,z）                                          % 输入物理参数
% h           : 球心 z 坐标为 -h（即平移 z→z+h 后原点是球心）                  % 垂直偏移
% alpha_deg   : 围绕 y 轴的旋转角（度，右手定则，正向把 +x 旋到 +z）            % 姿态参数
% npts        : 参数曲线采样点数（默认 1000）                                   % 采样控制
% doContour   : 是否叠加隐式等值线 F=1（默认 true）                            % 辅助显示

if nargin < 6 || isempty(npts),     npts = 1000; end                         % 默认采样点数
if nargin < 7 || isempty(doContour), doContour = true;  end                  % 默认开启等值线

alpha = deg2rad_local(alpha_deg);                                            % 角度→弧度
co = cos(alpha); si = sin(alpha);                                            % 旋转矩阵 R_y(-alpha) 用到的 cos/sin

% ====================== 1) 生成 y=0 截面椭圆（参数化） ======================
t  = linspace(0, 2*pi, npts+1); t(end) = [];                                 % 参数 t∈[0,2π)（闭合去重）
qx = a*cos(t);                                                               % 体坐标系下 qx=a cos t（半轴 a 沿 qx）
qz = c*sin(t);                                                               % 体坐标系下 qz=c sin t（半轴 c 沿 qz）
% 世界坐标与体坐标关系： [x; z+h] = R_y(-alpha) * [qx; qz]                    % 平移后再旋转
x_param =  co*qx + si*qz;                                                    % 代入得到参数曲线 x(t)
z_param = -si*qx + co*qz - h;                                                % 以及 z(t)（注意减 h 还原到世界 z）

% ====================== 2) 解析求 ±x 接触点（z=0 与 y=0 的交） ======================
% 在 z=0 平面上，截线椭圆（关于 x,y）满足：A x^2 + C y^2 + Bx x + (K-1)=0      % 从 F(q)=1 推导得
A  = (co^2)/a^2 + (si^2)/c^2;                                                % x^2 系数
Bx = 2*h*si*co*(1/c^2 - 1/a^2);                                              % x 的一次项系数
K  = h^2*(si^2/a^2 + co^2/c^2);                                              % 常数项（未减 1）
const_rhs = (Bx^2)/(4*A) - (K - 1);                                          % 完全平方后的右端常数
if const_rhs <= 0                                                            % 若 ≤0 则无交（没有球盖）
    warning('z=0 与旋转椭球无交（无球盖），因此没有与 x 轴的接触点。');           % 友好提示
    info = []; return;                                                        % 返回空
end
xc  = -Bx/(2*A);                                                              % 椭圆中心在 x 方向的偏移（y=0 截线）
Rx_e = sqrt(const_rhs / A);                                                   % 在 y=0 上的半径（x 方向）
x_p = xc + Rx_e;   % +x 接触点（y=0,z=0）                                     % 正向接触点
x_m = xc - Rx_e;   % -x 接触点（y=0,z=0）                                     % 负向接触点

% ====================== 3) 计算两处接触角（切平面 vs xy 平面） ======================
theta_xpos_deg = local_contact_angle_deg(x_p, 0, 0, a,b,c,h,co,si);          % +x 点处接触角（°）
theta_xneg_deg = local_contact_angle_deg(x_m, 0, 0, a,b,c,h,co,si);          % -x 点处接触角（°）

% ====================== 4) 计算“主轴/次轴”在 xz 平面的方向与端点 ======================
% 体坐标系下，y=0 截面椭圆的主轴方向分别沿 qx 与 qz；长度分别为 a 和 c。          % 原理说明
% 旋回到世界 xz 平面后，这两条轴的方向向量是 R_y(-alpha) 的两列：                % 线性变换保持直线
v_qx = [ co; -si ];                                                           % qx 轴在 xz 平面的方向（单位向量）
v_qz = [ si;  co ];                                                           % qz 轴在 xz 平面的方向（单位向量）
center_x = 0;                                                                 % 椭圆中心 x 坐标（由 qx=qz=0 → x=0）
center_z = -h;                                                                % 椭圆中心 z 坐标（由 qx=qz=0 → z=-h）
P_qx_plus  = [center_x; center_z] + a * v_qx;                                 % qx 轴正端点（长度 a）
P_qx_minus = [center_x; center_z] - a * v_qx;                                 % qx 轴负端点
P_qz_plus  = [center_x; center_z] + c * v_qz;                                 % qz 轴正端点（长度 c）
P_qz_minus = [center_x; center_z] - c * v_qz;                                 % qz 轴负端点
is_qx_major = (a >= c);                                                       % 判断哪条为长轴（主轴）：a≥c → qx 为主轴
% 备注：若 a==c，则 y=0 截面为圆，主/次轴等价；这里按 a≥c 时把 qx 记为“主轴”。    % 退化情形说明

% ====================== 5) 画图范围（包含曲线、接触点、主/次轴端点） ======================
x_min = min([x_param, x_m, x_p, P_qx_plus(1), P_qx_minus(1), P_qz_plus(1), P_qz_minus(1)]); % 收集所有 x
x_max = max([x_param, x_m, x_p, P_qx_plus(1), P_qx_minus(1), P_qz_plus(1), P_qz_minus(1)]); % 取范围
z_min = min([z_param, P_qx_plus(2), P_qx_minus(2), P_qz_plus(2), P_qz_minus(2)]);           % 收集所有 z
z_max = max([z_param, P_qx_plus(2), P_qx_minus(2), P_qz_plus(2), P_qz_minus(2)]);           % 取范围
pad_x = 0.1*(x_max - x_min + eps);                                            % 10% 边界留白（x）
pad_z = 0.1*(z_max - z_min + eps);                                            % 10% 边界留白（z）
x_range = [x_min - pad_x, x_max + pad_x];                                     % x 轴显示范围
z_range = [z_min - pad_z, z_max + pad_z];                                     % z 轴显示范围

% ====================== 6) 绘图（R2019a 友好） ======================
figure; hold on; grid on; axis equal;                                         % 开新图、开启网格、等比例
xlabel('x'); ylabel('z');                                                     % 坐标轴标签
title(sprintf('xz 截面 (a=%.4g, b=%.4g, c=%.4g, h=%.4g, \\alpha=%g^\\circ)', ...
              a, b, c, h, alpha_deg));                                        % 标题（显示参数）

% ---- 画坐标轴（虚线） ----
plot([x_range(1), x_range(2)], [0, 0], 'k--', 'LineWidth', 0.5);              % x 轴（z=0）
plot([0, 0], [z_range(1), z_range(2)], 'k--', 'LineWidth', 0.5);              % z 轴（x=0）

% ---- 画椭圆参数曲线 ----
h_param = plot(x_param, z_param, 'b-', 'LineWidth', 2);                        % 参数化得到的截线轮廓

% ---- 可选：叠加隐式等值线 F=1（检验/美观） ----
if doContour                                                                  % 如需 contour
    Nx = 400; Nz = 400;                                                       % 网格分辨率
    [X, Z] = meshgrid(linspace(x_range(1), x_range(2), Nx), ...               % 构网格
                      linspace(z_range(1), z_range(2), Nz));
    qxg = co.*X - si.*(Z + h);                                                % 反变换到体坐标 qx
    qzg = si.*X + co.*(Z + h);                                                % 反变换到体坐标 qz
    F = (qxg./a).^2 + (qzg./c).^2;                                            % y=0 时 F= (qx/a)^2 + (qz/c)^2
    contour(X, Z, F, [1, 1], 'LineWidth', 1.2, 'Color', [0 0.3 0.9]);         % 绘等值线 F=1（与参数曲线重合）
end

% ---- 标注椭圆中心 ----
h_center = plot(center_x, center_z, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r'); % 中心点 (0,-h)
text(center_x, center_z, sprintf('  中心 (0, %.4g)', -h), 'VerticalAlignment','bottom'); % 文本注释

% ---- 标注 ±x 接触点与接触角 ----
h_xp = plot(x_p, 0, 'md', 'MarkerSize', 8, 'MarkerFaceColor','m');           % +x 接触点
h_xm = plot(x_m, 0, 'gd', 'MarkerSize', 8, 'MarkerFaceColor','g');           % -x 接触点
text(x_p, 0, sprintf('  +x: x=%.4g, \\theta=%.3f^\\circ', x_p, theta_xpos_deg), ...
    'VerticalAlignment','bottom', 'Color','m');                               % +x 文本
text(x_m, 0, sprintf('  -x: x=%.4g, \\theta=%.3f^\\circ', x_m, theta_xneg_deg), ...
    'VerticalAlignment','top', 'Color','g');                                  % -x 文本

% ---- 新增：绘制主轴/次轴（贯穿中心，端点在椭圆上） ----
if is_qx_major                                                                % 若 a≥c，qx 轴为主轴
    col_major = [0.85 0 0]; col_minor = [0 0.5 0];                           % 主轴红色、次轴绿色
    name_major = '主轴'; name_minor = '次轴';                                  % 标签
else                                                                          % 否则 qz 轴为主轴
    col_major = [0.85 0 0]; col_minor = [0 0.5 0];                           % 同配色
    name_major = '主轴'; name_minor = '次轴';
end
% qx 轴线（长度 2a），用较粗线条
h_axis_qx = plot([P_qx_minus(1), P_qx_plus(1)], [P_qx_minus(2), P_qx_plus(2)], ...
                 '-', 'Color', is_qx_major*col_major + ~is_qx_major*col_minor, 'LineWidth', 2.2); % 颜色按主/次切换
% qz 轴线（长度 2c）
h_axis_qz = plot([P_qz_minus(1), P_qz_plus(1)], [P_qz_minus(2), P_qz_plus(2)], ...
                 '-', 'Color', ~is_qx_major*col_major + is_qx_major*col_minor, 'LineWidth', 2.2); % 另一条轴

% 在轴的正端点附近标注“主轴/次轴”和长度
if is_qx_major                                                                % 标注文字内容与位置
    text(P_qx_plus(1), P_qx_plus(2), sprintf('  %s (长度 a=%.4g)', name_major, a), ...
        'Color', col_major, 'VerticalAlignment','bottom');                    % qx 轴为主轴
    text(P_qz_plus(1), P_qz_plus(2), sprintf('  %s (长度 c=%.4g)', name_minor, c), ...
        'Color', col_minor, 'VerticalAlignment','top');                       % qz 轴为次轴
else
    text(P_qx_plus(1), P_qx_plus(2), sprintf('  %s (长度 a=%.4g)', name_minor, a), ...
        'Color', col_minor, 'VerticalAlignment','bottom');                    % qx 轴为次轴
    text(P_qz_plus(1), P_qz_plus(2), sprintf('  %s (长度 c=%.4g)', name_major, c), ...
        'Color', col_major, 'VerticalAlignment','top');                       % qz 轴为主轴
end

% ---- 图例（含：椭圆、坐标轴、中心、接触点、主轴/次轴） ----
h_dummy_x = plot(NaN,NaN,'k--');                                             % 虚线占位句柄（x 轴）
h_dummy_z = plot(NaN,NaN,'k--');                                             % 虚线占位句柄（z 轴）
legend([h_param, h_dummy_x, h_dummy_z, h_center, h_xp, h_axis_qx, h_axis_qz], ...
       {'椭圆截面','x轴','z轴','中心','接触点','轴(q_x方向)','轴(q_z方向)'}, 'Location','south'); % 统一图例

% ---- 布局收尾 ----
set(gcf, 'unit', 'centimeters', 'position', [3 5 16 14]);                    % 设定窗口尺寸（厘米）
xlim(x_range); ylim(z_range);                                                 % 应用显示范围
hold off;                                                                     % 释放 hold

% ====================== 7) 输出信息结构体（便于外部调用） ======================
info = struct();                                                              % 打包输出
info.x = x_param; info.z = z_param; info.t = t;                               % 参数曲线
info.center_xz = [center_x, center_z];                                        % 椭圆中心
info.x_contact_pos = [x_p, 0]; info.x_contact_neg = [x_m, 0];                 % ±x 接触点
info.theta_xpos_deg = theta_xpos_deg; info.theta_xneg_deg = theta_xneg_deg;   % 两处接触角
info.xc = xc; info.Rx_on_xy = Rx_e;                                           % xy 截面上的 x 向偏移与半径
info.axis_qx = [P_qx_minus.'; P_qx_plus.'];                                   % qx 轴两端点（2×2）
info.axis_qz = [P_qz_minus.'; P_qz_plus.'];                                   % qz 轴两端点（2×2）
info.is_qx_major = is_qx_major;                                               % 布尔：true → qx 为主轴
info.alpha_deg = alpha_deg; info.a=a; info.b=b; info.c=c; info.h=h;           % 备查参数
end                                                                           % 函数结束

% ---------------------- 辅助：接触角（切平面与 xy 平面夹角，单位：度） ----------------------
function theta_deg = local_contact_angle_deg(x,y,z,a,b,c,h,co,si)             % 在给定点 (x,y,z) 求接触角
qx =  co*x - si*(z + h);                                                       % 体坐标 qx = cos* x - sin*(z+h)
qy =  y;                                                                       % 体坐标 qy = y（截面 y=0 时此项为 0）
qz =  si*x + co*(z + h);                                                       % 体坐标 qz = sin* x + cos*(z+h)
nx = 2*((qx/a^2)*co + (qz/c^2)*si);                                           % ∇F 的 x 分量（链式法则）
ny = 2*( qy/b^2 );                                                             % ∇F 的 y 分量
nz = 2*( -(qx/a^2)*si + (qz/c^2)*co);                                         % ∇F 的 z 分量
nn = sqrt(nx.^2 + ny.^2 + nz.^2);                                             % 法向模长
cospsi = max(min(nz./nn,1),-1);                                               % 与 z 轴夹角的余弦（数值钳制避免 >1）
theta_deg = rad2deg_local(acos(abs(cospsi)));                                 % 接触角 = 切平面与 xy 平面夹角 = arccos(|n·k|/||n||)
end                                                                           % 辅助函数结束

% ---------------------- 小工具：角度转换（避免调用全局 deg2rad/rad2deg） ----------------------
function r = deg2rad_local(d), r = d*pi/180; end                               % 度→弧度
function d = rad2deg_local(r), d = r*180/pi; end                               % 弧度→度

%%
% function info = plot_xz_section(a,b,c,h,alpha_deg,npts, doContour)
% if nargin < 6 || isempty(npts),     npts = 1000; end
% if nargin < 7 || isempty(doContour), doContour = true; end
% 
% alpha = deg2rad_local(alpha_deg);
% co = cos(alpha); si = sin(alpha);
% 
% % 参数化（y=0）： qx=a cos t, qz=c sin t -> [x; z+h] = R_y(-alpha)[qx; qz]
% t  = linspace(0, 2*pi, npts+1); t(end) = [];
% qx = a*cos(t); qz = c*sin(t);
% x_param =  co*qx + si*qz;
% z_param = -si*qx + co*qz - h;
% 
% % 与 x 轴的接触点（来自 xy 平面椭圆解析）
% A  = (co^2)/a^2 + (si^2)/c^2;
% Bx = 2*h*si*co*(1/c^2 - 1/a^2);
% K  = h^2*(si^2/a^2 + co^2/c^2);
% const_rhs = (Bx^2)/(4*A) - (K - 1);
% if const_rhs <= 0
%     warning('z=0 与旋转椭球无交（无球盖），无接触点。'); info=[]; return;
% end
% xc  = -Bx/(2*A);
% Rx_e = sqrt(const_rhs / A);
% x_p = xc + Rx_e;   % +x
% x_m = xc - Rx_e;   % -x
% 
% % 两处接触角（切平面与 xy 平面夹角）
% theta_xpos_deg = local_contact_angle_deg(x_p, 0, 0, a,b,c,h,co,si);
% theta_xneg_deg = local_contact_angle_deg(x_m, 0, 0, a,b,c,h,co,si);
% 
% % 画图范围
% x_min = min([x_param, x_m, x_p]); x_max = max([x_param, x_m, x_p]);
% z_min = min(z_param);             z_max = max(z_param);
% pad_x = 0.1*(x_max - x_min + eps);
% pad_z = 0.1*(z_max - z_min + eps);
% x_range = [x_min - pad_x, x_max + pad_x];
% z_range = [z_min - pad_z, z_max + pad_z];
% 
% % 图形
% figure; hold on; grid on; axis equal;
% xlabel('x'); ylabel('z');
% title(sprintf('椭球在xz平面截面 (a=%.1f, b=%.1f, c=%.1f, h=%.1f, \\alpha=%.0f°)', ...
%               a, b, c, h, alpha_deg));
% 
% % 坐标轴（虚线）
% plot([x_range(1), x_range(2)], [0, 0], 'k--', 'LineWidth', 0.5);
% plot([0, 0], [z_range(1), z_range(2)], 'k--', 'LineWidth', 0.5);
% 
% % 中心
% center_x = 0; center_z = -h;
% h_center = plot(center_x, center_z, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
% text(center_x, center_z, sprintf(' 中心 (0, %.1f)', -h), 'VerticalAlignment', 'bottom');
% 
% % 截线（参数曲线）
% h_param = plot(x_param, z_param, 'b-', 'LineWidth', 2);
% 
% % 可选：隐式等值线（F=1）
% if doContour
%     Nx = 400; Nz = 400;
%     [X, Z] = meshgrid(linspace(x_range(1), x_range(2), Nx), ...
%                       linspace(z_range(1), z_range(2), Nz));
%     qxg = co.*X - si.*(Z + h);
%     qzg = si.*X + co.*(Z + h);
%     F = (qxg./a).^2 + (qzg./c).^2;  % y=0 -> qy=0
%     contour(X, Z, F, [1, 1], 'LineWidth', 2, 'Color', 'b');
% end
% 
% % 接触点与注释
% h_xp = plot(x_p, 0, 'md', 'MarkerSize', 8, 'MarkerFaceColor','m');
% h_xm = plot(x_m, 0, 'gd', 'MarkerSize', 8, 'MarkerFaceColor','g');
% text(x_p, 0, sprintf('  +x: x=%.4f, \\theta=%.3f°', x_p, theta_xpos_deg), 'VerticalAlignment','bottom', 'Color','m');
% text(x_m, 0, sprintf('  -x: x=%.4f, \\theta=%.3f°', x_m, theta_xneg_deg), 'VerticalAlignment','top', 'Color','g');
% 
% legend([h_param, plot(NaN,NaN,'k--'), plot(NaN,NaN,'k--'), h_center, h_xp], ...
%        {'椭球截面','x轴','z轴','椭球中心','交点'}, 'Location','best');
% 
% set(gcf, 'unit', 'centimeters', 'position', [5 5 15 14.4]);
% xlim(x_range); ylim(z_range); hold off;
% 
% % 输出
% info = struct();
% info.x = x_param; info.z = z_param; info.t = t;
% info.center_xz = [center_x, center_z];
% info.x_contact_pos = [x_p, 0];
% info.x_contact_neg = [x_m, 0];
% info.theta_xpos_deg = theta_xpos_deg;
% info.theta_xneg_deg = theta_xneg_deg;
% info.xc = xc; info.Rx_on_xy = Rx_e;
% info.alpha_deg = alpha_deg; info.a=a; info.b=b; info.c=c; info.h=h;
% end
% 
% % 局部：接触角（切平面-xy 平面）计算
% function theta_deg = local_contact_angle_deg(x,y,z,a,b,c,h,co,si)
% qx =  co*x - si*(z + h);
% qy =  y;
% qz =  si*x + co*(z + h);
% nx = 2*((qx/a^2)*co + (qz/c^2)*si);
% ny = 2*( qy/b^2 );
% nz = 2*( -(qx/a^2)*si + (qz/c^2)*co);
% nn = sqrt(nx.^2 + ny.^2 + nz.^2);
% cospsi = max(min(nz./nn,1),-1);
% theta_deg = rad2deg_local(acos(abs(cospsi)));
% end
% 
% % 小工具
% function r = deg2rad_local(d), r = d*pi/180; end
% function d = rad2deg_local(r), d = r*180/pi; end


