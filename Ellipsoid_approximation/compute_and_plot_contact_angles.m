function out = compute_and_plot_contact_angles(a,b,c,h,alpha_deg,N, Nr, Nt, doPlot)
% 旋转椭球 (a,b,c)，球心(0,0,-h)，绕 y 轴旋转 alpha_deg（度）
% 计算：xy平面截线、接触角分布（及弧长加权均值）、椭圆周长、球盖体积/表面积
% —— 数值精度由 N / Nr / Nt 控制（拟合时可小些，最终评估/出图用大些）

if nargin < 6 || isempty(N),  N  = 720; end
if nargin < 7 || isempty(Nr), Nr = max(120, round(N/6)); end
if nargin < 8 || isempty(Nt), Nt = max(360, round(N));   end
if nargin < 9 || isempty(doPlot), doPlot = true; end

alpha = deg2rad_local(alpha_deg);
cosa = cos(alpha); sina = sin(alpha);

% --- xy平面的截线（z=0）是椭圆：A x^2 + C y^2 + Bx x + (K-1)=0 ---
A  = (cosa^2)/a^2 + (sina^2)/c^2;
C  = 1/b^2;
Bx = 2*h*sina*cosa*(1/c^2 - 1/a^2);
K  = h^2*(sina^2/a^2 + cosa^2/c^2);

const_rhs = (Bx^2)/(4*A) - (K - 1);
if const_rhs <= 0
    warning('z=0 与旋转椭球无交（无球盖）。检查 a,b,c,h,alpha。');
    out = []; return;
end
xc  = -Bx/(2*A);
Rx2 = const_rhs / A;
Ry2 = const_rhs / C;
if Rx2 <= 0 || Ry2 <= 0
    warning('得到的椭圆半轴非正。'); out=[]; return;
end
Rx = sqrt(Rx2); Ry = sqrt(Ry2);

% --- 椭圆周长（Ramanujan 近似 + 数值弧长）---
P_ram = pi*(3*(Rx+Ry) - sqrt((3*Rx+Ry)*(Rx+3*Ry)));

% --- 采样边界并计算接触角 ---
t = linspace(0, 2*pi, N+1); t(end) = [];
x = xc + Rx*cos(t);   y = Ry*sin(t);   z = zeros(size(x));

% 椭球隐式 F=qx^2/a^2 + qy^2/b^2 + qz^2/c^2 - 1 = 0，q=R_y(-alpha)[x,y,z+h]
qx =  cosa.*x - sina.*(z + h);
qy =  y;
qz =  sina.*x + cosa.*(z + h);

% 法向 n=∇F，切平面与 xy 平面夹角 = acos(|n·k|/||n||)，k=(0,0,1)
nx = 2*((qx./a.^2)*cosa + (qz./c.^2)*sina);
ny = 2*( qy./b.^2 );
nz = 2*( -(qx./a.^2)*sina + (qz./c.^2)*cosa);
nnorm  = sqrt(nx.^2 + ny.^2 + nz.^2);
cospsi = max(min(nz./nnorm,1),-1);
psi_rad   = acos(abs(cospsi));
theta_deg = rad2deg_local(psi_rad);

% 极角与极值
phi = atan2(y, x);
phi_deg = mod(rad2deg_local(phi), 360);
[theta_max_deg, idx_max] = max(theta_deg);
[theta_min_deg, idx_min] = min(theta_deg);

% --- 数值周长 + 弧长加权平均接触角 ---
dx = diff([x, x(1)]);  dy = diff([y, y(1)]);
ds = hypot(dx, dy);
P_num = sum(ds);
theta_seg     = 0.5*(psi_rad + psi_rad([2:end,1]));   % 梯形法
theta_avg_rad = sum(theta_seg .* ds) / P_num;
theta_avg_deg = rad2deg_local(theta_avg_rad);

% --- 椭球盖体积/表面积（数值积分）---
% 椭圆域参数化：x=xc+Rx*r*cosT, y=Ry*r*sinT, r∈[0,1], T∈[0,2π)
r = linspace(0,1,Nr);
T = linspace(0,2*pi,Nt+1); T(end) = [];
[rr, TT] = ndgrid(r, T);
XX = xc + Rx*rr.*cos(TT);
YY =      Ry*rr.*sin(TT);

% 对每个 (x,y)：解上支 z≥0：Azz z^2 + Bz z + Cz = 0
Azz = (sina^2)/a^2 + (cosa^2)/c^2;
cx = cosa*XX; sx = sina*XX; sh = sina*h; ch = cosa*h;
Bz = 2*( -(cx - sh).*sina / a^2 + (sx + ch).*cosa / c^2 );
Cz = ((cx - sh).^2)/a^2 + (YY.^2)/b^2 + ((sx + ch).^2)/c^2 - 1;
disc = Bz.^2 - 4*Azz.*Cz; disc = max(disc, 0);
Zup  = (-Bz + sqrt(disc)) ./ (2*Azz);
Zup(disc==0) = max(Zup(disc==0), 0);
Zup = max(Zup, 0);

% 体积：V = ∬ Zup dxdy = ∬ Zup * (Rx*Ry*r) dr dT
J = Rx*Ry.*rr;
V_cap = trapz(T, trapz(r, Zup .* J, 1));

% 表面积：S = ∬ (1/|cosψ|) dxdy
qx_i =  cosa.*XX - sina.*(Zup + h);
qy_i =  YY;
qz_i =  sina.*XX + cosa.*(Zup + h);
nx_i = 2*((qx_i./a.^2)*cosa + (qz_i./c.^2)*sina);
ny_i = 2*( qy_i./b.^2 );
nz_i = 2*( -(qx_i./a.^2)*sina + (qz_i./c.^2)*cosa);
nn_i = sqrt(nx_i.^2 + ny_i.^2 + nz_i.^2);
cospsi_i = max(min(nz_i ./ nn_i, 1), -1);
S_cap = trapz(T, trapz(r, (1./abs(cospsi_i)) .* J, 1));

% --- 绘图（R2019a：用 subplot）---
if doPlot
    figure('Name','椭圆球盖的接触角分布','Color','w');
    % (1) xy 平面截线 + 接触角着色
    subplot(1,2,1); hold on; axis equal; grid on;
    scatter(x, y, 12, theta_deg, 'filled');
    plot(x, y, 'k-', 'LineWidth', 1.0);
    plot(x(idx_max), y(idx_max), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
    plot(x(idx_min), y(idx_min), 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 6);
    text(x(idx_max), y(idx_max), sprintf(' 最大 %.2f°', theta_max_deg), ...
        'VerticalAlignment','bottom','HorizontalAlignment','left');
    text(x(idx_min), y(idx_min), sprintf(' 最小 %.2f°', theta_min_deg), ...
        'VerticalAlignment','top','HorizontalAlignment','right');
    xlabel('x'); ylabel('y'); title('xy 平面截线（接触角着色）');
    cb = colorbar; ylabel(cb,'接触角 \theta (°)');

    % (2) 接触角随极角
    subplot(1,2,2); hold on; grid on;
    [phi_sort, order] = sort(phi_deg); theta_sort = theta_deg(order);
    plot(phi_sort, theta_sort, '-', 'LineWidth', 1.4);
    yline(theta_avg_deg, '--', sprintf('\\theta_{avg}=%.3f°', theta_avg_deg), 'LineWidth', 1.0);
    plot(phi_deg(idx_max), theta_deg(idx_max), 'ro', 'MarkerFaceColor','r', 'MarkerSize',6);
    plot(phi_deg(idx_min), theta_deg(idx_min), 'bo', 'MarkerFaceColor','b', 'MarkerSize',6);
    xlim([0 360]); xlabel('极角 \phi (°)'); ylabel('接触角 \theta (°)');
    title('接触角 \theta 随极角 \phi 的分布');
    
    set(gcf, 'unit', 'centimeters', 'position', [20 5 30 15]);
end

% --- 输出 ---
out = struct();
out.x = x; out.y = y; out.z = z;
out.theta_deg = theta_deg;
out.theta_avg_deg = theta_avg_deg;
out.phi_deg = phi_deg;
out.idx_max = idx_max; out.idx_min = idx_min;
out.theta_max_deg = theta_max_deg; out.theta_min_deg = theta_min_deg;
out.xc = xc; out.Rx = Rx; out.Ry = Ry;
out.perimeter_ramanujan = P_ram;
out.perimeter_numeric   = P_num;
out.alpha_deg = alpha_deg; out.a=a; out.b=b; out.c=c; out.h=h; out.N=N;
out.cap_volume = V_cap; out.cap_area = S_cap;
out.Nr = Nr; out.Nt = Nt;
end

% --- 小工具：角度转换 ---
function r = deg2rad_local(d), r = d*pi/180; end
function d = rad2deg_local(r), d = r*180/pi; end


%%
% function out = compute_and_plot_contact_angles(a,b,c,h,alpha_deg,N, Nr, Nt, doPlot)
% % 计算旋转椭球与 xy 平面截线与接触角分布、周长（近似+数值）、
% % 椭球盖体积/表面积，并可选择绘图。
% %
% % 新增参数:
% %   doPlot (可选, 默认 true): 是否绘图
% %
% % 椭球： (qx/a)^2 + (qy/b)^2 + (qz/c)^2 = 1，
% % q = R_y(-alpha) * [x, y, z+h]^T，alpha 为绕 y 轴旋转角（度）。
% 
% if nargin < 6 || isempty(N),  N  = 720; end
% if nargin < 7 || isempty(Nr), Nr = max(120, round(N/6)); end
% if nargin < 8 || isempty(Nt), Nt = max(360, round(N));   end
% if nargin < 9 || isempty(doPlot), doPlot = true; end
% 
% alpha = deg2rad_local(alpha_deg);
% cosa = cos(alpha); sina = sin(alpha);
% 
% % ---------- 椭圆（z=0 截线） ----------
% % 对 (x,y,0): qx = c*x - s*h, qy = y, qz = s*x + c*h
% A  = (cosa^2)/a^2 + (sina^2)/c^2;                 
% C  = 1/b^2;                                       
% Bx = 2*h*sina*cosa*(1/c^2 - 1/a^2);               
% K  = h^2*(sina^2/a^2 + cosa^2/c^2);               
% 
% const_rhs = (Bx^2)/(4*A) - (K - 1);
% if const_rhs <= 0
%     warning('z=0 与旋转椭球无交（无球盖）。请检查 a,b,c,h,alpha 参数是否合理。');
%     out = []; return;
% end
% 
% xc  = -Bx/(2*A);
% Rx2 = const_rhs / A;
% Ry2 = const_rhs / C;
% if Rx2 <= 0 || Ry2 <= 0
%     warning('计算得到的椭圆半轴为非正值，可能无交或参数异常。');
%     out = []; return;
% end
% Rx = sqrt(Rx2); Ry = sqrt(Ry2);
% 
% % 椭圆周长（Ramanujan 第二公式）
% P_ram = pi*(3*(Rx+Ry) - sqrt((3*Rx+Ry)*(Rx+3*Ry)));
% 
% % ---------- 截线参数化 & 接触角（边界） ----------
% t = linspace(0, 2*pi, N+1); t(end) = [];
% x = xc + Rx*cos(t);   y = Ry*sin(t);   z = zeros(size(x));
% 
% % 法向与接触角（在边界 z=0 上）
% qx =  cosa.*x - sina.*(z + h);
% qy =  y;
% qz =  sina.*x + cosa.*(z + h);
% 
% nx = 2*((qx./a.^2)*cosa + (qz./c.^2)*sina);
% ny = 2*( qy./b.^2 );
% nz = 2*( -(qx./a.^2)*sina + (qz./c.^2)*cosa);
% 
% nnorm  = sqrt(nx.^2 + ny.^2 + nz.^2);
% cospsi = max(min(nz./nnorm,1),-1);
% psi_rad    = acos(abs(cospsi));     % 切平面与 xy 平面夹角
% theta_deg  = rad2deg_local(psi_rad);
% 
% % 极角与极值
% phi = atan2(y, x);
% phi_deg = mod(rad2deg_local(phi), 360);
% [theta_max_deg, idx_max] = max(theta_deg);
% [theta_min_deg, idx_min] = min(theta_deg);
% 
% % ---------- 接触角的弧长加权平均（沿边界） ----------
% dx = diff([x, x(1)]);
% dy = diff([y, y(1)]);
% ds = hypot(dx, dy);
% P_num = sum(ds);
% theta_seg     = 0.5*(psi_rad + psi_rad([2:end,1]));   % 段上角度梯形平均（弧度）
% theta_avg_rad = sum(theta_seg .* ds) / P_num;
% theta_avg_deg = rad2deg_local(theta_avg_rad);
% 
% % ---------- 椭球盖体积与表面积（数值积分） ----------
% % 椭圆域参数化：x=xc+Rx*r*cosT, y=Ry*r*sinT, r∈[0,1], T∈[0,2π)
% r = linspace(0,1,Nr);
% T = linspace(0,2*pi,Nt+1); T(end) = [];
% [rr, TT] = ndgrid(r, T);
% 
% XX = xc + Rx*rr.*cos(TT);
% YY =      Ry*rr.*sin(TT);
% 
% % 对每个 (x,y) 求 z≥0 的上支根
% Azz = (sina^2)/a^2 + (cosa^2)/c^2;
% cx = cosa*XX; sx = sina*XX; sh = sina*h; ch = cosa*h;
% Bz = 2*( -(cx - sh).*sina / a^2 + (sx + ch).*cosa / c^2 );
% Cz = ((cx - sh).^2)/a^2 + (YY.^2)/b^2 + ((sx + ch).^2)/c^2 - 1;
% 
% disc = Bz.^2 - 4*Azz.*Cz;
% disc = max(disc, 0);
% Zup  = (-Bz + sqrt(disc)) ./ (2*Azz);
% Zup(disc==0) = max(Zup(disc==0), 0);
% Zup = max(Zup, 0);
% 
% % 体积 / 表面积
% J = Rx*Ry.*rr;
% V_cap = trapz(T, trapz(r, Zup .* J, 1));
% 
% qx_i =  cosa.*XX - sina.*(Zup + h);
% qy_i =  YY;
% qz_i =  sina.*XX + cosa.*(Zup + h);
% 
% nx_i = 2*((qx_i./a.^2)*cosa + (qz_i./c.^2)*sina);
% ny_i = 2*( qy_i./b.^2 );
% nz_i = 2*( -(qx_i./a.^2)*sina + (qz_i./c.^2)*cosa);
% nn_i = sqrt(nx_i.^2 + ny_i.^2 + nz_i.^2);
% cospsi_i = max(min(nz_i ./ nn_i, 1), -1);
% 
% S_cap = trapz(T, trapz(r, (1./abs(cospsi_i)) .* J, 1));
% 
% % ---------- 绘图（可关） ----------
% if doPlot
%     figure('Name','椭圆球盖的接触角分布','Color','w');
% %     tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
%     ax1 = subplot(1,2,1); hold(ax1,'on'); axis(ax1,'equal'); grid(ax1,'on');
%     ax2 = subplot(1,2,2); hold(ax2,'on'); grid(ax2,'on');
% 
%     % (1) xy 平面截线 + 接触角着色
% %     nexttile; hold on; axis equal; grid on;
%     axes(ax1);
%     scatter(x, y, 12, theta_deg, 'filled');
%     plot(x, y, 'k-', 'LineWidth', 1.0);
%     plot(x(idx_max), y(idx_max), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
%     plot(x(idx_min), y(idx_min), 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 6);
%     text(x(idx_max), y(idx_max), sprintf(' 最大 %.2f°', theta_max_deg), ...
%         'VerticalAlignment','bottom','HorizontalAlignment','left');
%     text(x(idx_min), y(idx_min), sprintf(' 最小 %.2f°', theta_min_deg), ...
%         'VerticalAlignment','top','HorizontalAlignment','left');
%     xlabel('x'); ylabel('y'); title('xy 平面截线（接触角着色）');
%     cb = colorbar; ylabel(cb,'接触角 \theta (°)');
% 
%     % (2) 接触角随极角
% %     nexttile; hold on; grid on;
%     axes(ax2);
%     [phi_sort, order] = sort(phi_deg); theta_sort = theta_deg(order);
%     plot(phi_sort, theta_sort, '-', 'LineWidth', 1.4);
%     yline(theta_avg_deg, '--', sprintf('\\theta_{avg}=%.3f°', theta_avg_deg), 'LineWidth', 1.0);
%     plot(phi_deg(idx_max), theta_deg(idx_max), 'ro', 'MarkerFaceColor','r', 'MarkerSize',6);
%     plot(phi_deg(idx_min), theta_deg(idx_min), 'bo', 'MarkerFaceColor','b', 'MarkerSize',6);
%     xlim([0 360]); xlabel('极角 \phi (°)'); ylabel('接触角 \theta (°)');
%     title('接触角 \theta 随极角 \phi 的分布');
% end
% 
% set(gcf, 'unit', 'centimeters', 'position', [20 5 30 15]);
% 
% % ---------- 输出 ----------
% out = struct();
% out.x = x; out.y = y; out.z = z;
% out.theta_deg = theta_deg;              
% out.theta_avg_deg = theta_avg_deg;      
% out.phi_deg = phi_deg;
% out.idx_max = idx_max; out.idx_min = idx_min;
% out.theta_max_deg = theta_max_deg; out.theta_min_deg = theta_min_deg;
% out.xc = xc; out.Rx = Rx; out.Ry = Ry;
% out.perimeter_ramanujan = P_ram;
% out.perimeter_numeric   = P_num;
% out.alpha_deg = alpha_deg; out.a=a; out.b=b; out.c=c; out.h=h; out.N=N;
% out.cap_volume = V_cap; out.cap_area = S_cap;
% out.Nr = Nr; out.Nt = Nt;
% end
% 
% % % ------- 辅助：角度/弧度 -------
% function r = deg2rad_local(d), r = d*pi/180; end
% function d = rad2deg_local(r), d = r*180/pi; end


