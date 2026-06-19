% 主函数：设置参数并调用计算/绘图
clear all
close all

% 
% compute_and_plot_contact_angles(1,2,2,0.5,30,200, 200, 200, true)
% plot_xz_section(a,b,c,h,alpha_deg,npts, doContour)

volume  = 0.5e-9; %m^3 0.5uL
% volume1  = 3.3e-9; %m^3 0.5uL

sigma   = 27.5e-3; %N/m 27.5 mN/m
t_0  = 35/180*pi; %35 degrees
t_a  = 37;
t_r  = 33;

Ts = 33/180*pi;
Ts_A = 35.5/180*pi;
Ts_R = 30.3/180*pi;

Tp = 37.1/180*pi;
Tp_A = 40.0/180*pi;
Tp_R = 34.7/180*pi;


radius_0  = ((3*volume)/(pi*(2+cos(t_0))*(1-cos(t_0))^2))^(1/3);
radius_r   = radius_0*sin(t_0);

BA = pi*radius_r^2;

surface_area_0=2*pi*(radius_0)^2*(1-cos(t_0));


% ======= 示例参数（可改） =======
a = radius_0;         % x 方向半轴
b = radius_0;         % y 方向半轴
c = radius_0;         % z 方向半轴
h = radius_0*cos(t_0);         % 球心到平面 z=0 的竖直距离（球心在 (0,0,-h)）

alpha_deg = 0;  % 围绕 y 轴旋转角度（度）

N = 1000;        % 椭圆边界采样点数（接触角/周长用）
Nr = 200;        % 体积/面积数值积分的 r 方向细分
Nt = 720;        % 体积/面积数值积分的 t 方向细分

% ======= 计算 + 绘图 =======
% out = compute_and_plot_contact_angles(a,b,c,h,alpha_deg,N,Nr,Nt);
% 以当前 out 作为目标（你也可以换成真实目标数值）
targets = struct();
targets.cap_volume     = volume;
targets.cap_area       = surface_area_0;
targets.Ry             = radius_r;
targets.Rx             = radius_r*1.1;

% targets.alpha_deg      = 45;
% targets.theta_max_deg  = t_a;
% targets.theta_min_deg  = t_r;

% 你的初值与边界（如不传，将使用下列默认）
init = [a, b, c, h, alpha_deg];        % a b c h alpha_deg
lb   = [a/2, b/2, c/2, -2*h, 0];
ub   = [a*2, b*2, c*2, 2*h, 90];

% 权重与计算精度（可按需调）1
% opts_fit = struct('N',720,'Nr',240,'Nt',720, ...
%                   'weights', struct('wV',1,'wS',1,'wRy',1,'wTmax',1,'wTmin',1),...
%                   'verbose', true);

% 2 
% opts_fit = struct( ...
%     'N',360,'Nr',120,'Nt',360, ...               % 拟合阶段分辨率
%     'weights', struct('wV',10,'wS',10,'wRy',1,'wRx',1), ... % 强化 V/S
%     'verbose',true);

% 3
% opts_fit = struct( ...
%     'N',360,'Nr',120,'Nt',360, ...
%     'weights', struct('wV',10,'wS',10,'wRy',1,'wRx',5,'wIso',15), ...
%     'useIso', true, ...
%     'verbose', true);

opts_fit = struct( ...
    'N',360,'Nr',120,'Nt',360, ...
    'weights', struct('wV',10,'wS',10,'wRy',1,'wRx',1,'wPosNeg',7), ...
    'margin_deg', 0.0, ...
    'exclude_eps', 1e-3, ...
    'verbose', true);

% 误差策略：V/S 极严，其它放宽；并提高 V/S 权重
% opts_fit = struct( ...
%   'N',360,'Nr',120,'Nt',360, ...
%   'adaptive',false, ...
%   'weights', struct('wV',10,'wS',10,'wRy',0.5,'wTmax',0.5,'wTmin',0.5), ...
%   'tol', struct( ...
%       'rel', struct('V',1e-3,'S',1e-3,'Ry',5e-2,'Tmax',5e-2,'Tmin',5e-2), ...
%       'abs', struct('V',0,'S',0,'Ry',0,'Tmax',0.2,'Tmin',0.2), ...
%       'deadzone', true), ...
%   'verbose', true);


% fitres = fit_caps_from_targets(targets, init, lb, ub, opts_fit); % fit for V A Ry theta_a theta_R
fitres = fit_caps_from_targets_3(targets, init, lb, ub, opts_fit); % fit for V A Ry Rx
% 
% fprintf('\n===== 拟合后关键角度 =====\n');
% fprintf('phi_deg(out.idx_max) = %.3f°\n', fitres.phi_max_deg);
% fprintf('phi_deg(out.idx_min) = %.3f°\n', fitres.phi_min_deg);

%%
% 若需查看拟合后的曲线图：
out=compute_and_plot_contact_angles( ...
    fitres.best_params.a, fitres.best_params.b, fitres.best_params.c, ...
    fitres.best_params.h, fitres.best_params.alpha_deg, ...
    720, 240, 720, true);

% ======= 打印结果 =======
if ~isempty(out)
%     fprintf('\n===== 计算结果 =====\n');
    fprintf('椭圆半径:  Rx = %.4f,  Ry = %.4f\n', out.Rx, out.Ry);
%     fprintf('周长（Ramanujan）: %.6f\n', out.perimeter_ramanujan);
%     fprintf('周长（数值积分）  : %.6f\n', out.perimeter_numeric);
%     fprintf('平均接触角（弧长加权）: %.4f°\n', out.theta_avg_deg);
%     fprintf('最大接触角: %.4f°，位置 (x=%.4f, y=%.4f), φ=%.2f°\n', ...
%         out.theta_max_deg, out.x(out.idx_max), out.y(out.idx_max), out.phi_deg(out.idx_max));
%     fprintf('最小接触角: %.4f°，位置 (x=%.4f, y=%.4f), φ=%.2f°\n', ...
%         out.theta_min_deg, out.x(out.idx_min), out.y(out.idx_min), out.phi_deg(out.idx_min));
%     fprintf('椭球盖体积 V_cap = %.6f\n', out.cap_volume);
%     fprintf('椭球盖表面积 S_cap = %.6f\n', out.cap_area);
end

% ======= 画 xz 截面并标注正/负 x 接触点与接触角 =======
sec_info = plot_xz_section(...
    fitres.best_params.a, fitres.best_params.b, fitres.best_params.c, ...
    fitres.best_params.h, fitres.best_params.alpha_deg, ...
    1000);
if ~isempty(sec_info)
    fprintf('xz 平面 +x 接触点接触角: %.4f°\n', sec_info.theta_xpos_deg);
    fprintf('xz 平面 -x 接触点接触角: %.4f°\n', sec_info.theta_xneg_deg);
end
%%
fitres.best_params.alpha_deg=fitres.best_params.alpha_deg+25;

out=compute_and_plot_contact_angles( ...
    fitres.best_params.a, fitres.best_params.b, fitres.best_params.c, ...
    fitres.best_params.h, fitres.best_params.alpha_deg, ...
    720, 240, 720, true);
sec_info = plot_xz_section(...
    fitres.best_params.a, fitres.best_params.b, fitres.best_params.c, ...
    fitres.best_params.h, fitres.best_params.alpha_deg, ...
    1000);



