function Plot_energy_re_2(x,y,z,v)

figure;

% --- Grid & interpolation ---
xq = linspace(min(x), max(x), 100);
yq = linspace(min(y), max(y), 100);
[X, Y] = meshgrid(xq, yq);
Z = griddata(x, y, z, X, Y, 'linear');

% --- Filled contour map ---
contourLevels = -5e-6:0.1e-6:5e-6;
% contourLevels = 0;
contour(X, Y, Z, contourLevels, 'LineStyle', 'none');
hold on;

% 顶层黑线（略细，形成黑边）
% contour(X, Y, Z, lineLv, ...
%     'LineColor', 'k', 'LineStyle','--', 'LineWidth', 1.5, ...
%     'Clipping','off');

% --- Hidden surface ---
p1 = surf(X, Y, Z); set(p1, 'LineStyle', 'none');

Emin = -7e-8; Emax = 7e-8;

% A. 设置映射范围（推荐）：影响颜色映射
caxis([Emin Emax]);

% % --- Axes appearance ---
view(2);
ax = gca;
set(ax, 'FontName','Helvetica', 'FontSize',16, ...
    'LineWidth',2, 'Box','on', ...
    'XLim',[0 1], 'YLim',[0 1], ...
    'XTick',0:0.2:1, 'YTick',0:0.2:1, ...
    'TickLength', [0.035 0.035], ...
    'TickDir','in', 'Layer','top', ...
    'Visible','on');              % 确保坐标轴可见
axis(ax, 'equal');                   % 等比例
% colormap('parula');
% colormap('turbo');

%%
% ------- 非线性 colormap：中心平缓，两侧陡峭 -------

Emin = -7.1e-8;
Emax =  7.1e-8;
Ea   =  3e-8;   % 内陡峭区间边界
Eb   =  5.9e-8;   % 中间平缓区间边界

N = 512;
baseMap = turbo(N);           % 原始 colormap
t = linspace(0, 1, N);        % 线性色轴

% 把物理值区间映射到 [0,1] 上的位置（对 colorbar 来说是线性的）
ta = (Ea - Emin) / (Emax - Emin);   % +2e-8 所在位置
tb = (Eb - Emin) / (Emax - Emin);   % +4e-8 所在位置
t_center = 0.5;

t_a_neg = 1 - ta;   % -2e-8
t_b_neg = 1 - tb;   % -4e-8

% 给三个区间设置权重：越大=颜色越密=越“陡”
w_outer = 3.0;      % |E|在[4e-8, 7e-8] 陡
w_mid   = 0.8;      % |E|在[2e-8, 4e-8] 平缓
w_inner = 1.5;      % |E|在[0,   2e-8] 稍陡（可调）

% 计算单侧（0.5 左侧）各段长度
L_outer = t_b_neg - 0;
L_mid   = t_a_neg - t_b_neg;
L_inner = t_center - t_a_neg;

S_out  = w_outer * L_outer;
S_mid  = w_mid   * L_mid;
S_in   = w_inner * L_inner;
S_half = S_out + S_mid + S_in;
S_tot  = 2 * S_half;          % 全区间归一化因子

s = zeros(size(t));

% 左半边直接按权重积分
for i = 1:N
    ti = t(i);
    if ti <= 0.5
        if ti <= t_b_neg
            F = w_outer * (ti - 0);
        elseif ti <= t_a_neg
            F = S_out + w_mid * (ti - t_b_neg);
        else
            F = S_out + S_mid + w_inner * (ti - t_a_neg);
        end
        s(i) = F / S_tot;
    else
        % 右半边利用对称性
        j = N + 1 - i;        % 镜像索引
        s(i) = 1 - s(j);
    end
end

% 用非线性位置 s 采样原始 colormap
nonlinMap = interp1(t, baseMap, s, 'linear');
colormap(nonlinMap);
%%

xlabel('\phi_L','Interpreter','tex','FontSize',16);
ylabel('\phi_G','Interpreter','tex','FontSize',16);

title({['$a= ', num2str(v), ' \mathrm{m/s^2}$']}, ...
    'FontSize',16,'Interpreter','latex');

% --- Contour lines: dashed; middle level thicker ---
% lw = get(ax,'LineWidth');
% lw = 2;
% 
% contour3(X, Y, Z, contourLevels, ...
%     'LineColor','k','LineStyle','--','LineWidth',lw);

% validZ = Z(~isnan(Z));
% if ~isempty(validZ)
%     midLevel = (min(validZ) + max(validZ)) / 2;
%     contour3(X, Y, Z, [midLevel midLevel], ...
%              'LineColor','k','LineStyle','--','LineWidth',2*lw);
% end

% --- Make sure axes are ON before colorbar ---
axis(ax, 'on');

%%
% --- Leave room for the colorbar (避免被挤出图外) ---
outerPos = get(ax,'OuterPosition');    % [x y w h] in normalized units
pos      = get(ax,'Position');
pos(3)   = pos(3)*0.85;                % 收窄主轴，右侧留出 15%
set(ax,'Position',pos);

% --- Colorbar (绑到当前轴) + 标签（R2019a 用 ylabel） ---
cb = colorbar(ax, 'eastoutside');
% ylabel(cb, '$E/\left[ \sigma (3V \sqrt{\pi} )^{2/3} \right]$', ...
%        'Interpreter','latex','FontSize',14);

cb.Ticks = [-8e-8 -4e-8 0 4e-8 8e-8];         % 你想要的 4 个位置
% 可选：自定义显示成 μ 量级或科学计数法
cb.TickLabels = {'-8e-8', '-4e-8', '0', '4e-8', '8e-8'};   % 或用 sprintf 生成
%% —— 边框（线条/颜色/粗细）——
cb.LineWidth = 1.5;                   % 边框/轴线 粗细
cb.Color     = 'k';                 % 边框/刻度线/刻度文字 颜色（例如黑色）
% ylabel(cb, '$E/\left[\sigma(3V\sqrt{\pi})^{2/3}\right]$', ...
%        'Interpreter','latex','FontSize',14);
cb.TickDirection = 'in';           % 'in' 或 'out'
cb.TickLength    = 0.03;            % 相对长度（0~1，按需微调）
cb.FontSize      = 12;              % 刻度字号
%% —— 范围（色轴范围/显示范围）——


% B. 同步 colorbar 显示范围（可选，但建议与 caxis 一致）
cb.Limits = [Emin Emax];            % R2019a 可用

drawnow; % 保守起见，强制刷新

set(gcf, 'unit', 'centimeters', 'position', [10 10 20 20]);
end


% --- Contour lines: dashed,

% function Plot_energy_re_2(x,y,z,v)
% 
% figure;
% 
% % Create a grid for x and y
% xq = linspace(min(x), max(x), 100);
% yq = linspace(min(y), max(y), 100);
% [X, Y] = meshgrid(xq, yq);
% 
% % Interpolate z values onto the grid
% Z = griddata(x, y, z, X, Y, 'linear');
% 
% contourLevels = 0:0.02e-6:5e-6;
% contourf(X, Y, Z, contourLevels, 'LineStyle', 'none'); % Filled contours
% 
% p1=surf(X, Y, Z);
% set(p1,'LineStyle','none');
% hold on;
% contour3(X, Y, Z, contourLevels, 'LineColor', 'k', 'LineStyle', '--', 'LineWidth', 1); % Contour lines
% % Set view for 2D map
% view(2);
% 
% %%
% % Set up figure properties
% set(gcf, 'PaperPositionMode', 'auto');
% set(gca, 'FontName', 'Helvetica', 'FontSize', 16, 'LineWidth', 2);
% 
% % Set axis labels
% xlabel('\phi_L', 'Interpreter', 'tex', 'FontSize', 16);
% ylabel('\phi_G', 'Interpreter', 'tex', 'FontSize', 16);
% 
% 
% 
% % title({'$E/[σ(3V \\sqrt{π} )^{2/3}]$';['a= ',num2str(v),' m/s^2']}, 'FontSize', 16, 'Interpreter', 'latex')
% title({'$E/\left[ \sigma (3V \sqrt{\pi} )^{2/3} \right]$'; ['$a= ', num2str(v), ' m/s^2$']}, ...
%     'FontSize', 16, 'Interpreter', 'latex')
% 
% % colormap("turbo");
% colormap("parula");
% % clim([0.4 1.6])
% 
% % Set axis ranges
% xlim([0 1]);
% ylim([0 1]);
% 
% % axis off
% set(gca,'visible','off')
% set(gca,'color','none')
% % grid on;
% % Colorbar properties
% % colorbar('Location', 'southoutside', ...
% %          'Position', [0.7, 0.86, 0.2, 0.02], ...
% %          'FontSize', 12, ...
% %          'Ticks', 0.2:0.2:1.6);
% 
% % Custom labels
% % text(0.24, 1.08, 'E/[σ(3Vπ)^{2/3}]', 'Units', 'normalized', 'FontSize', 16, 'Interpreter', 'tex');
% % text(0.0, 1.05, 'B', 'FontSize', 25, 'FontWeight', 'bold');
% % text(0.04, 0.95, '(i)', 'Units', 'normalized', 'FontSize', 16);
% 
% 
% 
% 
% % Set color range
% % clim([0.4 1.48]);
% 
% % Emin=min(min(Z));
% % Emax=max(max(Z));
% % clim([Emin Emax]);
% 
% axis equal
