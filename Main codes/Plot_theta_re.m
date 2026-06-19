function Plot_theta_re(x,y,z,v)

figure(1)
% Create a grid for x and y
xq = linspace(min(x), max(x), 100);
yq = linspace(min(y), max(y), 100);
[X, Y] = meshgrid(xq, yq);

% Interpolate z values onto the grid
Z = griddata(x, y, z, X, Y, 'linear');

% Plot data using contour
% figure (2);

% contourLevels = [50, 70, 80, 88, 92];
contourLevels = 20:10:170;

p1=surf(X, Y, Z);
set(p1,'LineStyle','none');
hold on;
contour3(X, Y, Z, contourLevels, 'LineColor', 'k', 'LineStyle', '--', 'LineWidth', 1);
% Set view for 2D map
view(2);
%%
% Set up figure properties
set(gcf, 'PaperPositionMode', 'auto');
set(gca, 'FontName', 'Helvetica', 'FontSize', 16, 'LineWidth', 2);

%
title({'$\theta, [^\circ]$';['$a= ',num2str(v),' m/s^2$']}, 'FontSize', 16, 'Interpreter', 'latex')

% Set axis labels
xlabel('\phi_L', 'Interpreter', 'tex', 'FontSize', 16);
ylabel('\phi_G', 'Interpreter', 'tex', 'FontSize', 16);

% axis off
set(gca,'visible','off')
set(gca,'color','none')
% Set axis ranges
xlim([0 1]);
ylim([0 1]);



% Custom colormap (approximating gnuplot's defined palette)
% cmap = [0.0 0.2, 0.5, 0.6; 
%         2.5 0.0, 0.7, 0.7; 
%         4.5 0.0, 0.8, 0.9; 
%         4.98 0.5, 0.9, 0.7; 
%         5.0 1.0, 1.0, 0.5; 
%         5.02 0.9, 0.5, 0.3; 
%         5.2 0.8, 0.5, 0.4];
% colormap(cmap);
colormap("turbo");
clim([35 140])

% Colorbar properties
colorbar('Location', 'southoutside', ...
         'Position', [0.7, 0.86, 0.2, 0.02], ...
         'FontSize', 12, ...
         'Ticks', 40:20:140);
         % 'Ticks', 60:10:110, ...
         % 'TickLabels', {'60', '70', '80', '90','100','110'});

% % 画标记以及Theta1 和 Theta 2 位置
% % Custom labels
% text(0.04, 0.95, '(ii)', 'Units', 'normalized', 'FontSize', 16);
% text(0.005, 0.25, '\theta_1', 'FontSize', 16, 'Interpreter', 'tex');
% text(0.94, 0.25, '\theta_2', 'FontSize', 16, 'Interpreter', 'tex');
% % axis equal
% %
% Set margins manually
% set(gca, 'Position', [0.2, 0.22, 0.7, 0.8-0.17]);

% Set color range
% Tmin=min(min(Z));
% Tmax=max(max(Z));
% clim([Tmin Tmax]);

axis equal
%%
% saveas(gcf,['Theta_PHI_1, g=',num2str(v)],'svg')
% Save to EPS
% print(gcf, 'theta_chi_05', '-depsc');

% close all;
% imwrite(gcf,'Theta_chi_1','jpg');