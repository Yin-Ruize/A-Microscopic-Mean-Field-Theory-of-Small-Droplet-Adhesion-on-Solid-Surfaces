clear all;
close all;
%% 
% parameters for setup protection
% 
% length  = 14e-9; %m 14nm
% he      = 3e6;
% he_del  = 0.035*he;
% phi_s   = he/3;

% setting of parameters for liquids
density = 773;   %kg/m^3
volume  = 0.5e-9; %m^3 0.5uL
volume1  = 3.3e-9; %m^3 0.5uL

sigma   = 27.5e-3; %N/m 27.5 mN/m
theta0  = 35/180*pi; %35 degrees
theta90 = 1/2*pi;

Ts = 33/180*pi;
Ts_A = 35.5/180*pi;
Ts_R = 30.3/180*pi;

Tp = 37.1/180*pi;
Tp_A = 40.0/180*pi;
Tp_R = 34.7/180*pi;

% calculate the aeras for droplet with voulme V 
radius_0  = ((3*volume)/(pi*(2+cos(theta0))*(1-cos(theta0))^2))^(1/3);
radius_r   = radius_0*sin(theta0);
radius_90  = ((3*volume)/(pi*(2)*(1)^2))^(1/3);

BA = pi*radius_r^2;

surface_area_0=2*pi*(radius_0)^2*(1-cos(theta0));
surface_area_e=2*pi*radius_90^2;
ddE=sigma*(surface_area_0-surface_area_e);


% Laplace pressure
LP=2*sigma/radius_0;

ac1     = 10.19;
ac2     = -10.19;

% calculate friction based on Furmidge
fff1_s = sigma*2*radius_r*abs(cos(Ts_R)-cos(Ts_A));
fff1_p = sigma*2*radius_r*abs(cos(Tp_R)-cos(Tp_A));

fff2_s=sigma^2*sin(Ts)*abs(cos(Ts_R)-cos(Ts_A));
fff2_p=sigma^2*sin(Tp)*abs(cos(Tp_R)-cos(Tp_A));


kk=1;
%% parameters setup
% for i=1:1:5
%     length  = 14e-9; %m 14nm
%     he      = 3e6;
%     he_del  = 0.035*he;
%     phi_s   = he/3*10^(i-2);
% 
%     b = length*he;
%     
% end

% length  = 20e-9;
% phi_s   = he/3;
% b = length*he;


length  = 14e-9; %m 14nm

% length  = 1.6162e-10; % 0.16 nm

he      = 3e6;
he_del  = 0.035*he;
phi_s   = he/3; %1,000,000 one million

b = length*he;

alpha=1-(he_del)/he;
eta=1 - he_del/he + phi_s* density*volume/(he*BA)*9.81;
ae_ratio=alpha/eta

% alpha_s=[0.7,0.8,0.9,1.0,1.1,1.2,1.3];
% 

% alpha=0.965;
% ae_ratio=0.9;
% eta=alpha/ae_ratio;

%%
n=201; %number of points

phi_L   =   zeros(n^2,1);
phi_G   =   zeros(n^2,1);
G_Y_2     =   zeros(n^2,1);
% G_Y     =   zeros(n^2,1);
Theta   =   zeros(n^2,1);

%store results for iterations
store  = zeros(100,1); % store results
store1 = zeros(100,1); % store results phi_L=0
store2 = zeros(100,1); % store results phi_L=1
store3 = zeros(100,1); % store results phi_L=1
store4 = zeros(100,1); % store results phi_L=1
store5 = zeros(100,1);
store6 = zeros(100,1);
store_theta = zeros(100,1); %store theta
xpp= zeros(100,1);

nn=100;

% kknk=25;
% kknk=40;
% kknk=60;
kknk=75;


for i = 1:1:nn
% for i = kknk
    agg=-20+i/2.5;
%     c = length*he*(1 - he_del/he + phi_s* density*volume/(he*BA)*(-20+i/2.5));
    c = length*he*(alpha +(eta-alpha)/9.81*(-20+i/2.5));
    
    for j=1:1:n
        for k=1:1:n

            phi_L((j-1)*n+k)=(j-1)/(n-1);
            phi_G((j-1)*n+k)=(k-1)/(n-1);

            gamma_SG_Y  = fw(b,c,phi_G((j-1)*n+k));
            gamma_SL_Y  = fw(b,c,phi_L((j-1)*n+k));

            delta_gamma_Y = (gamma_SG_Y -  gamma_SL_Y);

            c_Y         = 1.0*delta_gamma_Y/sigma;

            if( c_Y>1)
                c_Y      = 1;
            elseif ( c_Y <-1)
                c_Y      = -1;
            end
            
            G_Y_2((j-1)*n+k)   = -BA*delta_gamma_Y;
%             G_Y_2((j-1)*n+k)   = E2(sigma, surface_area_0, BA, delta_gamma_Y);
            % G_Y((j-1)*n+k)   = E(c_Y);
            Theta((j-1)*n+k) = acos(c_Y)*180/pi;

        end
    end 

    %% 画能量图和角度图
    
    if i==kknk
        Plot_energy_re_2(phi_L,phi_G,G_Y_2,(-20+i/2.5));
        Plot_theta_re(phi_L,phi_G,Theta,(-20+i/2.5));
%     elseif i==75
%         Plot_energy_re_2(phi_L,phi_G,G_Y_2,(-20+i/2.5));
    end
    
    
    %%

    % Create a grid for x and y
    xq = linspace(min(phi_L), max(phi_L), nn);
    yq = linspace(min(phi_G), max(phi_G), nn);
    [X, Y] = meshgrid(xq, yq);

    % Interpolate z values onto the grid
    Z = griddata(phi_L, phi_G, G_Y_2, X, Y, 'linear');
    T = griddata(phi_L, phi_G, Theta, X, Y, 'linear');
    
    % find the minimal values on the Energy and Theta landscape
    zz=min(Z);
    tt=min(T);
    
    % calculate force applied due to the energy barrier
    zzz1   = (max(zz)-min(zz));
    % f1 = zzz1*(sigma*((3*volume*(pi^0.5))^(2/3)));
    f1 = zzz1;
    
    % zzz2   = abs(zz(1)-zz(nn));
    % f2 = zzz2*(sigma*((3*volume*(pi^0.5))^(2/3)));
    
    % calculate force with furmidge()
    f3= sigma*abs(cosd(tt(1))-cosd(tt(nn)))*2*radius_r;
    
    % calculate force due to theta difference
    zT=min(T);
    zt1 = zT(1);  %phi_L = 0;
    zt2 = zT(nn);  %phi_L = 1;

    ztheta  = min(min(T));
    store1(i) = f1; 
    store2(i) = f3; 
    % store3(i) = f3;

    store_theta(i) = min(min(T));
    xpp(i)=(-20+i/2.5);


end

%%
% figure(3)
kkkk   = ['\alpha = ', num2str(alpha)];
kkkkkk = ['\alpha / 2\eta_{+g} = ', num2str(ae_ratio)];

xx = [173 174 189 193 222 260 260 300 299 344 358 670 690 732 733 767 789 794 812 812 839];
yy = [82  88  195 268 289 370 377 395 406 441 513 512 434 439 452 336 299 303 285 273 232];

xp=zeros(size(xx,2),1);
yp=zeros(size(xx,2),1);

for i=1:1:size(xx,2)
    [xp(i),yp(i)]=cal_point(xx(i),yy(i));
end
pc=min(xp);
xp=(xp)*1e-6/(density*volume); % f/m = a [m/s^2]
yp=yp*1e-3*(volume^(1/3)); % f [N]

% yp=yp/yp(20);


figure(5)
scatter(xp,yp/yp(20),100, ...
        'Marker', 'o', ...
        'LineWidth', 2, ...
        'MarkerEdgeColor', 'none', ...
        'MarkerFaceColor', [0.30, 0.70, 0.40])
    %         'MarkerEdgeColor', [0.30, 0.70, 0.40], ...
%         'MarkerFaceColor', 'none')
% scatter(xp,yp,100,'*')
xlabel('a_\perp [m/s^2]', ...
    'FontSize', 20, 'FontName', 'Times New Roman', 'Interpreter', 'tex')
ylabel('\Lambda', ...
    'FontSize', 20, 'FontName', 'Times New Roman', 'Interpreter', 'tex')
title([kkkk, ',   ', kkkkkk], ...
    'FontSize', 20, 'FontName', 'Times New Roman', 'Interpreter', 'tex','FontWeight', 'normal')

% hold on
% plot(xpp(15:85),store1(15:85)*(yp(20)/store1(75)),'LineWidth',2,'Color','r')
% 
% hold on
% plot(xpp(15:85),store2(15:85)*0.77,'LineWidth',2,'Color','b')

hold on
plot(xpp(15:85),store1(15:85)/store1(75),'LineWidth',2,'Color','r')

hold on
plot(xpp(15:85),store2(15:85)*0.77/yp(20),'LineWidth',2,'Color','b')

legend('Exp.','Eq(12)','K-F','FontSize', 16, 'FontName', 'Times New Roman')

xlim([-12 12])
% xticks([-10 -8 -6 -4 -2 0 2 4 6 8 10])
xticks([-10 -5 0 5 10])

yticks([0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.8 2.0 2.2])
ylim([0.57 1.27])

yyy = store1(15:85)/store1(75);
ylim([(min(yyy)+0.12) (min(yyy)+0.82)])

ax = gca;
set(ax, ...
    'LineWidth', 1.5, ...
    'Box', 'on', ...
    'FontSize', 20, ...
    'FontName', 'Times New Roman')
%

axis square
% daspect([20 1 1])
set(gcf, 'unit', 'centimeters', 'position', [5 5 16 13]);


grid on

% 
% xlim([-12 12])
% xticks([-10 -5 0 5 10])

% yticks([6e-6 8e-6 10e-6 12e-6])
% ylim([4.4e-6 13e-6])
% 

%
% xlim([-12 0])
% xlim([0 12])
% % xlim([-12 12])
% xticks([-10 -8 -6 -4 -2 0 2 4 6 8 10])
% 
% yticks([0.6  0.8  1.0  1.2  1.4])
% ylim([0.57 1.27])
% % 
% 
% ax = gca;
% set(ax, 'LineWidth',1.5, 'Box','on')
%         
% set(gcf, 'unit', 'centimeters', 'position', [5 5 15 12]);
% % set(gcf, 'unit', 'centimeters', 'position', [5 5 20 12]);
% % box on
% grid on
% axis square

%% plot for the energy valley path
% figure(6)
% plot(xq,zz,'LineWidth',2,'color',[1 0.35 0.00])
% ax = gca;
% set(ax, 'FontName','Helvetica', 'FontSize',16, ...
%     'XLim',[0 1], 'YLim',[-7.5e-8 1e-8], ...
%     'XTick',0:0.2:1, 'YTick',-8e-8:2e-8:1e-8, ...
%     'TickLength', [0.035 0.035], ...
%     'TickDir','in', 'Layer','top', ...
%     'Visible','on');              % 确保坐标轴可见
% % axis(ax, 'equal');
% set(ax, 'LineWidth',1.5, 'Box','on')
% set(gcf, 'unit', 'centimeters', 'position', [3 3 15 8]);
% grid on
% 
% % mark the maximum
% [zzmax, imax] = max(zz);      % 最大值及其索引
% xmax = xq(imax);
% 
% hold(ax,'on')
% plot(ax, xmax, zzmax, 'x', ...
%     'MarkerSize', 12, ...
%     'LineWidth', 3, ...
%     'Color', [0 0 0]);  % 你想要的颜色
% hold(ax,'off')
% 
% % name and legend
% legend('Energy Elevation')
% title({['$a= ', num2str(agg), ' \mathrm{m/s^2}$']}, ...
%     'FontSize',16,'Interpreter','latex');

%%
%% new figure
kkkk   = ['\alpha = ', num2str(alpha)];
kkkkkk = ['\alpha / 2\eta_{+g} = ', num2str(ae_ratio)];



figure(8)
xxxp=-10;
yyyp=0.83;
scatter(xxxp,yyyp)

xlabel('a_\perp [m/s^2]', ...
    'FontSize', 20, 'FontName', 'Times New Roman', 'Interpreter', 'tex')
ylabel('\Lambda', ...
    'FontSize', 20, 'FontName', 'Times New Roman', 'Interpreter', 'tex')
title([kkkk, ',   ', kkkkkk], ...
    'FontSize', 20, 'FontName', 'Times New Roman', 'Interpreter', 'tex','FontWeight', 'normal')

hold on
plot(xpp(15:85), store1(15:85)/store1(75), 'LineWidth', 2, 'Color', 'r')

% hold on
% plot(xpp(15:85),store2(15:85)*0.77,'LineWidth',2,'Color','b')
% legend('Tadmor Experiment','Energy Elevation','Furmidge Equation')

xlim([-12 12])
% xticks([-10 -8 -6 -4 -2 0 2 4 6 8 10])
xticks([-10 -5 0 5 10])

yticks([0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.8 2.0 2.2])
aaaa=0.7;
ylim([aaaa aaaa+0.7])

yyy = store1(15:85)/store1(75);
% ylim([(min(yyy)+0.05) (min(yyy)+0.75)])

ax = gca;
set(ax, ...
    'LineWidth', 1.5, ...
    'Box', 'on', ...
    'FontSize', 20, ...
    'FontName', 'Times New Roman')
%

% daspect([20 1 1])
set(gcf, 'unit', 'centimeters', 'position', [25 5 16 13]);

grid on
axis square

% lgd = legend([kkkk, '   ', kkkkkk]);
% set(lgd, 'FontSize', 20, 'FontName', 'Times New Roman')

% figure(8)
% xlabel('Acceleration m/s^2','FontSize', 16, 'Interpreter', 'tex')
% ylabel('Force ratio','FontSize', 16, 'Interpreter', 'tex')
% title('Force - Acceleration relation','FontSize', 16, 'Interpreter', 'tex')
% 
% hold on
% plot(xpp(15:85),store1(15:85)/store1(75),'LineWidth',2,'Color','r')
% 
% 
% % hold on
% % plot(xpp(15:85),store2(15:85)*0.77,'LineWidth',2,'Color','b')
% % legend('Tadmor Experiment','Energy Elevation','Furmidge Equation')
% 
% % 
% % xlim([-12 12])
% % xticks([-10 -5 0 5 10])
% 
% % yticks([6e-6 8e-6 10e-6 12e-6])
% % ylim([4.4e-6 13e-6])
% 
% xlim([-12 12])
% % xlim([-12 0])
% % xlim([0 12])
% xticks([-10 -8 -6 -4 -2 0 2 4 6 8 10])
% 
% yticks([0.4 0.6  0.8  1.0  1.2  1.4 1.6 1.8 2.0 2.2])
% ylim([0.57 1.27])
% 
% yyy=store1(15:85)/store1(75);
% ylim([(min(yyy)+0.05) (min(yyy)+0.75)])
% 
% ax = gca;
% set(ax, 'LineWidth',1.5, 'Box','on')
%         
% set(gcf, 'unit', 'centimeters', 'position', [5 5 20 12]);
% % box on
% grid on
% % axis square
% kkkk=['\alpha=',num2str(alpha)];
% kkkkkk=['\alpha / \eta=',num2str(ae_ratio)];
% legend([kkkk,' ',kkkkkk])

%%
% hold on
% plot(xpp(17:83),store3(17:83)*(yp(20)/store3(75)),LineWidth=2,LineStyle="--",Color='g')

kkk1_s=yp(20)/fff1_s; %ks 
kkk1_p=yp(2)/fff1_p;  %kp

kkk2_s=fff2_s/yp(20); %Gs [N/m^2]
kkk2_p=fff2_p/yp(2);  %Gp [N/m^2]

%%
% legend('Tadmor data','Calculated data','Contact angle hysteresis','Tadmor theory')
% legend('Tadmor data','F1','F2')

r_1  = store1(75)/yp(20);    % energy / force = working distance
rr_1 = store1(25)/store1(75);

r_2  = store2(75)/yp(20);    % energy / force = working distance
rr_2 = store2(25)/store2(75);
%% 保存图片
% saveas(gcf,['Force_Acceleration relation','.jpg'])


%% functions

% calculate fw
function  [fww]=fw(bb,cc,x)
    % fw  =  (a)*x^3 -(b)*x^2+ (c)*x; 
    fww  =  -(bb)*x^2+ (cc)*x; 
end

% calcute E
function  [Ee]=E(x)
    Ee   = (2+x)^(0.33333)*(1-x)^(0.66667);
end

% calcute E E2(sigma, surface_area_0, BA, delta_gamma_Y);
function  [Ee]=E2(a,b,c,x) 
    Ee   = a*b-c*x;
end

function [x,y]=cal_point(x_value,y_value)

x_l = 167;
x_r = 817;

y_l = 572;
y_h = 112;

x = -4 + (x_value-x_l)/(x_r-x_l)*8;
y = 14 - (y_value-112)/(y_l-y_h)*6;
end

