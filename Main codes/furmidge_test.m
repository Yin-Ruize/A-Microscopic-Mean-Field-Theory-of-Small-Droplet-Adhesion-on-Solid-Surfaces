clear all
close all
% order: n-Hexane, n-Heptane, ..., n-Hexadecane  (C6 → C16)

%% 
% △ 空心三角
x_tri_open = [0.263 0.179 0.620 0.653 0.840 0.809 0.871 0.620 0.653 0.812 0.498 0.652 0.841 0.871 0.498 0.652 0.201 0.105];
y_tri_open = [0.777 0.553 -0.105 -0.104 -0.107 -0.110 -0.108 -0.174 -0.175 -0.175 -0.247 -0.246 -0.249 -0.250 -0.324 -0.319 -0.382 -0.390];

% ▲ 实心三角
x_tri_filled = [0.620 0.484 0.363 0.263 0.247 0.095 -0.031 -0.047 -0.020 0.757 0.498];
y_tri_filled = [0.988 0.874 0.783 0.606 0.467 0.461 0.317 0.225 0.166 -0.127 -0.181];

% ○ 空心圆
x_circ_open = [0.685 0.724 0.686 0.726 0.839 0.871 0.685 0.724 0.809 0.684 0.725 0.839 0.871];
y_circ_open = [-0.106 -0.106 -0.176 -0.176 -0.181 -0.181 -0.249 -0.249 -0.253 -0.320 -0.321 -0.324 -0.325];

% ● 实心圆
x_circ_filled = [0.993 0.992 0.747 0.993 0.314 0.620 0.488 0.992 0.362 0.992 0.498 0.992...
                 -0.047 0.094 0.895 0.895 0.757 0.894 0.992 0.759 0.894 0.303 0.502 0.703...
                 0.904];
y_circ_filled = [0.963 0.755 0.542 0.544 0.348 0.310 0.303 0.327 0.092 0.118 -0.104 -0.091...
                 -0.135 -0.148 -0.125 -0.195 -0.270 -0.267 -0.300 -0.343 -0.339 -0.390 -0.391 -0.391...
                 -0.390];

for i=1:1:length(x_tri_open)
    x_t_o(i)=acos(x_tri_open(i))/pi*180;
    y_t_o(i)=acos(y_tri_open(i))/pi*180;
end

for i=1:1:length(x_tri_filled)
    x_t_f(i)=acos(x_tri_filled(i))/pi*180;
    y_t_f(i)=acos(y_tri_filled(i))/pi*180;
end

for i=1:1:length(x_circ_open)
    x_c_o(i)=acos(x_circ_open(i))/pi*180;
    y_c_o(i)=acos(y_circ_open(i))/pi*180;
end

for i=1:1:length(x_circ_filled)
    x_c_f(i)=acos(x_circ_filled(i))/pi*180;
    y_c_f(i)=acos(y_circ_filled(i))/pi*180;
end

%% lam
density = [0.6606, 0.6795, 0.7030, 0.71763, 0.73005, 0.74024, 0.74869, 0.75622, 0.76275, 0.76830, 0.77344 ];
% _g_per_mL

sigma = [18.15, 20.03, 21.38, 22.62, 23.88, 24.44, 25.13, 25.77, 26.34, 26.86, 27.62];
sigma=sigma/1e3;
% _lv_mN_per_m

t_a = [35.5, 40.0, 52.9, 58.4, 61.9, 65.4, 67.2, 69.6, 71.7, 73.1, 73.9, 75.3, 76.7 ];

t_r = [30.3, 34.7, 40.7, 45.7, 51.5, 60.1, 61.9, 64.3, 65.7, 65.8, 68.0, 68.6, 71.0 ];

t_aa = [51.7, 58.6, 60.3, 64.0, 67.2, 68.4, 70.2, 71.2 72.4, 73.6, 74.9];
t_rr = [40.2, 45.2, 51.6, 59.0, 60.0, 63.0, 63.6, 64.0 66.6, 67.4, 69.7];

t_aa = [15.1, 20.2, 25.4, 30.6, 36.1, 41.6, 47.4, 51.7, 58.6, 60.3, 64.0, 67.2, 68.4, 70.2, 71.2 72.4, 73.6, 74.9];
t_rr = [14.9, 19.7, 24.4, 28.8, 33.2, 37.2, 40.0, 40.2, 45.2, 51.6, 59.0, 60.0, 63.0, 63.6, 64.0 66.6, 67.4, 69.7];

t_aa = [15.0931052833896,20.2825170808677,25.6574653751108,31.3221659574941,37.4291904204045,44.2141825899707,52.3600304867757,53.6966115793881,60.4441883651215,62.8751699504763,65.7783467330364,68.7260190442010,69.9557860883845,72.3827222780825,73.5198205415254,73.8370321233677,74.9251649902422,76.3620379721947,76.8122652206434,81.8582679762612,84.7951131689537];
t_rr = [14.8568710684723,19.6370483104616,24.2300228142174,28.5600707887009,32.5431843059309,36.0840529993834,38.8706816058171,41.9249029850345,45.9733802145097,51.7157877782568,59.5989027785393,60.2404909107783,63.4571053395776,64.1756365929612,64.5132077384828,67.0614463494412,67.7818543494266,69.9010079880419,71.5543687817994,76.4939866228576,80.7057774617844];


t01 = [33, 37.1, 47.1, 52.3, 56.9, 62.8, 64.6, 67.0, 68.7, 69.5, 71.0, 72.0, 73.9 ];

t0 =  [15, 20, 25, 30, 35, 40, 45, 47.1, 52.3, 56.9, 62.8, 64.6, 67.0, 68.7, 69.5, 71.0, 72.0, 73.9 ];
t0 =  [15, 20, 25, 30, 35, 40, 45, 47.1, 52.3, 56.9, 62.8, 64.6, 67.0, 68.7, 69.5, 71.0, 72.0, 73.9, 75, 80, 85];

volume  = 0.5e-9; %m^3 0.5uL
k=0.77;

%% 线性拟合： y = m*x + b
% 前进角 vs 杨氏角
pA = polyfit(t0, t_aa, 2);           % [mA, bA]
yAhat = polyval(pA, t0);
SSE_A = sum((t_aa - yAhat).^2);
SST_A = sum((t_aa - mean(t_aa)).^2);
R2_A  = 1 - SSE_A/SST_A;

% 后退角 vs 杨氏角
pR = polyfit(t0, t_rr, 2);           % [mR, bR]
yRhat = polyval(pR, t0);
SSE_R = sum((t_rr - yRhat).^2);
SST_R = sum((t_rr - mean(t_rr)).^2);
R2_R  = 1 - SSE_R/SST_R;

%%
k=0.77;

for i=1:1:11

    radius_0  = ((3*volume)/(pi*(2+cosd(t0(i)))*(1-cosd(t0(i)))^2))^(1/3);
    radius_r   = radius_0*sind(t0(i));
    radius_90  = ((3*volume)/(pi*(2)))^(1/3);

    BA_0 = pi*radius_r^2;
    BA_90=pi*radius_90^2;

    surface_area_0=2*pi*(radius_0)^2*(1-cosd(t0(i)));
    surface_area_e=2*pi*radius_90^2;
    
    f1(i)=k*sigma(i)*2*radius_r*(cosd(yRhat(i))-cosd(yAhat(i)));

    de(i)=sigma(i)*3*volume*(1/radius_90-1/radius_0);
    
    L(i)=de(i)/f1(i);

    L2(i)=f1(i)*log(radius_r/(radius_r-radius_90))/(pi*sigma(i)*t0(i)^2/180^2); %from de Genne
    
    alpha(i)=atan(f1(i)/(density(i)*volume*1000)/9.81)/pi*180;
    % L3(i)=
    % S0(i)=surface_area_0;
    % SE(i)=surface_area_e; 
    % 
    % SS1(i)=(sigma*(S0(i)-SE(i)))/(2*pi*radius_r);
end

%%

% figure(3)
% plot(t0,f1)
% % hold on
% 
% figure(4)
% scatter(t0,L)
% hold on
% plot(t0,L,'r')
% hold on
% 
% 
% % figure(5)
% scatter(t0,L2)
% hold on
% plot(t0,L2,'b')


% figure(2)
% scatter(t0,t_a)
% hold on
% scatter(t0,t_r)

%%
xlin = linspace(min(t0)-1, max(t0)+1, 200);
figure; hold on; box on; grid on;
scatter(t01, t_a, 60, 'filled');      % Advancing 数据点
scatter(t01, t_r, 60, 's', 'filled'); % Receding 数据点

scatter(t0,t_aa);
scatter(t0,t_rr);

% scatter(x_t_o,y_t_o,100,'Marker','^', 'MarkerFaceColor','none', 'MarkerEdgeColor','g', 'LineWidth',1.2);
% scatter(x_t_f,y_t_f,100,'Marker','^', 'MarkerFaceColor','g', 'MarkerEdgeColor','g', 'LineWidth',1.2);
% scatter(x_c_o,y_c_o,100,'Marker','o', 'MarkerFaceColor','none', 'MarkerEdgeColor','b', 'LineWidth',1.2);
% scatter(x_c_f,y_c_f,100,'Marker','o', 'MarkerFaceColor','b', 'MarkerEdgeColor','b', 'LineWidth',1.2);

plot(xlin, polyval(pA, xlin), 'LineWidth', 1.5); % Advancing 拟合线
plot(xlin, polyval(pR, xlin), 'LineWidth', 1.5); % Receding 拟合线

xlabel('\theta_0  Young equilibrium contact angle (deg)');
ylabel('\theta  contact angle (deg)');
legend({'Advancing data','Receding data','Advancing fit','Receding fit'}, ...
       'Location','southeast');
% axis([40 90 40 90]); 
axis square;
xlim([25 80])
% 
% figure;
% scatter(t0,t_aa)
% hold on
% scatter(t0,t_rr)
