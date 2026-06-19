clear all
close all

density = 1260;   %kg/m^3
sigma   = 63.4e-3; %N/m 27.5 mN/m
theta0  = 35/180*pi; %35 degrees

t_Glass=30;
t_PMMA=60;
t_PET=65;

volume  = 0.5e-9; %m^3 0.5uL
volume_3 = 3.3e-9;

radius_0  = ((3*volume)/(pi*(2+cos(theta0))*(1-cos(theta0))^2))^(1/3);
radius_r   = radius_0*sin(theta0);

radius_3  = ((3*volume_3)/(pi*(2+cos(theta0))*(1-cos(theta0))^2))^(1/3);
radius_r_3   = radius_3*sin(theta0);

BA = pi*radius_r^2;
BA_3 = pi*radius_r_3^2;

% Laplace pressure
LP_0=2*sigma/radius_0;
LP_3=2*sigma/radius_3;

v=linspace(0.4e-9,volume_3,50);

a_v = 9.81;
a_l = 10;

L = 14e-9;
L = 30e-9;
L = 10e-9;

he      = 3e6;
% he_del  = 0.035*he;

phi_s   = he/3;

he_del  = 0.035*he;
he_del_2  = 0.105*he;

ps=(he_del_2-he_del)/(LP_0-LP_3);
% ps1=[12390.9083172030];
dh=he_del+LP_0*ps;


d = 1.5e-6;
h=sigma*(cosd(32)-cosd(35));
n=10000000;


% determin the parameters

alpha=1-(he_del)/he;
eta=1 - he_del/he + phi_s* density*volume/(he*BA)*9.81;
ae_ratio=alpha/eta


k=1.4;

phi_s=phi_s/20;

theta0  = 30/180*pi;
theta0  = 60/180*pi;
% theta0  = 65/180*pi;

for i=1:1:50
    volume  = v(i);

    r_0  = ((3*volume)/(pi*(2+cos(theta0))*(1-cos(theta0))^2))^(1/3);
    r_c   = r_0*sin(theta0);

    BA = pi*r_c^2;

    % Laplace pressure
    LP_0 = 2*sigma/r_0;
    
    fp_A_0(i) = L * phi_s * (2*sigma/r_0 + density*volume/BA*a_v + density*a_l*(1-0.005*i)*r_c);
    fp_R_0(i) = L * phi_s * (2*sigma/r_0 + density*volume/BA*a_v - density*a_l*(1-0.005*i)*r_c);
    
%     fp_A_0(i) = L * phi_s * ( density*volume/BA*a_v + density*a_l*r_c);
%     fp_R_0(i) = L * phi_s * ( density*volume/BA*a_v - density*a_l*r_c);
% 
%     
%     fp_A_deG(i) = n*pi*sigma*theta0^2/(2*log(r_c/d))*d^2;
%     fp_R_deG(i) = n*(h*d)^2*log(r_c/d)/(theta0^2*2*pi*sigma)+n*h*d^2;
    
end

figure;
plot(v,fp_A_0);
hold on
plot(v,fp_R_0);
hold on
% plot(v,fp_A_deG);
legend('Adv.','Rec.')

% figure;
% plot(v,fp_A_deG);
% hold on
% plot(v,fp_R_deG);
% legend('Adv.','Rec.','Adv. deG','Rec. deG')

%% 实验数据
yy1 = [727 708 667 646 624]; % Glass 25
yy2 = [622 567 527 477 428]; % PMMA 63
yy3 = [561 477 437 367 337]; % PET 50-90 76


% xp=zeros(size(yy,2),1);
xp= [0.5 1 1.5 2 3];
xp=(xp)*1e-9; % V uL
ypp1=zeros(size(yy1,2),1);
ypp2=zeros(size(yy1,2),1);
ypp3=zeros(size(yy1,2),1);


for i=1:1:size(yy1,2)
    ii=-(i-2);
    
    [ypp1(i)]=cal_point(yy1(i))*1e-3;
    [ypp2(i)]=cal_point(yy2(i))*1e-3;
    [ypp3(i)]=cal_point(yy3(i))*1e-3;
    
    volume  = xp(i);
    

    
%     r_0_Glass  = ((3*volume)/(pi*(2+cosd(t_Glass+2*ii))*(1-cosd(t_Glass+2*ii))^2))^(1/3);
%     r_c_Glass   = r_0_Glass*sind(t_Glass+2*ii);
%     
%     r_0_PMMA  = ((3*volume)/(pi*(2+cosd(t_PMMA+2*ii))*(1-cosd(t_PMMA+2*ii))^2))^(1/3);
%     r_c_PMMA   = r_0_PMMA*sind(t_PMMA+2*ii);
%     
%     r_0_PET  = ((3*volume)/(pi*(2+cosd(t_PET+2*ii))*(1-cosd(t_PET+2*ii))^2))^(1/3);
%     r_c_PET   = r_0_PET*sind(t_PET+2*ii);
    
        r_0_Glass  = ((3*volume)/(pi*(2+cosd(t_Glass))*(1-cosd(t_Glass))^2))^(1/3);
    r_c_Glass   = r_0_Glass*sind(t_Glass);
    
    r_0_PMMA  = ((3*volume)/(pi*(2+cosd(t_PMMA))*(1-cosd(t_PMMA))^2))^(1/3);
    r_c_PMMA   = r_0_PMMA*sind(t_PMMA);
    
    r_0_PET  = ((3*volume)/(pi*(2+cosd(t_PET))*(1-cosd(t_PET))^2))^(1/3);
    r_c_PET   = r_0_PET*sind(t_PET);
    
    yp1(i)=ypp1(i)/2/r_c_Glass/2;
    yp2(i)=ypp2(i)/2/r_c_PMMA/2;
    yp3(i)=ypp3(i)/2/r_c_PET/2;
%     BA = pi*r_c^2;
 
%     xp(i)=(xp(i)/0.5e-9)^(1/3);
end
% pc=min(xp);

% xp=xp*9.81;
% xx=xx*9.81;

figure;
scatter(xp,yp1,100, ...
        'Marker', 'o', ...
        'LineWidth', 2, ...
        'MarkerEdgeColor', [0.45, 0.20, 0.65], ...
        'MarkerFaceColor', 'none')
hold on
scatter(xp,yp2,100/1.5, ...
        'Marker', '^', ...
        'LineWidth', 2, ...
        'MarkerEdgeColor', [0.85, 0.45, 0.15], ...
        'MarkerFaceColor', 'none')
hold on
scatter(xp,yp3,100/0.9, ...
        'Marker', 's', ...
        'LineWidth', 2, ...
        'MarkerEdgeColor', [0.30, 0.70, 0.40], ...
        'MarkerFaceColor', 'none')

% hold on
% plot(v,fp_A_0);
% hold on
% plot(v,fp_R_0);
hold on
% plot(v,fp_A_0-fp_R_0);
plot(v,1*(fp_A_0-fp_R_0)/2);

ylim([0 0.03])
xlim([0.3e-9 3.4e-9])
% xticks([10 12 14 16 18])
% yticks([20 40 60 80 100 120])
legend('Glass','PMMA','PET')
set(gcf, 'unit', 'centimeters', 'position', [2 2 15 14.4]);
box on
grid on


function [y]=cal_point(y_value)

y_l = 869;
y_h = 56;

% x = -4 + (x_value-x_l)/(x_r-x_l)*8;
y =  (y_l-y_value)/(y_l-y_h)*0.15;
end