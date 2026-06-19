a = 2;         % x 方向半轴
b = 3;         % y 方向半轴
c = 3;         % z 方向半轴
h = 2;         % 球心到平面 z=0 的竖直距离（球心在 (0,0,-h)）
alpha_deg=30;  % 围绕 y 轴旋转角度（度）

compute_and_plot_contact_angles(a,b,c,h,60,720, 360, 360, true);
plot_xz_section(a,b,c,h,60,720,true);