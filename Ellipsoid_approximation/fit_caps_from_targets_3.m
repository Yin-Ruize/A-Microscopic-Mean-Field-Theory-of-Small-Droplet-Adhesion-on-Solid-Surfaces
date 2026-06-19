function result = fit_caps_from_targets(targets, init, lb, ub, opts)
% 拟合 a,b,c,h,alpha_deg 以匹配目标：V(体积)、S(表面积)、Ry、Rx
% 并“软约束”接触角：要求 +x 处为全局最大、-x 处为全局最小（通过 hinge 残差）。
% —— 残差一律采用“相对误差”（目标=0 用绝对），无死区；R2019a 兼容。

% --- 默认初值/边界（按你的规格） ---
if nargin < 2 || isempty(init), init = [0.0017, 0.0017, 0.0017, 0.0012, 0]; end % [a b c h alpha_deg]
if nargin < 3 || isempty(lb),   lb   = [0.0005, 0.0005, 0.0005, 0.0,   0]; end
if nargin < 4 || isempty(ub),   ub   = [0.0030, 0.0030, 0.0030, 0.004, 90]; end

% --- 选项 ---
if ~exist('opts','var'), opts = struct(); end
if ~isfield(opts,'N'),       opts.N  = 360; end     % 截线/角度的采样点数（也决定位置软约束的点数）
if ~isfield(opts,'Nr'),      opts.Nr = 120; end
if ~isfield(opts,'Nt'),      opts.Nt = 360; end
if ~isfield(opts,'verbose'), opts.verbose = true; end
if ~isfield(opts,'weights'), opts.weights = struct(); end
% 目标权重（可把 V/S 权重大些）
wV   = getw(opts,'wV',  1);
wS   = getw(opts,'wS',  1);
wRy  = getw(opts,'wRy', 1);
wRx  = getw(opts,'wRx', 1);
% 位置软约束权重与参数
wPosNeg     = getw(opts,'wPosNeg', 0.5);   % 越大→越严格要求 +x 为最大、-x 为最小
margin_deg  = getf(opts,'margin_deg', 0);  % 安全边际 m（°）；取 0 或 0.1 之类
exclude_eps = getf(opts,'exclude_eps', 1e-3); % 排除“靠近 ±x 接触点”的采样点（以相对距离判断）

% --- 收集启用的数值目标 ---
tags = {};  tvals = [];  wlist = [];
if isfield(targets,'cap_volume'), tags{end+1}='V';  tvals(end+1,1)=targets.cap_volume; wlist(end+1,1)=wV;  end
if isfield(targets,'cap_area'),   tags{end+1}='S';  tvals(end+1,1)=targets.cap_area;   wlist(end+1,1)=wS;  end
if isfield(targets,'Ry'),         tags{end+1}='Ry'; tvals(end+1,1)=targets.Ry;         wlist(end+1,1)=wRy; end
if isfield(targets,'Rx'),         tags{end+1}='Rx'; tvals(end+1,1)=targets.Rx;         wlist(end+1,1)=wRx; end
if isempty(tags), error('请至少提供 targets.cap_volume / cap_area / Ry / Rx 中的一项。'); end
wlist = wlist ./ max(norm(wlist), eps);   % 归一化数值目标权重

% ——— 自由变量个数 & 基础方程数（用于决定 solver）———
var_mask = (ub > lb);  nvars = sum(var_mask);
m_eq_base = numel(tags);  % 基础方程数（V/S/Ry/Rx）

% --- 残差函数（相对误差 + 位置软约束） ---
    function r = residual_vec(p)
        if any(p<lb) || any(p>ub), r = 1e6*ones(m_eq_base + 2*opts.N,1); return; end

        % 主计算：几何评估（得到截线、角度分布、Rx/Ry/V/S 等）
        out = compute_and_plot_contact_angles(p(1),p(2),p(3),p(4),p(5), opts.N,opts.Nr,opts.Nt, false);
        if isempty(out), r = 1e6*ones(m_eq_base + 2*opts.N,1); return; end

        % ---- (A) 数值目标：V/S/Ry/Rx 的相对误差（加权） ----
        r_base = zeros(m_eq_base,1);
        for k=1:m_eq_base
            switch tags{k}
                case 'V',  pred = out.cap_volume;
                case 'S',  pred = out.cap_area;
                case 'Ry', pred = out.Ry;
                case 'Rx', pred = out.Rx;
            end
            tk = tvals(k);
            ek = pred - tk;
            if tk > 0, ek = ek/tk; end
            r_base(k) = wlist(k) * ek;
        end

        % ---- (B) 位置软约束：+x 为最大、-x 为最小（hinge 残差）----
        % +x / -x 接触点（解析得到）：xp = xc + Rx, xm = xc - Rx（均在 y=0, z=0）
        xp = out.xc + out.Rx;  xm = out.xc - out.Rx;
        yp = 0;  ym = 0;  zp = 0;  zm = 0;

        % 计算 +x / -x 处的接触角
        th_pos = local_theta_deg(xp, yp, zp, p(1),p(2),p(3),p(4),p(5));
        th_neg = local_theta_deg(xm, ym, zm, p(1),p(2),p(3),p(4),p(5));

        % 取出采样点（xy 截线）上的角度与坐标
        x = out.x; y = out.y; th_all = out.theta_deg;

        % 排除“太靠近 ±x 点”的若干采样（以相对距离阈值 exclude_eps 判定）
        % 用归一化距离 d = sqrt(((x-xp)/Rx)^2 + ((y-0)/Ry)^2)
        d_pos = sqrt(((x - xp)/max(out.Rx,eps)).^2 + ( (y-0)/max(out.Ry,eps) ).^2);
        d_neg = sqrt(((x - xm)/max(out.Rx,eps)).^2 + ( (y-0)/max(out.Ry,eps) ).^2);
        mask_pos = d_pos > exclude_eps;
        mask_neg = d_neg > exclude_eps;

        % hinge 残差：对所有其他点 i
        m  = margin_deg;
        % +x 为最大：theta_i - theta_pos + m <= 0
        r_pos = max(0, th_all(mask_pos) - th_pos + m);
        % -x 为最小：theta_neg - theta_i + m <= 0
        r_neg = max(0, th_neg - th_all(mask_neg) + m);

        % 统一缩放到“度”的无量纲（/1deg），并乘以权重 wPosNeg
        r_pos = (wPosNeg/1.0) * r_pos(:);
        r_neg = (wPosNeg/1.0) * r_neg(:);

        % 拼接总残差（维度：m_eq_base + |r_pos| + |r_neg|）
        r = [r_base; r_pos; r_neg];

        % 若位置软约束极少（比如被全部排掉），至少保证 m>=n
        if numel(r) < nvars
            r(end+1:nvars,1) = 0;
        end
    end

obj_ssq = @(p) sum(residual_vec(p).^2);

% --- 选择并运行优化器 ---
p0 = clamp(init(:)', lb, ub);
has_lsqnonlin = (exist('lsqnonlin','file')==2);
has_fmincon   = (exist('fmincon','file')==2);

% 粗判当前 m（按默认 opts.N 估计）：m ≈ m_eq_base + 2*(opts.N*0.9)
m_est = m_eq_base + 2*round(0.9*opts.N);
if has_lsqnonlin && (m_est >= nvars)
    % A) lsqnonlin (TRR)
    fdstep = [5e-7, 5e-7, 5e-7, 5e-7, 5e-4];
    span   = max(ub - lb, eps);
    typX   = max([abs(p0); 0.1*span; 1e-12*ones(1,5)], [], 1);
    opt = optimoptions('lsqnonlin', ...
        'Display',               tern(opts.verbose,'iter','off'), ...
        'MaxIterations',         400, ...
        'FunctionTolerance',     1e-12, ...
        'StepTolerance',         1e-12, ...
        'FiniteDifferenceType',  'central', ...
        'FiniteDifferenceStepSize', fdstep, ...
        'ScaleProblem',          'none', ...
        'TypicalX',              typX);
    p_best = lsqnonlin(@residual_vec, p0, lb, ub, opt);

elseif has_fmincon
    % B) fmincon（欠定也可）
    opt = optimoptions('fmincon', ...
        'Display',               tern(opts.verbose,'iter','off'), ...
        'SpecifyObjectiveGradient','off', ...
        'MaxFunctionEvaluations', 2e5, ...
        'MaxIterations',         2e3, ...
        'OptimalityTolerance',   1e-12, ...
        'StepTolerance',         1e-12);
    problem = struct('objective', obj_ssq, 'x0', p0, 'Aineq',[], 'bineq',[], ...
                     'Aeq',[], 'beq',[], 'lb',lb, 'ub',ub, 'nonlcon',[], ...
                     'solver','fmincon', 'options', opt);
    p_best = fmincon(problem);

else
    % C) fminsearch + logistic 有界映射
    u0 = inv_sigmoid((p0 - lb) ./ max(ub - lb, eps));
    obj_u = @(u) obj_ssq(lb + (ub - lb) .* sigmoid(u));
    opt = optimset('Display', tern(opts.verbose,'iter','off'), ...
                   'TolX', 1e-12, 'TolFun', 1e-12, ...
                   'MaxFunEvals', 2e5, 'MaxIter', 2e4);
    u_best = fminsearch(obj_u, u0, opt);
    p_best = lb + (ub - lb) .* sigmoid(u_best);
end

% --- 最终高精度评估（报告） ---
Nf  = max(opts.N,  720);
Nrf = max(opts.Nr, 240);
Ntf = max(opts.Nt, 720);
a=p_best(1); b=p_best(2); c=p_best(3); h=p_best(4); alpha_deg=p_best(5);
out = compute_and_plot_contact_angles(a,b,c,h,alpha_deg, Nf,Nrf,Ntf, false);

% 位置检查（报告用）
xp = out.xc + out.Rx; xm = out.xc - out.Rx;
th_pos = local_theta_deg(xp,0,0,a,b,c,h,alpha_deg);
th_neg = local_theta_deg(xm,0,0,a,b,c,h,alpha_deg);
viol_pos = max(0, max(out.theta_deg) - th_pos);  % +x 是否小于全局最大（>0 表示仍有违约）
viol_neg = max(0, th_neg - min(out.theta_deg));  % -x 是否大于全局最小

% --- 打印 ---
if opts.verbose && ~isempty(out)
    fprintf('拟合完成：a=%.6g, b=%.6g, c=%.6g, h=%.6g, alpha=%.3f°\n', a,b,c,h,alpha_deg);
    for k=1:numel(tags)
        switch tags{k}
            case 'V',  pv=out.cap_volume;  nm='V';  tv=targets.cap_volume;
            case 'S',  pv=out.cap_area;    nm='S';  tv=targets.cap_area;
            case 'Ry', pv=out.Ry;          nm='Ry'; tv=targets.Ry;
            case 'Rx', pv=out.Rx;          nm='Rx'; tv=targets.Rx;
        end
        if tv>0
            fprintf('%-3s : pred=%g, target=%g, rel.err=%+ .3e\n', nm, pv, tv, (pv-tv)/tv);
        else
            fprintf('%-3s : pred=%g, target=%g, abs.err=%+ .3e\n', nm, pv, tv, pv-tv);
        end
    end
    fprintf('位置约束检查：max(θ)-θ(+x)=%.3g°,  θ(-x)-min(θ)=%.3g°  (<=0 理想)\n', viol_pos, viol_neg);
end

% --- 输出 ---
result = struct();
result.best_params = struct('a',a,'b',b,'c',c,'h',h,'alpha_deg',alpha_deg);
result.out         = out;
result.residuals   = residual_vec(p_best);
result.enabled_targets = tags;
result.theta_pos_deg = th_pos;
result.theta_neg_deg = th_neg;
result.pos_violation_deg = viol_pos;
result.neg_violation_deg = viol_neg;
end

% ====== 局部接触角（给定任意 (x,y,z) 点）======
function theta_deg = local_theta_deg(x,y,z,a,b,c,h,alpha_deg)
co = cosd(alpha_deg); si = sind(alpha_deg);
qx =  co*x - si*(z + h);
qy =  y;
qz =  si*x + co*(z + h);
nx = 2*((qx/a^2)*co + (qz/c^2)*si);
ny = 2*( qy/b^2 );
nz = 2*( -(qx/a^2)*si + (qz/c^2)*co);
nn = sqrt(nx.^2 + ny.^2 + nz.^2);
cospsi = max(min(nz./nn,1),-1);
theta_deg = acosd(abs(cospsi));
end

% ===== 工具函数 =====
function v = getw(opts, field, defaultv)
    if isfield(opts,'weights') && isstruct(opts.weights) && isfield(opts.weights, field)
        v = opts.weights.(field);
    else
        v = defaultv;
    end
end
function v = getf(opts, field, defaultv)
    if isfield(opts,field), v = opts.(field); else, v = defaultv; end
end
function s = tern(c,a,b), if c, s=a; else, s=b; end; end
function p = clamp(p, lb, ub), p = min(max(p, lb), ub); end
function y = sigmoid(u), y = 1./(1+exp(-u)); end
function u = inv_sigmoid(y), y = min(max(y,1e-12),1-1e-12); u = log(y./(1-y)); end

% function result = fit_caps_from_targets_3(targets, init, lb, ub, opts)
% % 拟合 a,b,c,h,alpha_deg 以匹配目标：V(体积)、S(表面积)、Ry、Rx
% % 并加入软约束：a≈b（各向同性），残差 r_iso = 2*(a-b)/(a+b)。
% % 残差一律采用“相对误差”（目标=0 用绝对），无死区；R2019a 兼容。
% 
% % --- 默认初值/边界（按你的规格） ---
% if nargin < 2 || isempty(init), init = [0.0017, 0.0017, 0.0017, 0.0012, 0]; end % [a b c h alpha_deg]
% if nargin < 3 || isempty(lb),   lb   = [0.0005, 0.0005, 0.0005, 0.0,   0]; end
% if nargin < 4 || isempty(ub),   ub   = [0.0030, 0.0030, 0.0030, 0.004, 90]; end
% 
% % --- 选项 ---
% if ~exist('opts','var'), opts = struct(); end
% if ~isfield(opts,'N'),       opts.N  = 360; end
% if ~isfield(opts,'Nr'),      opts.Nr = 120; end
% if ~isfield(opts,'Nt'),      opts.Nt = 360; end
% if ~isfield(opts,'verbose'), opts.verbose = true; end
% if ~isfield(opts,'weights'), opts.weights = struct(); end
% % 权重（可按需调整，wIso 越小 -> “a≈b”约束越宽松）
% wV   = getw(opts,'wV',  1);
% wS   = getw(opts,'wS',  1);
% wRy  = getw(opts,'wRy', 1);
% wRx  = getw(opts,'wRx', 1);
% wIso = getw(opts,'wIso',0.3);   % 软约束 a≈b 的权重（默认较小=较宽松）
% 
% % 是否启用 a≈b 软约束（默认启用）
% useIso = true;
% if isfield(opts,'useIso'), useIso = logical(opts.useIso); end
% 
% % --- 收集启用的目标 ---
% tags = {};  tvals = [];  wlist = [];
% if isfield(targets,'cap_volume'), tags{end+1}='V';  tvals(end+1,1)=targets.cap_volume; wlist(end+1,1)=wV;  end
% if isfield(targets,'cap_area'),   tags{end+1}='S';  tvals(end+1,1)=targets.cap_area;   wlist(end+1,1)=wS;  end
% if isfield(targets,'Ry'),         tags{end+1}='Ry'; tvals(end+1,1)=targets.Ry;         wlist(end+1,1)=wRy; end
% if isfield(targets,'Rx'),         tags{end+1}='Rx'; tvals(end+1,1)=targets.Rx;         wlist(end+1,1)=wRx; end
% if isempty(tags), error('请至少提供 targets.cap_volume / cap_area / Ry / Rx 中的一项。'); end
% 
% % 追加“各向同性”残差（无目标值，目标为 0）
% if useIso
%     tags{end+1} = 'ISO'; 
%     tvals(end+1,1) = 0; 
%     wlist(end+1,1) = wIso;
% end
% 
% % 归一化权重，增强数值稳定
% wlist = wlist ./ max(norm(wlist), eps);
% 
% % --- 自由变量统计（考虑固定变量 lb==ub） ---
% var_mask = (ub > lb);
% nvars    = sum(var_mask);
% m_eq     = numel(tags);
% 
% % --- 残差函数（相对误差 + 权重；ISO=2*(a-b)/(a+b)） ---
%     function r = residual_vec(p)
%         if any(p<lb) || any(p>ub), r = 1e6*ones(m_eq,1); return; end
%         % 需要几何预测吗？
%         need_geom = any(strcmp(tags,'V') | strcmp(tags,'S') | strcmp(tags,'Ry') | strcmp(tags,'Rx'));
%         if need_geom
%             out = compute_and_plot_contact_angles(p(1),p(2),p(3),p(4),p(5), opts.N,opts.Nr,opts.Nt, false);
%             if isempty(out), r = 1e6*ones(m_eq,1); return; end
%         else
%             out = [];
%         end
% 
%         r = zeros(m_eq,1);
%         for k=1:m_eq
%             switch tags{k}
%                 case 'V',     pred = out.cap_volume;
%                 case 'S',     pred = out.cap_area;
%                 case 'Ry',    pred = out.Ry;
%                 case 'Rx',    pred = out.Rx;
%                 case 'ISO',   % a≈b 软约束（无量纲各向异性比例）
%                     a = p(1); b = p(2);
%                     pred = 2*(a-b) / max(a+b, eps);
%             end
%             tk = tvals(k);
%             if strcmp(tags{k},'ISO')
%                 r(k) = pred;     % 目标 0 → 直接用绝对误差
%             else
%                 r(k) = (tk>0) * ((pred - tk)/tk) + (tk<=0) * (pred - tk);
%             end
%         end
%         r = wlist .* r;
%     end
% 
% obj_ssq = @(p) sum(residual_vec(p).^2);  % 供一般优化器使用的“平方和目标”
% 
% % --- 自动选择优化器 ---
% p0 = clamp(init(:)', lb, ub);
% has_lsqnonlin = (exist('lsqnonlin','file')==2);
% has_fmincon   = (exist('fmincon','file')==2);
% 
% if has_lsqnonlin && (m_eq >= nvars)
%     % A) lsqnonlin (TRR) — 方程数 ≥ 自由变量数时首选（带边界）
%     fdstep = [5e-7, 5e-7, 5e-7, 5e-7, 5e-4];      % a,b,c,h(m) & alpha(deg)
%     span   = max(ub - lb, eps);
%     typX   = max([abs(p0); 0.1*span; 1e-12*ones(1,5)], [], 1);  % 非零 TypicalX
%     opt = optimoptions('lsqnonlin', ...
%         'Display',               tern(opts.verbose,'iter','off'), ...
%         'MaxIterations',         400, ...
%         'FunctionTolerance',     1e-12, ...
%         'StepTolerance',         1e-12, ...
%         'FiniteDifferenceType',  'central', ...
%         'FiniteDifferenceStepSize', fdstep, ...
%         'ScaleProblem',          'none', ...
%         'TypicalX',              typX);
%     p_best = lsqnonlin(@residual_vec, p0, lb, ub, opt);
% 
% elseif has_fmincon
%     % B) fmincon — 欠定 (m<n) 时也可用，仍然满足边界
%     opt = optimoptions('fmincon', ...
%         'Display',               tern(opts.verbose,'iter','off'), ...
%         'SpecifyObjectiveGradient','off', ...
%         'MaxFunctionEvaluations', 2e5, ...
%         'MaxIterations',         2e3, ...
%         'OptimalityTolerance',   1e-12, ...
%         'StepTolerance',         1e-12);
%     problem = struct('objective', obj_ssq, 'x0', p0, 'Aineq',[], 'bineq',[], ...
%                      'Aeq',[], 'beq',[], 'lb',lb, 'ub',ub, 'nonlcon',[], ...
%                      'solver','fmincon', 'options', opt);
%     p_best = fmincon(problem);
% 
% else
%     % C) fminsearch + logistic 映射（把无界 u → 有界 p）
%     u0 = inv_sigmoid((p0 - lb) ./ max(ub - lb, eps));
%     obj_u = @(u) obj_ssq(lb + (ub - lb) .* sigmoid(u));
%     opt = optimset('Display', tern(opts.verbose,'iter','off'), ...
%                    'TolX', 1e-12, 'TolFun', 1e-12, ...
%                    'MaxFunEvals', 2e5, 'MaxIter', 2e4);
%     u_best = fminsearch(obj_u, u0, opt);
%     p_best = lb + (ub - lb) .* sigmoid(u_best);
% end
% 
% % --- 最终高精度评估（用于报告） ---
% Nf  = max(opts.N,  720);
% Nrf = max(opts.Nr, 240);
% Ntf = max(opts.Nt, 720);
% a=p_best(1); b=p_best(2); c=p_best(3); h=p_best(4); alpha_deg=p_best(5);
% out = compute_and_plot_contact_angles(a,b,c,h,alpha_deg, Nf,Nrf,Ntf, false);
% 
% % --- 打印 ---
% if opts.verbose && ~isempty(out)
%     fprintf('拟合完成：a=%.6g, b=%.6g, c=%.6g, h=%.6g, alpha=%.3f°\n', a,b,c,h,alpha_deg);
%     for k=1:numel(tags)
%         switch tags{k}
%             case 'V',   pv=out.cap_volume;  nm='V';
%             case 'S',   pv=out.cap_area;    nm='S';
%             case 'Ry',  pv=out.Ry;          nm='Ry';
%             case 'Rx',  pv=out.Rx;          nm='Rx';
%             case 'ISO', pv=2*(a-b)/max(a+b,eps); nm='ISO';
%         end
%         tv = tvals(k);
%         if strcmp(nm,'ISO')
%             fprintf('ISO  : 2(a-b)/(a+b) = %+ .3e  (越接近0越好)\n', pv);
%         else
%             if tv>0
%                 fprintf('%-3s : pred=%g, target=%g, rel.err=%+ .3e\n', nm, pv, tv, (pv-tv)/tv);
%             else
%                 fprintf('%-3s : pred=%g, target=%g, abs.err=%+ .3e\n', nm, pv, tv, pv-tv);
%             end
%         end
%     end
% end
% 
% % --- 输出 ---
% result = struct();
% result.best_params = struct('a',a,'b',b,'c',c,'h',h,'alpha_deg',alpha_deg);
% result.out         = out;
% result.residuals   = residual_vec(p_best);
% result.enabled_targets = tags;
% end
% 
% % ===== 工具函数 =====
% function v = getw(opts, field, defaultv)
%     if isfield(opts,'weights') && isstruct(opts.weights) && isfield(opts.weights, field)
%         v = opts.weights.(field);
%     else
%         v = defaultv;
%     end
% end
% function s = tern(c,a,b), if c, s=a; else, s=b; end; end
% function p = clamp(p, lb, ub), p = min(max(p, lb), ub); end
% function y = sigmoid(u), y = 1./(1+exp(-u)); end
% function u = inv_sigmoid(y), y = min(max(y,1e-12),1-1e-12); u = log(y./(1-y)); end

