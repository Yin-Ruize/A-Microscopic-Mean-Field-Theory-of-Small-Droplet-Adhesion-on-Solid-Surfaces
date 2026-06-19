function result = fit_caps_from_targets_2(targets, init, lb, ub, opts)
% function result = fit_caps_from_targets(targets, init, lb, ub, opts)
% 拟合 a,b,c,h,alpha_deg 以匹配目标：V(体积)、S(表面积)、Ry、Rx
% 残差 = 加权相对误差（目标=0 时用绝对），无死区。
% 自动选择优化器：
%   - 优先 fmincon（带边界，方程<变量 OK）
%   - 否则：若方程≥自由变量，用 lsqnonlin(TRR)
%   - 否则：fminsearch + logistic 有界变换

% ---------- 默认参数/边界 ----------
if nargin < 2 || isempty(init), init = [0.0017, 0.0017, 0.0017, 0.0012, 0]; end   % [a b c h alpha_deg]
if nargin < 3 || isempty(lb),   lb   = [0.0005, 0.0005, 0.0005, 0.0,   0]; end
if nargin < 4 || isempty(ub),   ub   = [0.0030, 0.0030, 0.0030, 0.004, 90]; end
if ~exist('opts','var'), opts = struct(); end
if ~isfield(opts,'N'),       opts.N  = 360; end
if ~isfield(opts,'Nr'),      opts.Nr = 120; end
if ~isfield(opts,'Nt'),      opts.Nt = 360; end
if ~isfield(opts,'verbose'), opts.verbose = true; end
if ~isfield(opts,'weights'), opts.weights = struct(); end
wV  = getw(opts,'wV', 1);  wS  = getw(opts,'wS', 1);
wRy = getw(opts,'wRy',1);  wRx = getw(opts,'wRx',1);

% ---------- 收集启用的目标 ----------
tags = {};  tvals = [];  wlist = [];
if isfield(targets,'cap_volume'), tags{end+1}='V';  tvals(end+1,1)=targets.cap_volume; wlist(end+1,1)=wV;  end
if isfield(targets,'cap_area'),   tags{end+1}='S';  tvals(end+1,1)=targets.cap_area;   wlist(end+1,1)=wS;  end
if isfield(targets,'Ry'),         tags{end+1}='Ry'; tvals(end+1,1)=targets.Ry;         wlist(end+1,1)=wRy; end
if isfield(targets,'Rx'),         tags{end+1}='Rx'; tvals(end+1,1)=targets.Rx;         wlist(end+1,1)=wRx; end
if isempty(tags), error('请至少提供 targets.cap_volume / cap_area / Ry / Rx 中的一项。'); end
wlist = wlist ./ max(norm(wlist), eps);

% ---------- 自由变量个数（考虑可能有固定值 lb==ub 的情况） ----------
var_mask = (ub > lb);                 % 哪些变量是“自由”的
nvars    = sum(var_mask);             % 自由变量数（用于判断 m>=n）
m_eq     = numel(tags);               % 残差维度（方程数）

% ---------- 残差函数（相对误差 + 权重） ----------
    function r = residual_vec(p)
        if any(p<lb) || any(p>ub), r = 1e6*ones(m_eq,1); return; end
        out = compute_and_plot_contact_angles(p(1),p(2),p(3),p(4),p(5), opts.N,opts.Nr,opts.Nt, false);
        if isempty(out), r = 1e6*ones(m_eq,1); return; end
        pred = zeros(m_eq,1);
        for k=1:m_eq
            switch tags{k}
                case 'V',  pred(k) = out.cap_volume;
                case 'S',  pred(k) = out.cap_area;
                case 'Ry', pred(k) = out.Ry;
                case 'Rx', pred(k) = out.Rx;
            end
        end
        r = pred - tvals;
        for k=1:m_eq
            if tvals(k) > 0, r(k) = r(k)/tvals(k); end   % 相对误差
        end
        r = wlist .* r;   % 加权
    end

% ---------- 目标（供 fmincon / fminsearch） ----------
obj_ssq = @(p) sum(residual_vec(p).^2);

% ---------- 选择并运行优化器 ----------
p0 = clamp(init(:)', lb, ub);   % 初值夹入边界

% 优先 fmincon（有边界，m<n 也可）；否则选 lsqnonlin 或 fminsearch+变换
has_fmincon   = (exist('fmincon','file')==2);
has_lsqnonlin = (exist('lsqnonlin','file')==2);

if has_fmincon
    % fmincon: interior-point（默认）即可；不要求 m>=n
    opt = optimoptions('fmincon', ...
        'Display',        tern(opts.verbose,'iter','off'), ...
        'SpecifyObjectiveGradient','off', ...
        'MaxFunctionEvaluations', 2e5, ...
        'MaxIterations',  2e3, ...
        'OptimalityTolerance', 1e-12, ...
        'StepTolerance',      1e-12);
    problem = struct('objective', obj_ssq, 'x0', p0, 'Aineq',[], 'bineq',[], ...
                     'Aeq',[], 'beq',[], 'lb',lb, 'ub',ub, 'nonlcon',[], ...
                     'solver','fmincon', 'options', opt);
    p_best = fmincon(problem);

elseif has_lsqnonlin && (m_eq >= nvars)
    % lsqnonlin(TRR)：仅当方程数 ≥ 自由变量数时使用
    fdstep = [5e-7, 5e-7, 5e-7, 5e-7, 5e-4];
    span   = max(ub - lb, eps);
    typX   = max([abs(p0); 0.1*span; 1e-12*ones(1,5)], [], 1);  % 非零 TypicalX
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

else
    % fminsearch + 有界变量变换（logistic）：u ∈ R → p = lb + (ub-lb).*sigmoid(u)
    u0 = inv_sigmoid((p0 - lb) ./ max(ub - lb, eps));  % 反变换到无界
    obj_u = @(u) obj_ssq(lb + (ub - lb) .* sigmoid(u));
    opt = optimset('Display', tern(opts.verbose,'iter','off'), ...
                   'TolX', 1e-12, 'TolFun', 1e-12, ...
                   'MaxFunEvals', 2e5, 'MaxIter', 2e4);
    u_best = fminsearch(obj_u, u0, opt);
    p_best = lb + (ub - lb) .* sigmoid(u_best);        % 映回有界变量
end

% ---------- 最终高精度评估 ----------
Nf  = max(opts.N,  720);
Nrf = max(opts.Nr, 240);
Ntf = max(opts.Nt, 720);
a=p_best(1); b=p_best(2); c=p_best(3); h=p_best(4); alpha_deg=p_best(5);
out = compute_and_plot_contact_angles(a,b,c,h,alpha_deg, Nf,Nrf,Ntf, false);

% ---------- 打印 ----------
if opts.verbose && ~isempty(out)
    fprintf('拟合完成：a=%.6g, b=%.6g, c=%.6g, h=%.6g, alpha=%.3f°\n', a,b,c,h,alpha_deg);
    for k=1:m_eq
        switch tags{k}
            case 'V',  pv=out.cap_volume;  nm='V';
            case 'S',  pv=out.cap_area;    nm='S';
            case 'Ry', pv=out.Ry;          nm='Ry';
            case 'Rx', pv=out.Rx;          nm='Rx';
        end
        if tvals(k)>0
            fprintf('%-3s : pred=%g, target=%g, rel.err=%+ .3e\n', nm, pv, tvals(k), (pv-tvals(k))/tvals(k));
        else
            fprintf('%-3s : pred=%g, target=%g, abs.err=%+ .3e\n', nm, pv, tvals(k), pv-tvals(k));
        end
    end
end

% ---------- 输出 ----------
result = struct();
result.best_params = struct('a',a,'b',b,'c',c,'h',h,'alpha_deg',alpha_deg);
result.out         = out;
result.residuals   = residual_vec(p_best);
result.enabled_targets = tags;
end

% ===== 工具函数 =====
function v = getw(opts, field, defaultv)
    if isfield(opts,'weights') && isstruct(opts.weights) && isfield(opts.weights, field)
        v = opts.weights.(field);
    else
        v = defaultv;
    end
end
function s = tern(c,a,b), if c, s=a; else, s=b; end; end
function p = clamp(p, lb, ub), p = min(max(p, lb), ub); end
function y = sigmoid(u), y = 1./(1+exp(-u)); end
function u = inv_sigmoid(y), y = min(max(y,1e-12),1-1e-12); u = log(y./(1-y)); end

