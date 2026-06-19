% function result = fit_caps_from_targets(targets, init, lb, ub, opts)
% % 拟合 a,b,c,h,alpha_deg，使以下任意目标（存在者）尽量满足：
% % targets.cap_volume (V), targets.cap_area (S), targets.Ry, targets.theta_max_deg (Tmax), targets.theta_min_deg (Tmin)
% 
% % --- 输入校验（也可避免“未使用”提示） ---
% if nargin < 1 || ~isstruct(targets) || isempty(fieldnames(targets))
%     error(['fit_caps_from_targets: first arg "targets" must be a struct with at least one of ', ...
%            'cap_volume, cap_area, Ry, theta_max_deg, theta_min_deg.']);
% end
% 
% % --- 默认初值/边界（按你的要求） ---
% if nargin < 2 || isempty(init), init = [0.0017, 0.0017, 0.0017, 0.0012, 0]; end
% if nargin < 3 || isempty(lb),   lb   = [0.0005, 0.0005, 0.0005, 0.0,   0]; end
% if nargin < 4 || isempty(ub),   ub   = [0.0030, 0.0030, 0.0030, 0.004, 90]; end
% 
% % --- 选项（数值精度/权重/容许/自适应） ---
% if ~exist('opts','var'), opts = struct(); end
% if ~isfield(opts,'N'),           opts.N = 360; end
% if ~isfield(opts,'Nr'),          opts.Nr = 120; end
% if ~isfield(opts,'Nt'),          opts.Nt = 360; end
% if ~isfield(opts,'verbose'),     opts.verbose = true; end
% if ~isfield(opts,'weights'),     opts.weights = struct(); end
% 
% % 容许误差（默认相对1%、绝对0、启用死区）
% if ~isfield(opts,'tol'),             opts.tol = struct(); end
% if ~isfield(opts.tol,'rel'),         opts.tol.rel = struct(); end
% if ~isfield(opts.tol,'abs'),         opts.tol.abs = struct(); end
% if ~isfield(opts.tol,'deadzone'),    opts.tol.deadzone = true; end
% opts.tol.rel = fillTolRel(opts.tol.rel, 0.01);
% opts.tol.abs = fillTolAbs(opts.tol.abs, 0.0);
% 
% % 自适应几何精度（默认关闭）
% if ~isfield(opts,'adaptive'),        opts.adaptive = false; end
% if ~isfield(opts,'geom_tol'),        opts.geom_tol = 5e-4; end
% if ~isfield(opts,'refine_factor'),   opts.refine_factor = 1.5; end
% if ~isfield(opts,'refine_max'),      opts.refine_max = 1; end
% 
% % ------------------- 直接在主函数里构建 fields/tvals/wlist -------------------
% fields = {}; tvals = []; wlist = [];
% 
% if isfield(targets,'cap_volume')
%     fields{end+1} = 'V';
%     tvals(end+1,1) = targets.cap_volume;
%     wlist(end+1,1) = getw(opts,'wV',1);
% end
% if isfield(targets,'cap_area')
%     fields{end+1} = 'S';
%     tvals(end+1,1) = targets.cap_area;
%     wlist(end+1,1) = getw(opts,'wS',1);
% end
% if isfield(targets,'Ry')
%     fields{end+1} = 'Ry';
%     tvals(end+1,1) = targets.Ry;
%     wlist(end+1,1) = getw(opts,'wRy',1);
% end
% if isfield(targets,'theta_max_deg')
%     fields{end+1} = 'Tmax';
%     tvals(end+1,1) = targets.theta_max_deg;
%     wlist(end+1,1) = getw(opts,'wTmax',1);
% end
% if isfield(targets,'theta_min_deg')
%     fields{end+1} = 'Tmin';
%     tvals(end+1,1) = targets.theta_min_deg;
%     wlist(end+1,1) = getw(opts,'wTmin',1);
% end
% 
% if isempty(fields)
%     error('No enabled targets found in "targets".');
% end
% 
% % 权重归一化；如果传入向量权重且维度匹配，则覆盖
% wlist = wlist(:); wlist = wlist ./ max(norm(wlist), eps);
% if ~isstruct(opts.weights)
%     wv = opts.weights(:);
%     if numel(wv)==numel(wlist), wlist = wv ./ max(norm(wv), eps); end
% end
% 
% % ------------------- 残差函数（闭包，直接使用上面变量） -------------------
% residual_vec = @(p) local_residual(p, lb, ub, opts, fields, tvals, wlist);
% 
% % ------------------- 优化器配置（R2019a 兼容） -------------------
% use_lsq = (exist('lsqnonlin','file')==2);
% p0 = clamp(init(:)', lb, ub);
% 
% if use_lsq
%     fdstep = [5e-7, 5e-7, 5e-7, 5e-7, 5e-4];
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
%     p_best = lsqnonlin(residual_vec, p0, lb, ub, opt);
% else
%     obj = @(p) sum(residual_vec(clamp(p,lb,ub)).^2);
%     opt = optimset('Display', tern(opts.verbose,'iter','off'), ...
%                    'TolX', 1e-12, 'TolFun', 1e-12, ...
%                    'MaxFunEvals', 1e5, 'MaxIter', 1e4);
%     p_best = fminsearch(obj, p0, opt);
%     p_best = clamp(p_best, lb, ub);
% end
% 
% % ------------------- 最终高精度评估与结果打包 -------------------
% N_final  = max(opts.N,  720);
% Nr_final = max(opts.Nr, 240);
% Nt_final = max(opts.Nt, 720);
% a=p_best(1); b=p_best(2); c=p_best(3); h=p_best(4); alpha_deg=p_best(5);
% out = compute_and_plot_contact_angles(a,b,c,h,alpha_deg, N_final, Nr_final, Nt_final, false);
% 
% if opts.verbose && ~isempty(out)
%     pr=@(name,pv,tv,relTol,absTol)fprintf('%-6s: pred=%g, target=%g, |err|/band=%.3g  (band=%.3g)\n', ...
%         name,pv,tv, abs(pv-tv)/max(absTol+relTol*abs(tv),1e-20), max(absTol+relTol*abs(tv),1e-20));
%     fprintf('拟合完成：a=%.6g, b=%.6g, c=%.6g, h=%.6g, alpha=%.3f°\n', a,b,c,h,alpha_deg);
%     for k=1:numel(fields)
%         tag = fields{k};
%         switch tag
%             case 'V',    pv=out.cap_volume;    nm='V';
%             case 'S',    pv=out.cap_area;      nm='S';
%             case 'Ry',   pv=out.Ry;            nm='Ry';
%             case 'Tmax', pv=out.theta_max_deg; nm='Tmax';
%             case 'Tmin', pv=out.theta_min_deg; nm='Tmin';
%         end
%         pr(nm, pv, tvals(k), getRelTol(opts.tol.rel,tag), getAbsTol(opts.tol.abs,tag));
%     end
%     fprintf('phi_max = %.3f° , phi_min = %.3f°\n', out.phi_deg(out.idx_max), out.phi_deg(out.idx_min));
% end
% 
% result = struct();
% result.best_params   = struct('a',a,'b',b,'c',c,'h',h,'alpha_deg',alpha_deg);
% result.out           = out;
% result.residuals     = residual_vec(p_best);
% result.phi_max_deg   = out.phi_deg(out.idx_max);
% result.phi_min_deg   = out.phi_deg(out.idx_min);
% result.enabled_targets = fields;
% end
% 
% % =================== 本文件的局部/子函数 ===================
% 
% function r = local_residual(p, lb, ub, opts, fields, tvals, wlist)
% % 残差：逐项容许带归一化 + 死区（可选）+ 权重
% if any(p < lb) || any(p > ub)
%     r = 1e6*ones(numel(fields),1); return;
% end
% [ok, predMap] = evaluate_geometry(p, opts, fields);
% if ~ok
%     r = 1e6*ones(numel(fields),1); return;
% end
% rr = zeros(numel(fields),1);
% for k=1:numel(fields)
%     tag = fields{k};
%     pk  = predMap.(tag);
%     tk  = tvals(k);
%     relTol = getRelTol(opts.tol.rel, tag);
%     absTol = getAbsTol(opts.tol.abs, tag);
%     denom  = max(absTol + relTol*abs(tk), 1e-20);
%     z      = (pk - tk) / denom;
%     if opts.tol.deadzone
%         rr(k) = sign(z) * max(abs(z)-1, 0);
%     else
%         rr(k) = z;
%     end
% end
% r = wlist .* rr;
% end
% 
% function [ok, predMap] = evaluate_geometry(p, opts, fields_used)
% % 评估几何量；若启用 adaptive，则按 geom_tol 细化一次网格以稳住离散误差
% ok = true; predMap = struct();
% Na = opts.N; Nra = opts.Nr; Nta = opts.Nt;
% lastVals = [];
% for refi = 0:opts.refine_max
%     outa = compute_and_plot_contact_angles(p(1),p(2),p(3),p(4),p(5), Na, Nra, Nta, false);
%     if isempty(outa), ok=false; return; end
%     currVals = collect_fields(outa, fields_used);
%     if isempty(lastVals)
%         lastVals = currVals;
%     else
%         relchg = abs(currVals - lastVals) ./ max(abs(lastVals), 1e-12);
%         if all(relchg <= opts.geom_tol) || ~opts.adaptive, break; end
%         lastVals = currVals;
%     end
%     Na  = ceil(Na  * opts.refine_factor);
%     Nra = ceil(Nra * opts.refine_factor);
%     Nta = ceil(Nta * opts.refine_factor);
% end
% predMap = make_struct(fields_used, lastVals);
% end
% 
% function v = collect_fields(outx, flist)
% v = zeros(numel(flist),1);
% for i=1:numel(flist)
%     switch flist{i}
%         case 'V',    v(i)=outx.cap_volume;
%         case 'S',    v(i)=outx.cap_area;
%         case 'Ry',   v(i)=outx.Ry;
%         case 'Tmax', v(i)=outx.theta_max_deg;
%         case 'Tmin', v(i)=outx.theta_min_deg;
%     end
% end
% end
% 
% function s = make_struct(flist, vals)
% s = struct();
% for i=1:numel(flist), s.(flist{i}) = vals(i); end
% end
% 
% % ---- 小工具 ----
% function v = getw(opts, field, defaultv)
% if isfield(opts,'weights') && isstruct(opts.weights) && isfield(opts.weights, field)
%     v = opts.weights.(field);
% else
%     v = defaultv;
% end
% end
% 
% function s = tern(cond,a,b), if cond, s=a; else, s=b; end; end
% function p = clamp(p, lb, ub), p = min(max(p, lb), ub); end
% 
% % ---- 容许误差辅助 ----
% function R = fillTolRel(R, defaultRel)
% if ~isfield(R,'V'),    R.V    = defaultRel; end
% if ~isfield(R,'S'),    R.S    = defaultRel; end
% if ~isfield(R,'Ry'),   R.Ry   = defaultRel; end
% if ~isfield(R,'Tmax'), R.Tmax = defaultRel; end
% if ~isfield(R,'Tmin'), R.Tmin = defaultRel; end
% end
% 
% function A = fillTolAbs(A, defaultAbs)
% if ~isfield(A,'V'),    A.V    = defaultAbs; end
% if ~isfield(A,'S'),    A.S    = defaultAbs; end
% if ~isfield(A,'Ry'),   A.Ry   = defaultAbs; end
% if ~isfield(A,'Tmax'), A.Tmax = defaultAbs; end
% if ~isfield(A,'Tmin'), A.Tmin = defaultAbs; end
% end
% 
% function r = getRelTol(R, tag)
% switch tag
%     case 'V',    r = R.V;
%     case 'S',    r = R.S;
%     case 'Ry',   r = R.Ry;
%     case 'Tmax', r = R.Tmax;
%     case 'Tmin', r = R.Tmin;
% end
% end
% 
% function a = getAbsTol(A, tag)
% switch tag
%     case 'V',    a = A.V;
%     case 'S',    a = A.S;
%     case 'Ry',   a = A.Ry;
%     case 'Tmax', a = A.Tmax;
%     case 'Tmin', a = A.Tmin;
% end
% end
% 

%%
function result = fit_caps_from_targets(targets, init, lb, ub, opts)
% 最小二乘拟合 a,b,c,h,alpha_deg 以匹配目标:
% 可参与拟合的目标字段（给哪个就拟合哪个）：
%   targets.cap_volume, targets.cap_area, targets.Ry,
%   targets.theta_max_deg, targets.theta_min_deg
%
% === 残差精度控制点汇总 ===
% 1) 残差使用“相对误差”优先，避免量纲影响 (见 residual_vec)
% 2) 几何离散精度由 opts.N/Nr/Nt 控制；可启用 adaptive 自适应细化
% 3) 优化器差分步长与容差：中央差分 + 小步长 + 严容差 + 非零 TypicalX
% 4) 评估失败/无交：返回大罚值，确保优化远离不可行区

% ---------- 默认初值/边界（按你的要求） ----------
if nargin < 2 || isempty(init), init = [0.0017, 0.0017, 0.0017, 0.0012, 0]; end
if nargin < 3 || isempty(lb),   lb   = [0.0005, 0.0005, 0.0005, 0.0,   0]; end
if nargin < 4 || isempty(ub),   ub   = [0.0030, 0.0030, 0.0030, 0.004, 90]; end

% ---------- 默认拟合选项 ----------
if ~exist('opts','var'), opts = struct(); end
if ~isfield(opts,'N'),           opts.N = 360; end
if ~isfield(opts,'Nr'),          opts.Nr = 120; end
if ~isfield(opts,'Nt'),          opts.Nt = 360; end
if ~isfield(opts,'verbose'),     opts.verbose = true; end
if ~isfield(opts,'weights'),     opts.weights = struct(); end

% 自适应几何精度（可选）
if ~isfield(opts,'adaptive'),        opts.adaptive = false; end     % 默认关闭以保速度
if ~isfield(opts,'geom_tol'),        opts.geom_tol = 5e-4; end      % 几何量相对变化阈值
if ~isfield(opts,'refine_factor'),   opts.refine_factor = 1.5; end
if ~isfield(opts,'refine_max'),      opts.refine_max = 1; end       % 最多细化 1 次（保守）

% ---------- 收集启用的目标与权重 ----------
fields = {};  tvals = [];  wlist = [];
addTarget('cap_volume','V',    'wV',    1);
addTarget('cap_area',  'S',    'wS',    1);
addTarget('Ry',        'Ry',   'wRy',   1);
addTarget('theta_max_deg','Tmax','wTmax',1);
addTarget('theta_min_deg','Tmin','wTmin',1);
if isempty(fields)
    error('targets 为空：请至少提供 cap_volume / cap_area / Ry / theta_max_deg / theta_min_deg 中的一项。');
end
wlist = wlist(:); wlist = wlist ./ max(norm(wlist), eps);
% 若用户传入向量权重，且长度匹配，则覆盖
if ~isstruct(opts.weights)
    wv = opts.weights(:);
    if numel(wv)==numel(wlist), wlist = wv ./ max(norm(wv), eps); end
end

% ---------- 残差函数（相对误差 + 权重） ----------
    function r = residual_vec(p)
        % 越界直接返回大罚值，保证优化器远离不可行区域
        if any(p < lb) || any(p > ub)
            r = 1e6*ones(numel(fields),1); return;
        end
        % 几何评估（可自适应细化）
        [ok, predMap] = evaluate_geometry(p, opts, fields);
        if ~ok
            r = 1e6*ones(numel(fields),1); return;
        end
        % 将启用的各目标转成“相对误差”（target>0），否则绝对误差
        rr = zeros(numel(fields),1);
        for k=1:numel(fields)
            tk = tvals(k);
            pk = predMap.(fields{k});
            if tk > 0, rr(k) = (pk - tk)/tk; else, rr(k) = (pk - tk); end
        end
        % 加权
        r = wlist .* rr;
    end

% ---------- 优化配置（小步长 + 严容差 + 非零 TypicalX） ----------
use_lsq = (exist('lsqnonlin','file')==2);
p0 = clamp(init(:)', lb, ub);
if use_lsq
    fdstep = [5e-7, 5e-7, 5e-7, 5e-7, 5e-4];  % a,b,c,h 单位 m；角度单位 deg
    span  = max(ub - lb, eps);
    typX  = max([abs(p0); 0.1*span; 1e-12*ones(1,5)], [], 1);  % 避免 0
    opt = optimoptions('lsqnonlin', ...
        'Display',               tern(opts.verbose,'iter','off'), ...
        'MaxIterations',         4000, ...
        'FunctionTolerance',     1e-12, ...
        'StepTolerance',         1e-12, ...
        'FiniteDifferenceType',  'central', ...
        'FiniteDifferenceStepSize', fdstep, ...
        'ScaleProblem',          'none', ...
        'TypicalX',              typX);
    p_best = lsqnonlin(@residual_vec, p0, lb, ub, opt);
else
    obj = @(p) sum(residual_vec(clamp(p,lb,ub)).^2);
    opt = optimset('Display', tern(opts.verbose,'iter','off'), ...
                   'TolX', 1e-12, 'TolFun', 1e-12, ...
                   'MaxFunEvals', 1e5, 'MaxIter', 1e4);
    p_best = fminsearch(obj, p0, opt);
    p_best = clamp(p_best, lb, ub);
end

% ---------- 最终高精度评估（提高 N/Nr/Nt 降离散误差） ----------
N_final  = max(opts.N,  720);
Nr_final = max(opts.Nr, 240);
Nt_final = max(opts.Nt, 720);

a=p_best(1); b=p_best(2); c=p_best(3); h=p_best(4); alpha_deg=p_best(5);
out = compute_and_plot_contact_angles(a,b,c,h,alpha_deg, N_final, Nr_final, Nt_final, false);

% 打印拟合总结
if opts.verbose && ~isempty(out)
    pr = @(name,pv,tv) fprintf('%-7s: pred=%g, target=%g, rel.err=%+ .3e\n',name,pv,tv,(pv-tv)/(tv+eps));
    fprintf('拟合完成：a=%.6g, b=%.6g, c=%.6g, h=%.6g, alpha=%.3f°\n', a,b,c,h,alpha_deg);
    for k=1:numel(fields)
        switch fields{k}
            case 'V',    pr('V',    out.cap_volume,   tvals(k));
            case 'S',    pr('S',    out.cap_area,     tvals(k));
            case 'Ry',   pr('Ry',   out.Ry,           tvals(k));
            case 'Tmax', pr('Tmax', out.theta_max_deg,tvals(k));
            case 'Tmin', pr('Tmin', out.theta_min_deg,tvals(k));
        end
    end
    fprintf('phi_max = %.3f° , phi_min = %.3f°\n', out.phi_deg(out.idx_max), out.phi_deg(out.idx_min));
end

% ---------- 输出 ----------
result = struct();
result.best_params = struct('a',a,'b',b,'c',c,'h',h,'alpha_deg',alpha_deg);
result.out = out;
result.residuals = residual_vec(p_best);           % 最终残差（相对+加权）
result.phi_max_deg = out.phi_deg(out.idx_max);
result.phi_min_deg = out.phi_deg(out.idx_min);
result.enabled_targets = fields;

% ===== 内部函数：自适应几何评估 =====
function [ok, predMap] = evaluate_geometry(p, opts, fields_used)
    ok = true; predMap = struct();
    Na = opts.N; Nra = opts.Nr; Nta = opts.Nt;
    lastVals = [];                                 % 用于比较相邻精度的变化
    for refi = 0:opts.refine_max
        outa = compute_and_plot_contact_angles(p(1),p(2),p(3),p(4),p(5), ...
                    Na, Nra, Nta, false);
        if isempty(outa), ok=false; return; end
        currVals = collect_fields(outa, fields_used);
        if isempty(lastVals)
            lastVals = currVals;
        else
            % 计算相对变化率（防离散噪声），控制“残差几何精度”
            relchg = abs(currVals - lastVals) ./ max(abs(lastVals), 1e-12);
            if all(relchg <= opts.geom_tol) || ~opts.adaptive
                break;   % 已满足几何稳定性（或未启用自适应）
            end
            lastVals = currVals;
        end
        % 如需继续细化网格
        Na  = ceil(Na  * opts.refine_factor);
        Nra = ceil(Nra * opts.refine_factor);
        Nta = ceil(Nta * opts.refine_factor);
    end
    % 输出最终用于残差的预测值
    predMap = make_struct(fields_used, lastVals);
end

function v = collect_fields(outx, flist)
    v = zeros(numel(flist),1);
    for i=1:numel(flist)
        switch flist{i}
            case 'V',    v(i)=outx.cap_volume;
            case 'S',    v(i)=outx.cap_area;
            case 'Ry',   v(i)=outx.Ry;
            case 'Tmax', v(i)=outx.theta_max_deg;
            case 'Tmin', v(i)=outx.theta_min_deg;
        end
    end
end

function s = make_struct(flist, vals)
    s = struct();
    for i=1:numel(flist), s.(flist{i}) = vals(i); end
end

% ===== 小工具 =====
    function addTarget(tfld, tag, wname, wdef)
        if isfield(targets, tfld)
            fields{end+1} = tag; 
            tvals(end+1,1)  = targets.(tfld); 
            wlist(end+1,1)  = getw(opts, wname, wdef); 
        end
    end
end

% 工具函数
function v = getw(opts, field, defaultv)
    if isfield(opts,'weights') && isstruct(opts.weights) && isfield(opts.weights, field)
        v = opts.weights.(field);
    else
        v = defaultv;
    end
end

function s = tern(cond,a,b), if cond, s=a; else, s=b; end; end
function p = clamp(p, lb, ub), p = min(max(p, lb), ub); end

