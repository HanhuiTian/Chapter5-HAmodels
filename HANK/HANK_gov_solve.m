function [p,h,dr,M,opt]=HANK_gov_solve(p,warm,mode)
% 给定 beta 和 chi，求解均衡利率与产出。
here=fileparts(mfilename('fullpath'));
build=fullfile(here,'build'); if ~isfolder(build), mkdir(build); end
addpath(p.dynare_path); addpath(build);
copyfile(fullfile(here,'hank_government.mod'),fullfile(build,'hank_government.mod'));
old=pwd; cleanup=onCleanup(@()cd(old)); cd(build);
dynare hank_government.mod noclearall nolog;
M=evalin('base','M_'); opt=evalin('base','options_');
M.Sigma_e=p.sigma_i^2;
o=opt.heterogeneity;
o.time_iteration.tol=p.policy_tol; o.time_iteration.max_iter=4000;
o.time_iteration.early_stopping=0; o.time_iteration.verbosity=0;
o.time_iteration.solver_tolf=1e-12; o.time_iteration.solver_tolx=1e-12;
o.time_iteration.solver_stop_on_error=true;
o.forward.tol=p.distribution_tol; o.forward.max_iter=50000; o.forward.verbosity=0;
o.calibration.target_equations={'Asset market clearing','Labor market clearing'};
o.calibration.tolf=1e-8; o.calibration.verbosity=0;
[e,~,P]=rouwenhorst(p.rho_e,p.sd_loge,p.ne,1e-13,1e5);
a=exp(linspace(log(.2),log(p.amax+p.bbar+.2),p.na))'-.2-p.bbar;
ad=exp(linspace(log(.2),log(p.amax+p.bbar+.2),p.nd))'-.2-p.bbar;
s.pol.grids.a=a; s.pol.order={'e','a'};
s.d.grids.a=ad; s.d.order={'e','a'};
s.shocks.grids.e=e; s.shocks.Pi.e=P;
vars=fieldnames(warm.pol.values);
for j=1:numel(vars)
    v=vars{j}; s.pol.values.(v)=interp1(warm.pol.grids.a,warm.pol.values.(v)',a,'linear','extrap')';
end
lo=-.01; hi=1/p.beta-1-1e-5;
x0=[log((p.rss-lo)/(hi-p.rss)); log(p.Yss)];
setting=optimset('Display','iter','TolFun',1e-9,'TolX',1e-9,...
    'FinDiffRelStep',1e-3,'MaxIter',60,'MaxFunEvals',250);
h=[]; count=0;
[root,res,flag]=fsolve(@markets,x0,setting);
markets(root);
assert(flag>0 && max(abs(res))<1e-7,'Stationary equilibrium failed.');
opt.heterogeneity=o; opt.heterogeneity.solve.truncation_horizon=p.T;
fprintf('\nDynare SSJ, B=%.3f, mode=%s, horizon=%d.\n',p.B,mode,p.T);
dr=heterogeneity.solve(M,opt.heterogeneity.solve,h);

    function residual=markets(x)
        first=lo+(hi-lo)/(1+exp(-x(1)));
        p.rss=first; p.Yss=exp(x(2));
        for k=1:numel(M.param_names)
            v=M.param_names{k}; M.params(k)=p.(v);
        end
        s.agg=struct('Y',p.Yss,'C',p.Yss,'N',p.Yss/p.A,'w',p.A/p.mu,...
            'Div',p.Yss*(1-1/p.mu),'Tr',-p.rss*p.B,...
            'Pi',1,'R',1+p.rss,'r',p.rss,'re',p.rss,'z',0);
        [solverLog,h]=evalc('heterogeneity.compute_steady_state(M,o,struct(),s)');
        ap=interp1(a,h.steady_state.pol.values.a',ad)';
        ns=interp1(a,h.steady_state.pol.values.ns',ad)';
        residual=[sum(ap.*h.steady_state.d.hist,'all')-p.B;...
            sum(ns.*h.steady_state.d.hist,'all')-p.Yss/p.A];
        s.pol.values=h.steady_state.pol.values; s.d.hist=h.steady_state.d.hist;
        h.calibration_log=solverLog; count=count+1;
        fprintf(' %2d beta=%.8f chi=%.8f r=%.8f Y=%.6f assets=% .2e labor=% .2e\n',...
            count,p.beta,p.chi,p.rss,p.Yss,residual(1),residual(2));
    end
end
