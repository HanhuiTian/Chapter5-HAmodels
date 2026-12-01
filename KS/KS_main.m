function KS_main(mode)
% 默认重绘保存结果；'solve' 从头重算稳态、SSJ和RBC对照。
if nargin<1, mode='figures'; end
assert(any(strcmpi(mode,{'figures','solve'})),'使用 figures 或 solve。');
here=fileparts(mfilename('fullpath')); addpath(here);
out=fullfile(here,'results'); if ~isfolder(out), mkdir(out); end
if strcmpi(mode,'figures')
    copyfile(fullfile(here,'reference_results','KS_results.mat'),out);
    load(fullfile(out,'KS_results.mat'),'p','b','irf','ra','test','checks');
else
    tic; p=HA_parameters; p.rhoA=.9; p.sigmaA=.01;
    p.T=300; p.H=60; p.seed=20261130; p.ntrain=10000; p.ntest=5000;
    [Mha,o]=HA_setup(p);
    b=HA_equilibrium(p,Mha,o,p.sigma_eta);
    build=fullfile(here,'build'); old=pwd; clean=onCleanup(@()cd(old)); cd(build);
    copyfile(fullfile(here,'ks.mod'),'ks.mod');
    dynare ks.mod noclearall nolog;
    M=evalin('base','M_'); opt=evalin('base','options_');
    for name={'beta','gamma','alpha','delta','L','rhoA','sigmaA'}
        if strcmp(name{1},'L'), value=b.L; else, value=p.(name{1}); end
        M.params(strcmp(M.param_names,name{1}))=value;
    end
    M.params(strcmp(M.param_names,'Abar'))=p.A;
    M.Sigma_e=p.sigmaA^2;
    s.pol.grids.a=b.a; s.pol.order={'e','a'};
    s.pol.values.c=b.c; s.pol.values.a=b.ap;
    s.d.grids.a=b.ad; s.d.order={'e','a'};
    s.shocks.grids.e=b.e; s.shocks.Pi.e=b.P;
    s.agg=struct('Y',b.Y,'C',b.C,'I',p.delta*b.K,'r',b.r,'w',b.w,'K',b.K,'A',p.A);
    fprintf('\n重新求解家庭决策和平稳分布，检查KS基准。\n');
    h=heterogeneity.compute_steady_state(M,o,struct(),s);
    b.C=h.steady_state.agg.C;
    checks.steady=max(abs(h.mat.F(:)));
    checks.capital=abs(sum(h.steady_state.d.hist,1)*b.ad-b.K)/b.K;
    opt.heterogeneity.solve.truncation_horizon=p.T;
    fprintf('\nDynare SSJ：截断期数%d。\n',p.T);
    dr=heterogeneity.solve(M,opt.heterogeneity.solve,h);
    names={'Y','C','I','r','w','K','A'};
    for j=1:numel(names)
        v=names{j}; irf.(v)=dr.G.(v).epsA(:,1)*p.sigmaA;
    end
    % 加长截断期数，核查前60期响应。
    longer=opt.heterogeneity.solve; longer.truncation_horizon=400;
    drlong=heterogeneity.solve(M,longer,h);
    checks.horizon=0;
    for j=1:numel(names)
        v=names{j}; ss=h.steady_state.agg.(v);
        gap=(drlong.G.(v).epsA(1:p.H,1)*p.sigmaA-irf.(v)(1:p.H))/ss;
        checks.horizon=max(checks.horizon,max(abs(gap)));
    end
    checks.resource=max(abs(irf.Y-irf.C-irf.I));
    checks.tfp=max(abs(irf.A/p.A-p.sigmaA*p.rhoA.^(0:p.T-1)'));
    assert(checks.capital<2e-5 && checks.steady<1e-6,'稳态精度不足。');
    assert(checks.resource<1e-6 && checks.horizon<1e-5 && checks.tfp<1e-10,'动态求解核查未通过。');
    % 用完整分布的SSJ响应进行随机模拟，预测式不进入模型求解。
    rng(p.seed,'twister'); n=p.T+p.ntrain+p.ntest+1;
    shocks=p.sigmaA*randn(n,1);
    for j=1:numel(names)
        v=names{j}; sim.(v)=h.steady_state.agg.(v)+filter(dr.G.(v).epsA(:,1),1,shocks);
    end
    test=KS_prediction(sim,p,b);
    save(fullfile(out,'KS_ssj.mat'),'p','b','irf','test','checks');
    % 对照模型采用相同的偏好、技术参数及固定劳动。
    copyfile(fullfile(here,'rbc.mod'),'rbc.mod');
    dynare rbc.mod noclearall nolog;
    Mr=evalin('base','M_'); optr=evalin('base','options_'); oor=evalin('base','oo_');
    for name={'beta','gamma','alpha','delta','rhoA','sigmaA'}
        Mr.params(strcmp(Mr.param_names,name{1}))=p.(name{1});
    end
    Mr.params(strcmp(Mr.param_names,'L'))=b.L;
    Mr.params(strcmp(Mr.param_names,'Abar'))=p.A;
    Mr.Sigma_e=p.sigmaA^2;
    optr.order=1; optr.irf=p.H; optr.nograph=true; optr.noprint=true;
    optr.nomoments=true; optr.nocorr=true;
    [info,oor,optr,Mr]=stoch_simul(Mr,optr,oor,{});
    assert(info(1)==0,'RBC求解失败。');
    ra=pack_rbc(Mr,oor);
    runtime=toc; versions=struct('MATLAB',version,'Dynare',dynare_version);
    save(fullfile(out,'KS_results.mat'),'p','b','irf','ra','test','checks','runtime','versions','sim','shocks');
    fprintf('计算完成，用时%.1f秒。\n',runtime);
end
KS_output(p,b,irf,ra,test,checks,out);
KS_slide_figures;
end

function r=pack_rbc(M,oo)
r.beta=M.params(strcmp(M.param_names,'beta'));
for j=1:numel(M.endo_names)
    v=M.endo_names{j}; r.ss.(v)=oo.dr.ys(j); r.irf.(v)=oo.irfs.([v '_epsA'])(:);
end
end

