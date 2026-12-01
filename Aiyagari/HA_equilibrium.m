function sol=HA_equilibrium(p,M,o,sigma_eta,warm)
% 外层求均衡利率；每次残差计算均调用Dynare的PFI与平稳分布迭代。
if nargin<5,warm=[];end
clockStart=tic;
[e,pe,P]=rouwenhorst(p.rho,sigma_eta/sqrt(1-p.rho^2),p.ne,1e-13,1e5);
a=exp(linspace(log(.25),log(p.amax+.25),p.na))'-.25;
ad=exp(linspace(log(.25),log(p.amax+.25),p.nd))'-.25;
L=pe'*e;
M.params(strcmp(M.param_names,'L'))=L;
s.pol.grids.a=a;s.pol.order={'e','a'};
s.d.grids.a=ad;s.d.order={'e','a'};
s.shocks.grids.e=e;s.shocks.Pi.e=P;
if isempty(warm)
    r0=.02;oldpol=[];
else
    r0=warm.r;
    oldpol.c=interp1(warm.a,warm.c',a,'linear','extrap')';
    oldpol.a=interp1(warm.a,warm.ap',a,'linear','extrap')';
end
trace=[];lastRate=NaN;lastResidual=NaN;lastH=[];lastLog='';
cacheRate=[];cacheResidual=[];cacheH={};cacheLog={};
halfwidth=.01;
if ~isempty(warm) && abs(warm.sigma_eta-sigma_eta)<1e-12,halfwidth=.001;end
lo=max(-.03,r0-halfwidth);hi=min(1/p.beta-1-.001,r0+halfwidth);
fl=excess(lo);fh=excess(hi);
if fl*fh>0
    lo=-.03;hi=1/p.beta-1-.001;
    fl=excess(lo);fh=excess(hi);
end
assert(fl*fh<0,'当前网格下没有找到利率根的括区间。');
root=fzero(@excess,[lo hi],optimset('TolX',p.rate_tol,'Display','off'));
excess(root);
ss=lastH.steady_state;
sol.sigma_eta=sigma_eta;sol.sigma_z=sigma_eta/sqrt(1-p.rho^2);
sol.r=root;sol.w=ss.agg.w;sol.K=ss.agg.K;sol.Y=ss.agg.Y;sol.L=L;
sol.e=e;sol.pe=pe;sol.P=P;sol.a=a;sol.ad=ad;
sol.c=ss.pol.values.c;sol.ap=ss.pol.values.a;sol.mu=ss.d.hist;
sol.trace=trace;sol.solver_log=lastLog;
sol.dynare_residual=max(abs(lastH.mat.F(:)));
sol.elapsed=toc(clockStart);
sol=HA_statistics(sol,p);

    function residual=excess(r)
        if isequal(r,lastRate),residual=lastResidual;return;end
        hit=find(cacheRate==r,1);
        if ~isempty(hit)
            lastRate=r;lastResidual=cacheResidual(hit);lastH=cacheH{hit};lastLog=cacheLog{hit};
            oldpol.c=lastH.steady_state.pol.values.c;oldpol.a=lastH.steady_state.pol.values.a;
            residual=lastResidual;return;
        end
        t0=tic;
        K=L*(p.alpha*p.A/(r+p.delta))^(1/(1-p.alpha));
        w=(1-p.alpha)*p.A*(K/L)^p.alpha;
        s.agg=struct('r',r,'w',w,'K',K,'Y',p.A*K^p.alpha*L^(1-p.alpha));
        cash=(1+r)*a'+w*e;
        if isempty(oldpol)
            s.pol.values.c=.05*cash+.5*w*e;
            s.pol.values.a=cash-s.pol.values.c;
        else
            % 旧储蓄函数用作初值，并保持新价格下的预算可行性。
            s.pol.values.a=max(0,min(oldpol.a,cash-1e-6));
            s.pol.values.c=cash-s.pol.values.a;
        end
        [lastLog,h]=evalc('heterogeneity.compute_steady_state(M,o,struct(),s)');
        ss0=h.steady_state;
        oldpol.c=ss0.pol.values.c;oldpol.a=ss0.pol.values.a;
        Ks=sum(ss0.d.hist,1)*ad;
        residual=(Ks-K)/K;
        lastRate=r;lastResidual=residual;lastH=h;
        cacheRate(end+1)=r;cacheResidual(end+1)=residual;
        cacheH{end+1}=h;cacheLog{end+1}=lastLog;
        trace(end+1,:)=[r,K,Ks,residual,toc(t0)];
        fprintf('sigma=%.2f  r=% .7f  Kd=%.6f  Ks=%.6f  gap=% .3e  %.1fs\n',...
            sigma_eta,r,K,Ks,residual,trace(end,5));
    end
end
