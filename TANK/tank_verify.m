function tank_verify(here,tank,rank)
% 核验一阶IRF上的预算、加总、Euler、政策和冲击过程。
models={rank,tank};rows={};
for m=1:2
 z=models{m};p=z.p;s=z.s;
 % 对Dynare生成的原始非线性方程作复数步长求导，独立核验全部动态方程。
 addpath(fullfile(here,'build',z.M_.fname));
 % Dynare 7.1的生成函数按完整的滞后、当期、超前三个变量块接收y。
 fun=str2func([z.M_.fname '.dynamic_resid']);
 inc=reshape(1:3*z.M_.endo_nbr,z.M_.endo_nbr,3)';
 y0=repmat(z.oo_.steady_state,3,1);xe=zeros(z.M_.exo_nbr,1);
 Jy=zeros(z.M_.endo_nbr,numel(y0));Je=zeros(z.M_.endo_nbr,numel(xe));h=1e-20;
 for q=1:numel(y0)
     yc=y0;yc(q)=yc(q)+1i*h;Jy(:,q)=imag(fun(yc,xe,z.M_.params,z.oo_.steady_state))/h;
 end
 for q=1:numel(xe)
     xc=xe;xc(q)=1i*h;Je(:,q)=imag(fun(y0,xc,z.M_.params,z.oo_.steady_state))/h;
 end
 shocks={'eA','ei'};if m==2,shocks{3}='eT';end
 for j=1:numel(shocks)
    sg=1;if strcmp(shocks{j},'ei'),sg=-1;end
    names=z.M_.endo_names;d=struct;v=struct;minlevel=Inf;
    for k=1:numel(names)
        name=names{k};d.(name)=sg*z.oo_.irfs.([name '_' shocks{j}])(:);
        if ~strcmp(name,'tau'),v.(name)=d.(name)/s.(name);minlevel=min(minlevel,min(s.(name)+d.(name)));end
    end
    H=numel(d.Y);lag=@(a)[0;a(1:end-1)];next=@(a)[a(2:end);0];
    e=zeros(H,3);e(1,j)=sg;
    er=[d.Y-d.C,d.Y-s.A/s.Delta*d.N-s.Y*v.A+s.Y*v.Delta,...
        d.D-d.Y+s.N*d.w+s.w*d.N,...
        v.A-p.rhoA*lag(v.A)-p.sigA*e(:,1),...
        v.R-p.rhoi*lag(v.R)-(1-p.rhoi)*(p.phipi*v.Pi+p.phix*v.Y)-p.sigi*e(:,2)];
    if m==2
        er=[er,d.CH-s.w*d.NH-s.NH*d.w-d.tau/p.lambda,...
            d.C-(1-p.lambda)*d.CR-p.lambda*d.CH,...
            d.N-(1-p.lambda)*d.NR-p.lambda*d.NH,...
            d.CR-s.w*d.NR-s.NR*d.w-d.D/(1-p.lambda)+d.tau/(1-p.lambda),...
            p.varphi*v.NR+p.sigma*v.CR-v.w,p.varphi*v.NH+p.sigma*v.CH-v.w,...
            d.tau-p.rhoT*lag(d.tau)-p.sigT*s.Y*e(:,3)];
        cr=v.CR;
    else,er=[er,p.varphi*v.N+p.sigma*v.C-v.w];cr=v.C;end
    er=[er,cr-next(cr)+(v.R-next(v.Pi))/p.sigma,v.Q+p.sigma*(cr-lag(cr))];
    err=max(abs(er(1:100,:)),[],'all');assert(err<1e-8,'一阶均衡条件不满足。');assert(minlevel>0,'一阶路径出现非正变量。');
    dy=zeros(numel(y0),100);
    for q=1:3
        for k=1:numel(names)
            if inc(q,k)==0,continue;end
            path=d.(names{k});if q==1,path=lag(path);elseif q==3,path=next(path);end
            dy(inc(q,k),:)=path(1:100)';
        end
    end
    ex=zeros(numel(xe),100);ex(j,1)=sg;
    fullerr=max(abs(Jy*dy+Je*ex),[],'all');assert(fullerr<1e-8,'原始动态方程核验失败。');
    rows(end+1,:)={m==2,shocks{j},z.static_residual,err,fullerr,minlevel,max(abs(d.Y(101:end)))};
 end
end
report=cell2table(rows,'VariableNames',{'TANK','shock','steady_residual','IRF_residual','all_equation_residual','min_positive_level','output_tail'});
writetable(report,fullfile(here,'results','verification.csv'));disp(report);
end
