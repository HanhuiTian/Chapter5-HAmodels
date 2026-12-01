function HANK_gov_consumption_gini
% Consumption Gini response to the saved one-standard-deviation monetary easing.
% Account for both consumption policy changes and the changing state distribution.
% Reuse the fixed-parameter government-bond solution, without resolving GE.
here=fileparts(mfilename('fullpath')); out=fullfile(here,'results');
s=load(fullfile(out,'fixed_solution.mat'),'p','ss','irf');
s.p.dynare_path=setup_dynare;
build=fullfile(here,'build_consumption_gini'); if ~isfolder(build), mkdir(build); end
copyfile(fullfile(here,'hank_government.mod'),fullfile(build,'hank_government.mod'));
old=pwd; cleanup=onCleanup(@()cd(old)); cd(build);
dynare hank_government.mod noclearall nolog;
M=evalin('base','M_'); opt=evalin('base','options_');
baseline=distribution_response(s,M,opt);

% A previously solved finer grid provides an independent discretization check.
s_fine=load(fullfile(out,'fixed_accuracy.mat'),'p','ss','irf');
fine=distribution_response(s_fine,M,opt);
grid_check.max_response_difference=max(abs(baseline.gini_change-fine.gini_change));
grid_check.steady_gini_difference=baseline.steady_gini-fine.steady_gini;
save(fullfile(out,'consumption_gini_irf.mat'),'baseline','fine','grid_check');

Quarter=baseline.quarter;
data=table(Quarter,repmat(baseline.steady_gini,size(Quarter)),...
    baseline.gini_change,100*baseline.gini_change,...
    baseline.steady_gini+baseline.gini_change,...
    fine.gini_change,baseline.policy_component,baseline.distribution_component,...
    'VariableNames',{'Quarter','SteadyConsumptionGini','GiniChange',...
    'GiniPointsChange','LinearizedGiniLevel','FineGridGiniChange',...
    'ConsumptionPolicyComponent','StateDistributionComponent'});
writetable(data,fullfile(out,'consumption_gini_irf.csv'));

set(groot,'defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei',...
    'defaultAxesFontSize',12,'defaultTextFontSize',12);
f=figure('Color','w','Position',[80 80 1000 570]);
H=80;
plot(Quarter(1:H),100*baseline.gini_change(1:H),'Color',[.10 .30 .65],'LineWidth',2);
hold on; yline(0,':','Color',[.5 .5 .5]); grid on; box off;
xlim([0 H-1]); xticks(0:10:H-1);
xlabel('季度'); ylabel('消费基尼系数变化（基尼点）');
title('货币宽松冲击：家庭消费不平等的响应','FontWeight','normal');
exportgraphics(f,fullfile(out,'consumption_gini_irf.png'),'Resolution',220);
savefig(f,fullfile(out,'consumption_gini_irf.fig')); close(f);

fprintf('\nSteady Gini: %.9f; impact change: %.9f (%.6f Gini points).\n',...
    baseline.steady_gini,baseline.gini_change(1),100*baseline.gini_change(1));
[lo,tlo]=min(baseline.gini_change); [hi,thi]=max(baseline.gini_change);
fprintf('Minimum %.9f at quarter %d; maximum %.9f at quarter %d.\n',lo,tlo-1,hi,thi-1);
fprintf('Fine-grid impact %.9f; minimum %.9f.\n',fine.gini_change(1),min(fine.gini_change));
disp(baseline.checks); disp(fine.checks); disp(grid_check);
end

function result=distribution_response(s,M,opt)
p=s.p;
for k=1:numel(M.param_names)
    v=M.param_names{k}; M.params(k)=p.(v);
end
[~,h]=evalc('heterogeneity.load_steady_state(M,opt.heterogeneity,struct(),s.ss)');
mat=h.mat; dim=h.sizes; ix=h.indices; hh=M.heterogeneity;
assert(dim.N_Y.lag==0 && dim.N_Y.lead==0 && dim.N_Y.exo==0);
T=numel(s.irf.C); nv=hh.endo_nbr; np=dim.N_sp;
ic=find(strcmp(hh.endo_names,'c')); ia=hh.state_var;
inputs=zeros(dim.N_Y.all,T);
for k=1:dim.N_Y.all
    inputs(k,:)=s.irf.(ix.Y.names.current{k});
end

% Backward solution of the linearized household problem, as in Dynare 7.1.
cur=nv+(1:nv); fut=2*nv+(1:nv);
Ex=compute_expected_dx(mat.pol.x_bar,mat.pol.ind,mat.pol.w,...
    mat.pol.inv_h,mat.Mu,mat.pol.dims);
F=mat.dF(:,cur,:);
F(:,ia,:)=F(:,ia,:)+pagemtimes(mat.dF(:,fut,:),Ex);
L=-pagemldivide(F,cat(2,mat.dF(:,fut,:),mat.dF(:,ix.Y.ind_in_dF,:)));
future=L(:,1:nv,:); current=L(:,nv+1:end,:);
next=zeros(nv,np); dc=zeros(T,dim.N_om); da=dc;
for t=T:-1:1
    expected=reshape(next*mat.pol.Phi_e,nv,1,np);
    rhs=pagemtimes(future,expected)+pagemtimes(current,inputs(:,t));
    rhs=reshape(rhs,nv,np); now=zeros(nv,np);
    now(:,mat.pol.P)=(rhs(:,mat.pol.Q)/mat.pol.U)/mat.pol.L;
    values=now*mat.d.Phi;
    dc(t,:)=values(ic,:); da(t,:)=values(ia,:);
    next=now;
end

% Stationary transition P and its derivative with respect to asset choices.
nd=dim.N_om; ne=dim.N_e;
[ii,jj,vv]=compute_Phi_tilde_e(mat.d.ind,mat.d.w,mat.d.dims,mat.Mu);
P=sparse(ii,jj,vv,nd,nd);
col=(1:nd)'; eindex=mod(col-1,ne)+1; low=double(mat.d.ind(:,1));
D=sparse(nd,nd); Pcheck=sparse(nd,nd);
for j=1:ne
    rows=j+ne*(low-1); prob=mat.Mu(eindex,j);
    slope=prob.*mat.d.inv_h(:,1);
    D=D+sparse([rows;rows+ne],[col;col],[-slope;slope],nd,nd);
    Pcheck=Pcheck+sparse([rows;rows+ne],[col;col],...
        [prob.*mat.d.w(:,1);prob.*(1-mat.d.w(:,1))],nd,nd);
end
mu=mat.d.hist;
checks.transition=norm(P-Pcheck,1);
checks.stationarity=max(abs(P*mu-mu));
assert(checks.transition<1e-12 && checks.stationarity<1e-10);

% G(c,mu)=sum_ij mu_i*mu_j*abs(c_i-c_j)/(2*C).
% Sort consumption to compute the pairwise sums without a dense square matrix.
c=mat.d.x_bar(ic,:)'; [cs,order]=sort(c); qs=mu(order);
mass=cumsum(qs); spending=cumsum(qs.*cs); C=c'*mu;
rank=2*mass-qs-sum(qs);
G=sum(qs.*cs.*rank)/C;
absolute_gap=cs.*(mass-qs)-(spending-qs.*cs)+C-spending-cs.*(sum(qs)-mass);
gradient_c=zeros(nd,1); gradient_mu=gradient_c;
gradient_c(order)=qs.*(rank-G)/C;
gradient_mu(order)=(absolute_gap-G*cs)/C;
checks.scale_invariance=abs(gradient_c'*c);
assert(checks.scale_invariance<1e-10);

dmu=zeros(nd,1); dC=zeros(T,1); policy=zeros(T,1); distribution=policy;
checks.mass=0; checks.mean_assets=0; checks.gini_derivative=0;
a=repelem(s.ss.d.grids.a,ne);
for t=1:T
    % This period's consumption is evaluated with the BEGINNING state masses.
    dC(t)=dc(t,:)*mu+c'*dmu;
    policy(t)=dc(t,:)*gradient_c;
    distribution(t)=gradient_mu'*dmu;
    % Check the total derivative by perturbing consumption and masses together.
    if t<=40
        step=1e-5;
        Gp=weighted_gini(c+step*dc(t,:)',mu+step*dmu);
        Gm=weighted_gini(c-step*dc(t,:)',mu-step*dmu);
        checks.gini_derivative=max(checks.gini_derivative,...
            abs((Gp-Gm)/(2*step)-policy(t)-distribution(t)));
    end
    dmu=P*dmu+D*(da(t,:)'.*mu);
    checks.mass=max(checks.mass,abs(sum(dmu)));
    checks.mean_assets=max(checks.mean_assets,abs(a'*dmu));
end
dG=policy+distribution;
checks.consumption_aggregation=max(abs(dC-s.irf.C));
assert(checks.mass<1e-10 && checks.mean_assets<1e-6 && checks.consumption_aggregation<1e-8);
assert(checks.gini_derivative<1e-8);

result.quarter=(0:T-1)'; result.parameters=p;
result.steady_gini=G; result.mean_consumption=C;
result.steady_consumption=c; result.steady_state_mass=mu;
result.gini_change=dG; result.policy_component=policy;
result.distribution_component=distribution; result.checks=checks;
result.units='Gini coefficient units; multiply by 100 for Gini points.';
result.timing='Current consumption with beginning-of-period state masses; quarter 0 is the shock quarter.';
result.approximation='First-order response around the saved stationary equilibrium.';
end

function G=weighted_gini(c,q)
[c,order]=sort(c); q=q(order);
G=sum(q.*c.*(2*cumsum(q)-q-sum(q)))/(sum(q)*(c'*q));
end
