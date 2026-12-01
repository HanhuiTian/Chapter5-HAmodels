function HANK_gov_wealth_gini
% Net-wealth Gini response to the saved one-standard-deviation monetary easing.
% Keep negative assets. The ordinary net-wealth Gini can exceed one.
% Reuse the fixed-parameter government-bond solution, without resolving GE.
here=fileparts(mfilename('fullpath')); out=fullfile(here,'results');
s=load(fullfile(out,'fixed_solution.mat'),'p','ss','irf');
s.p.dynare_path=setup_dynare;
build=fullfile(here,'build_gini'); if ~isfolder(build), mkdir(build); end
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
save(fullfile(out,'wealth_gini_irf.mat'),'baseline','fine','grid_check');

Quarter=baseline.quarter;
data=table(Quarter,repmat(baseline.steady_gini,size(Quarter)),...
    baseline.gini_change,100*baseline.gini_change,...
    baseline.steady_gini+baseline.gini_change,...
    fine.gini_change,baseline.mean_asset_change,...
    'VariableNames',{'Quarter','SteadyNetWealthGini','GiniChange',...
    'GiniPointsChange','LinearizedGiniLevel','FineGridGiniChange','MeanNetAssetsChange'});
writetable(data,fullfile(out,'wealth_gini_irf.csv'));

set(groot,'defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei',...
    'defaultAxesFontSize',12,'defaultTextFontSize',12);
f=figure('Color','w','Position',[80 80 1000 570]);
H=80;
plot(Quarter(1:H),100*baseline.gini_change(1:H),'Color',[.10 .30 .65],'LineWidth',2);
hold on; yline(0,':','Color',[.5 .5 .5]); grid on; box off;
xlim([0 H-1]); xticks(0:10:H-1);
xlabel('季度'); ylabel('净资产基尼系数变化（基尼点）');
title('货币宽松冲击：家庭净资产不平等的响应','FontWeight','normal');
exportgraphics(f,fullfile(out,'wealth_gini_irf.png'),'Resolution',220);
savefig(f,fullfile(out,'wealth_gini_irf.fig')); close(f);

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

% G(q)=q'*abs(a-a')*q/(2*mean(a)). Its derivative matches the SSJ order.
a=s.ss.d.grids.a; q=sum(reshape(mu,ne,[]),1)';
distance=abs(a-a'); mean_a=a'*q;
G=q'*(distance*q)/(2*mean_a);
gradient=(distance*q-G*a)/mean_a;
dmu=zeros(nd,1); dq=zeros(numel(a),T); dC=zeros(T,1);
for t=1:T
    dC(t)=dc(t,:)*mu+mat.d.x_bar(ic,:)*dmu;
    % Apply this period's saving choices: quarter zero is END of shock quarter.
    dmu=P*dmu+D*(da(t,:)'.*mu);
    dq(:,t)=sum(reshape(dmu,ne,[]),1)';
end
dG=(gradient'*dq)';
dmean=(a'*dq)';
checks.mass=max(abs(sum(dq,1)));
checks.mean_assets=max(abs(dmean));
checks.consumption_aggregation=max(abs(dC-s.irf.C));
assert(checks.mass<1e-10 && checks.mean_assets<1e-6 && checks.consumption_aggregation<1e-8);

% Check the Gini derivative against a small perturbation of its quadratic form.
step=1e-4; [~,imax]=max(abs(dG)); v=dq(:,imax);
qp=q+step*v; qm=q-step*v;
Gp=qp'*(distance*qp)/(2*(a'*qp)); Gm=qm'*(distance*qm)/(2*(a'*qm));
checks.gini_derivative=abs((Gp-Gm)/(2*step)-dG(imax));
assert(checks.gini_derivative<1e-8);

result.quarter=(0:T-1)'; result.parameters=p;
result.steady_gini=G; result.mean_net_assets=mean_a;
result.asset_grid=a; result.steady_asset_mass=q;
result.asset_mass_change=dq; result.gini_change=dG;
result.mean_asset_change=dmean; result.checks=checks;
result.units='Gini coefficient units; multiply by 100 for Gini points.';
result.timing='End-of-period real net assets; quarter 0 is the shock quarter.';
result.approximation='First-order response around the saved stationary equilibrium.';
end
