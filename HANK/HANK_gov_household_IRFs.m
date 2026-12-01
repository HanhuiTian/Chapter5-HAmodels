function HANK_gov_household_IRFs
% Consumption IRFs of cohorts defined by assets BEFORE the aggregate shock.
% Each cohort is followed under the shock and under the no-shock baseline.
% The backward linearization follows Dynare 7.1 +heterogeneity/solve.m.
here=fileparts(mfilename('fullpath')); out=fullfile(here,'results');
s=load(fullfile(out,'fixed_solution.mat'),'p','ss','irf'); p=s.p;
p.dynare_path=setup_dynare;
build=fullfile(here,'build_cohorts'); if ~isfolder(build), mkdir(build); end
copyfile(fullfile(here,'hank_government.mod'),fullfile(build,'hank_government.mod'));
old=pwd; cleanup=onCleanup(@()cd(old)); cd(build);
dynare hank_government.mod noclearall nolog;
M=evalin('base','M_'); opt=evalin('base','options_');
for k=1:numel(M.param_names)
    v=M.param_names{k}; M.params(k)=p.(v);
end
[~,h]=evalc('heterogeneity.load_steady_state(M,opt.heterogeneity,struct(),s.ss)');
mat=h.mat; dim=h.sizes; ix=h.indices; hh=M.heterogeneity;
assert(dim.N_Y.lag==0 && dim.N_Y.lead==0 && dim.N_Y.exo==0,...
    'This teaching model has current aggregate inputs only.');
H=40; T=numel(s.irf.C); nv=hh.endo_nbr; np=dim.N_sp;
ic=find(strcmp(hh.endo_names,'c')); ia=hh.state_var;
inputs=zeros(dim.N_Y.all,T);
for k=1:dim.N_Y.all
    inputs(k,:)=s.irf.(ix.Y.names.current{k});
end

% Backward solution of the linearized household equations on the policy grid.
% Include how changing next assets changes the expected future policy value.
cur=nv+(1:nv); fut=2*nv+(1:nv);
Ex=compute_expected_dx(mat.pol.x_bar,mat.pol.ind,mat.pol.w,...
    mat.pol.inv_h,mat.Mu,mat.pol.dims);
F=mat.dF(:,cur,:);
F(:,ia,:)=F(:,ia,:)+pagemtimes(mat.dF(:,fut,:),Ex);
L=-pagemldivide(F,cat(2,mat.dF(:,fut,:),mat.dF(:,ix.Y.ind_in_dF,:)));
future=L(:,1:nv,:); current=L(:,nv+1:end,:);
next=zeros(nv,np); dc_policy=zeros(H,dim.N_om); da_policy=dc_policy;
for t=T:-1:1
    expected=reshape(next*mat.pol.Phi_e,nv,1,np);
    rhs=pagemtimes(future,expected)+pagemtimes(current,inputs(:,t));
    rhs=reshape(rhs,nv,np); now=zeros(nv,np);
    now(:,mat.pol.P)=(rhs(:,mat.pol.Q)/mat.pol.U)/mat.pol.L;
    if t<=H
        values=now*mat.d.Phi;
        dc_policy(t,:)=values(ic,:); da_policy(t,:)=values(ia,:);
    end
    next=now;
end

% The transition matrix uses the same asset lotteries and Markov chain as Dynare.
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
checks.transition=norm(P-Pcheck,1);
checks.stationarity=max(abs(P*mat.d.hist-mat.d.hist));
assert(checks.transition<1e-12 && checks.stationarity<1e-10,'Transition matrix check failed.');

% Initial cohorts: debtors, nonnegative assets up to the mean, above the mean.
a=repelem(s.ss.d.grids.a,ne); e=repmat(s.ss.shocks.grids.e,numel(s.ss.d.grids.a),1);
masks=[a<0,a>=0 & a<=p.B,a>p.B];
mu0=mat.d.hist.*masks; mass=sum(mu0,1);
groups.names={'净负债家庭（a<0）','低资产家庭（0≤a≤1）','高资产家庭（a>1）'};
groups.threshold=p.B; groups.mass=mass;
groups.mean_assets=(a'*mu0)./mass; groups.mean_efficiency=(e'*mu0)./mass;
mu=mu0; dmu=zeros(nd,3); cbar=mat.d.x_bar(ic,:);
baseline=zeros(H,3); change=baseline; mass_error=0;
for t=1:H
    baseline(t,:)=(cbar*mu)./mass;
    change(t,:)=(dc_policy(t,:)*mu+cbar*dmu)./mass;
    % The tag remains fixed, while a and e evolve inside each cohort.
    dmu=P*dmu+D*(da_policy(t,:)'.*mu);
    mu=P*mu;
    mass_error=max(mass_error,max(abs(sum(dmu,1))));
end
irf=100*change./baseline;
checks.cohort_mass=mass_error;
checks.baseline_aggregation=max(abs(baseline*mass'-s.ss.agg.C));
checks.irf_aggregation=max(abs(change*mass'-s.irf.C(1:H)));
assert(checks.cohort_mass<1e-10 && checks.baseline_aggregation<1e-9 &&...
    checks.irf_aggregation<1e-8,'Cohort aggregation check failed.');
groups.initial_consumption=baseline(1,:);
groups.initial_consumption_share=mass.*baseline(1,:)/s.ss.agg.C;

% Use a small perturbation to stay inside the original interpolation cells.
step=1e-7; a0=mat.d.x_bar(ia,:)'; dad=da_policy(1,:)';
[ip,wp]=find_bracket_linear_weight(s.ss.d.grids.a,a0+step*dad);
[im,wm]=find_bracket_linear_weight(s.ss.d.grids.a,a0-step*dad);
[i,j,v]=compute_Phi_tilde_e(ip,wp,mat.d.dims,mat.Mu); Pp=sparse(i,j,v,nd,nd);
[i,j,v]=compute_Phi_tilde_e(im,wm,mat.d.dims,mat.Mu); Pm=sparse(i,j,v,nd,nd);
checks.lottery_derivative=max(abs((Pp-Pm)*mu0/(2*step)-D*(dad.*mu0)),[],'all');
assert(checks.lottery_derivative<1e-7,'Asset lottery derivative check failed.');
save(fullfile(out,'household_consumption_irfs.mat'),'p','groups','baseline','change','irf',...
    'dc_policy','da_policy','checks');
Quarter=(0:H-1)';
data=table(Quarter,irf(:,1),irf(:,2),irf(:,3),100*s.irf.C(1:H)/s.ss.agg.C,...
    'VariableNames',{'Quarter','Debtors_pct','Low_assets_pct','High_assets_pct','Aggregate_pct'});
for g=1:3
    data.(sprintf('Cohort%d_baseline_C',g))=baseline(:,g);
    data.(sprintf('Cohort%d_change_C',g))=change(:,g);
end
writetable(data,fullfile(out,'household_consumption_irfs.csv'));
stats=table(string(groups.names)',100*mass',groups.mean_assets',groups.mean_efficiency',...
    baseline(1,:)',irf(1,:)',100*sum(change(1:4,:),1)'./sum(baseline(1:4,:),1)',...
    'VariableNames',{'Group','PopulationShare_pct','InitialMeanAssets','InitialMeanEfficiency',...
    'InitialMeanConsumption','ImpactResponse_pct','FirstYearResponse_pct'});
writetable(stats,fullfile(out,'household_group_statistics.csv'),'Encoding','UTF-8');

set(groot,'defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei',...
    'defaultAxesFontSize',12,'defaultTextFontSize',12);
f=figure('Color','w','Position',[80 80 1000 570]);
colors=[.10 .30 .65;.75 .20 .18;.12 .48 .30]; styles={'-','--','-.'};
for g=1:3
    plot(Quarter(1:20),irf(1:20,g),styles{g},'Color',colors(g,:),'LineWidth',2); hold on;
end
yline(0,':','Color',[.5 .5 .5],'HandleVisibility','off'); grid on; box off;
xlim([0 19]); xticks(0:5:19); xlabel('季度'); ylabel('消费相对无冲击路径的变化（%）');
title('货币宽松冲击：三类家庭的消费响应','FontWeight','normal');
legend(groups.names,'Location','northeast','Interpreter','none');
exportgraphics(f,fullfile(out,'household_consumption_irfs.png'),'Resolution',220);
savefig(f,fullfile(out,'household_consumption_irfs.fig')); close(f);
disp(stats); disp(checks);
end
