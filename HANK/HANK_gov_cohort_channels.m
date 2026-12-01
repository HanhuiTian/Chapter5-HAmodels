function HANK_gov_cohort_channels
% Split fixed initial cohorts' consumption responses by household input.
% Each component changes one input along its GE path and evolves its distribution.
here=fileparts(mfilename('fullpath')); out=fullfile(here,'results');
s=load(fullfile(out,'fixed_solution.mat'),'p','ss','irf','decomp'); p=s.p;
p.dynare_path=setup_dynare;
build=fullfile(here,'build_cohort_channels'); if ~isfolder(build), mkdir(build); end
copyfile(fullfile(here,'hank_government.mod'),fullfile(build,'hank_government.mod'));
old=pwd; cleanup=onCleanup(@()cd(old)); cd(build);
dynare hank_government.mod noclearall nolog;
M=evalin('base','M_'); opt=evalin('base','options_');
for k=1:numel(M.param_names)
    v=M.param_names{k}; M.params(k)=p.(v);
end
[~,h]=evalc('heterogeneity.load_steady_state(M,opt.heterogeneity,struct(),s.ss)');
mat=h.mat; dim=h.sizes; ix=h.indices; hh=M.heterogeneity;
assert(dim.N_Y.lag==0 && dim.N_Y.lead==0 && dim.N_Y.exo==0);
H=40; T=numel(s.irf.C); nv=hh.endo_nbr; np=dim.N_sp;
ic=find(strcmp(hh.endo_names,'c')); ia=hh.state_var;
channels={'r','w','Div','Tr'}; K=numel(channels);

cur=nv+(1:nv); fut=2*nv+(1:nv);
Ex=compute_expected_dx(mat.pol.x_bar,mat.pol.ind,mat.pol.w,...
    mat.pol.inv_h,mat.Mu,mat.pol.dims);
F=mat.dF(:,cur,:);
F(:,ia,:)=F(:,ia,:)+pagemtimes(mat.dF(:,fut,:),Ex);
L=-pagemldivide(F,cat(2,mat.dF(:,fut,:),mat.dF(:,ix.Y.ind_in_dF,:)));
future=L(:,1:nv,:); current=L(:,nv+1:end,:);
dc=zeros(H,dim.N_om,K); da=dc;
for ch=1:K
    inputs=zeros(dim.N_Y.all,T);
    k=find(strcmp(ix.Y.names.current,channels{ch}));
    inputs(k,:)=s.irf.(channels{ch}); next=zeros(nv,np);
    for t=T:-1:1
        expected=reshape(next*mat.pol.Phi_e,nv,1,np);
        rhs=pagemtimes(future,expected)+pagemtimes(current,inputs(:,t));
        rhs=reshape(rhs,nv,np); now=zeros(nv,np);
        now(:,mat.pol.P)=(rhs(:,mat.pol.Q)/mat.pol.U)/mat.pol.L;
        if t<=H
            values=now*mat.d.Phi; dc(t,:,ch)=values(ic,:); da(t,:,ch)=values(ia,:);
        end
        next=now;
    end
end

nd=dim.N_om; ne=dim.N_e;
[ii,jj,vv]=compute_Phi_tilde_e(mat.d.ind,mat.d.w,mat.d.dims,mat.Mu);
P=sparse(ii,jj,vv,nd,nd);
col=(1:nd)'; eindex=mod(col-1,ne)+1; low=double(mat.d.ind(:,1));
D=sparse(nd,nd);
for j=1:ne
    rows=j+ne*(low-1); prob=mat.Mu(eindex,j); slope=prob.*mat.d.inv_h(:,1);
    D=D+sparse([rows;rows+ne],[col;col],[-slope;slope],nd,nd);
end

a=repelem(s.ss.d.grids.a,ne);
mu0=mat.d.hist.*[a<0,a>=0 & a<=p.B,a>p.B]; mass=sum(mu0,1);
groups.names={'净负债家庭','低资产家庭','高资产家庭'};
groups.threshold=p.B; groups.mass=mass;
mu=mu0; dmu=zeros(nd,3,K); cbar=mat.d.x_bar(ic,:);
baseline=zeros(H,3); change=zeros(H,3,K); mass_error=0;
for t=1:H
    baseline(t,:)=(cbar*mu)./mass;
    for ch=1:K
        change(t,:,ch)=(dc(t,:,ch)*mu+cbar*dmu(:,:,ch))./mass;
        dmu(:,:,ch)=P*dmu(:,:,ch)+D*(da(t,:,ch)'.*mu);
    end
    mu=P*mu;
    mass_error=max(mass_error,max(abs(sum(dmu,1)),[],'all'));
end
irf=100*change./baseline;
checks.cohort_mass=mass_error;
checks.irf_aggregation=max(abs(sum(change,3)*mass'-s.irf.C(1:H)));
original=load(fullfile(out,'household_consumption_irfs.mat'),'change');
checks.cohort_additivity=max(abs(sum(change,3)-original.change),[],'all');
decomp_names={'direct','wage','dividend','transfer'};
for ch=1:K
    checks.channel_aggregation(ch)=max(abs(change(:,:,ch)*mass'-s.decomp.(decomp_names{ch})(1:H)));
end
assert(checks.cohort_mass<1e-10 && checks.irf_aggregation<1e-8 && ...
    checks.cohort_additivity<1e-8 && max(checks.channel_aggregation)<1e-8);
save(fullfile(out,'household_consumption_channels.mat'),'p','groups','channels','baseline','change','irf','checks');
Quarter=(0:H-1)'; data=table(Quarter);
for g=1:3
    for ch=1:K
        data.(sprintf('Group%d_%s_pct',g,channels{ch}))=irf(:,g,ch);
    end
end
writetable(data,fullfile(out,'household_consumption_channels.csv'));
disp(squeeze(irf(1,:,:))); disp(checks);
end
