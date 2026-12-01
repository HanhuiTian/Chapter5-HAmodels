function HANK_gov_main(mode)
% 固定偏好参数，求解政府债券净供给为 B 的 HANK 模型。
% HANK_gov_main('figures') redraws saved results. 'check' adds accuracy tests.
if nargin<1, mode='solve'; end
cases={'fixed'};
here=fileparts(mfilename('fullpath')); addpath(here);
out=fullfile(here,'results'); if ~isfolder(out), mkdir(out); end
base=load(fullfile(here,'reference_results','fixed_solution.mat'),'ss');
if ~strcmpi(mode,'figures')
    timer=tic;
    for k=1:numel(cases)
        name=cases{k}; p=HANK_parameters;
        [p,h,dr,M,opt]=HANK_gov_solve(p,base.ss,name);
        [irf,decomp,checks,stats]=measure(p,h,dr);
        if strcmpi(mode,'check')
            longer=opt.heterogeneity.solve; longer.truncation_horizon=450;
            dl=heterogeneity.solve(M,longer,h);
            [il,dc]=measure(p,h,dl);
            checks.horizon=max(abs(il.C(1:p.H)-irf.C(1:p.H)));
            checks.decomposition_horizon=max(abs(dc.direct(1:p.H)-decomp.direct(1:p.H)));
            fine=p; fine.na=240; fine.nd=2400;
            [pf,hf,df]=HANK_gov_solve(fine,h.steady_state,name);
            [fi,fd,fc,fs]=measure(pf,hf,df);
            checks.grid=max(abs(fi.C(1:p.H)-irf.C(1:p.H)));
            checks.decomposition_grid=max(abs(fd.direct(1:p.H)-decomp.direct(1:p.H)));
            checks.share_grid=max(abs([fs.direct_impact-stats.direct_impact,fs.direct_year-stats.direct_year]));
            fine_result=struct('p',pf,'ss',hf.steady_state,'irf',fi,'decomp',fd,'checks',fc,'stats',fs);
            save(fullfile(out,[name '_accuracy.mat']),'-struct','fine_result');
            assert(checks.horizon<1e-7 && checks.grid<1e-5 && checks.share_grid<.005,...
                'Increase numerical resolution.');
        end
        result=struct('p',p,'ss',h.steady_state,'irf',irf,'decomp',decomp,'checks',checks,'stats',stats);
        result.dr=struct('G',dr.G,'J_ha',dr.J_ha);
        save(fullfile(out,[name '_solution.mat']),'-struct','result','-v7.3');
        disp(stats); disp(checks);
    end
    fprintf('All experiments completed in %.1f seconds.\n',toc(timer));
end
end

function [irf,decomp,checks,stats]=measure(p,h,dr)
ss=h.steady_state;
names={'Y','C','N','w','Div','Tr','Pi','R','r','re','z'};
for j=1:numel(names)
    v=names{j}; irf.(v)=-p.sigma_i*dr.G.(v).epsI(:,1);
end
J=dr.J_ha.SUM_c;
decomp.direct=J.r*irf.r;
decomp.wage=J.w*irf.w;
decomp.dividend=J.Div*irf.Div;
decomp.transfer=J.Tr*irf.Tr;
decomp.indirect=decomp.wage+decomp.dividend+decomp.transfer;
decomp.initial_revaluation=J.r(:,1)*irf.r(1);
checks.decomposition=max(abs(irf.C-decomp.direct-decomp.indirect));
checks.resource=max(abs(irf.Y-irf.C));
checks.government=max(abs(irf.Tr+p.B*irf.r));
checks.equal_income_jacobians=max(abs(J.Div-J.Tr),[],'all');
checks.steady=max(abs(h.mat.F(:)));
checks.mean_assets=sum(ss.d.hist,1)*ss.d.grids.a;
checks.top_mass=sum(ss.d.hist(:,end));
checks.tail=max(abs(irf.C(end-20:end)));
assert(checks.decomposition<1e-8 && checks.resource<1e-7 && checks.government<1e-10,...
    'Dynamic accounting check failed.');
assert(abs(checks.mean_assets-p.B)<1e-6 && checks.top_mass<1e-7 && checks.steady<1e-7,...
    'Steady state check failed.');
ad=ss.d.grids.a; hist=ss.d.hist;
ap=interp1(ss.pol.grids.a,ss.pol.values.a',ad)';
stats.borrowers=sum(hist(:,ad<0),'all');
stats.binding=sum(hist(ap<=-p.bbar+1e-7));
stats.gross_assets=sum(hist,1)*max(ad,0);
stats.gross_debt=-sum(hist,1)*min(ad,0);
stats.mpc=J.Tr(1,1);
stats.debt_annual_gdp=p.B/(4*ss.agg.Y);
stats.direct_impact=decomp.direct(1)/irf.C(1);
stats.indirect_impact=decomp.indirect(1)/irf.C(1);
stats.direct_year=sum(decomp.direct(1:4))/sum(irf.C(1:4));
stats.indirect_year=sum(decomp.indirect(1:4))/sum(irf.C(1:4));
end
