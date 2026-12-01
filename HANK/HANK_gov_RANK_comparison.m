function HANK_gov_RANK_comparison
% Load the fixed-parameter HANK solution, solve matched RANK and draw IRFs.
% Both models receive the same one standard deviation expansionary shock.
here=fileparts(mfilename('fullpath')); out=fullfile(here,'results');
s=load(fullfile(out,'fixed_solution.mat'),'p','ss','irf'); p=s.p;
p.dynare_path=setup_dynare;
build=fullfile(here,'build_rank'); if ~isfolder(build), mkdir(build); end
copyfile(fullfile(here,'rank_government.mod'),fullfile(build,'rank_government.mod'));
old=pwd; cleanup=onCleanup(@()cd(old)); cd(build);
dynare rank_government.mod noclearall nolog;
M=evalin('base','M_'); opt=evalin('base','options_'); oo=evalin('base','oo_');
ra.p=p;
ra.p.beta=1/(1+p.rss);
ra.p.chi=p.A^(1+p.varphi)/(p.mu*p.Yss^(p.sigma+p.varphi));
for j=1:numel(M.param_names)
    v=M.param_names{j}; M.params(j)=ra.p.(v);
end
M.Sigma_e=p.sigma_i^2;
opt.order=1; opt.irf=p.T; opt.nograph=true; opt.noprint=true;
opt.nomoments=true; opt.nocorr=true;
[info,oo,opt,M]=stoch_simul(M,opt,oo,{});
assert(info(1)==0,'RANK solution failed.');
vars=fieldnames(s.irf);
for j=1:numel(vars)
    v=vars{j}; ra.irf.(v)=-oo.irfs.([v '_epsI'])(:);
    ra.ss.(v)=oo.dr.ys(strcmp(M.endo_names,v));
    assert(abs(ra.ss.(v)-s.ss.agg.(v))<1e-10,'Steady states differ.');
end
checks.resource=max(abs(ra.irf.Y-ra.irf.C));
checks.government=max(abs(ra.irf.Tr+p.B*ra.irf.r));
checks.euler=max(abs(-p.sigma*ra.irf.C(1:end-1)/p.Yss-...
    (ra.irf.r(2:end)/(1+p.rss)-p.sigma*ra.irf.C(2:end)/p.Yss)));
checks.eigenvalues=oo.dr.eigval;
assert(max([checks.resource checks.government checks.euler])<1e-9,'Accounting or Euler check failed.');
save(fullfile(out,'government_hank_vs_rank.mat'),'s','ra','checks');

set(groot,'defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei',...
    'defaultAxesFontSize',11,'defaultTextFontSize',11);
blue=[.10 .30 .65]; red=[.75 .20 .18]; H=20; t=(0:H-1)';
f=figure('Color','w','Position',[80 80 1200 670]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
vars={'Y','C','N','Pi','R','re'};
titles={'总产出','总消费','总有效劳动','通胀率','名义利率','事前真实利率'};
data=table(t,'VariableNames',{'Quarter'});
for j=1:numel(vars)
    v=vars{j}; nexttile;
    if j<=3
        scale=100/s.ss.agg.(v); lab='偏离稳态（%）';
    elseif strcmp(v,'Pi')
        scale=400; lab='偏离稳态（年化百分点）';
    else
        scale=400/(1+p.rss); lab='偏离稳态（年化百分点）';
    end
    plot(t,scale*s.irf.(v)(1:H),'-','Color',blue,'LineWidth',1.9); hold on;
    plot(t,scale*ra.irf.(v)(1:H),'--','Color',red,'LineWidth',1.9);
    yline(0,':','Color',[.5 .5 .5],'HandleVisibility','off'); grid on; box off;
    title(titles{j},'FontWeight','normal'); xlabel('季度'); ylabel(lab);
    xlim([0 H-1]); xticks(0:5:H-1);
    data.(['HANK_' v])=scale*s.irf.(v)(1:H);
    data.(['RANK_' v])=scale*ra.irf.(v)(1:H);
    if j==1
        lg=legend('政府债券 HANK（固定原参数）','匹配稳态的 RANK','Orientation','horizontal');
        lg.Layout.Tile='south';
    end
end
exportgraphics(f,fullfile(out,'government_hank_vs_rank.png'),'Resolution',220);
savefig(f,fullfile(out,'government_hank_vs_rank.fig')); close(f);
writetable(data,fullfile(out,'government_hank_vs_rank.csv'));
disp(data(1:4,:)); disp(checks);
fprintf('Matched RANK beta=%.9f, chi=%.9f.\n',ra.p.beta,ra.p.chi);
fprintf('Impact consumption: HANK %.4f%%, RANK %.4f%%, ratio %.4f.\n',...
    100*s.irf.C(1)/p.Yss,100*ra.irf.C(1)/p.Yss,s.irf.C(1)/ra.irf.C(1));
end
