function HA_main(mode)
% HA_main：重新求解全部情景；HA_main('figures')：使用已存结果重绘。
if nargin<1,mode='solve';end
here=fileparts(mfilename('fullpath'));addpath(here);
out=fullfile(here,'results');if ~isfolder(out),mkdir(out);end
if strcmpi(mode,'figures')
    load(fullfile(out,'HA_results.mat'),'p','baseline','cases','gridcheck');
else
    p=HA_parameters;[M,o]=HA_setup(p);
    clockStart=tic;baseline=HA_equilibrium(p,M,o,p.sigma_eta);
    save(fullfile(out,'baseline.mat'),'p','baseline');
    cases=cell(1,numel(p.risk_grid));cases{3}=baseline;
    for j=[2 1 4 5]
        if j<3,warm=cases{j+1};else,warm=cases{j-1};end
        cases{j}=HA_equilibrium(p,M,o,p.risk_grid(j),warm);
        save(fullfile(out,sprintf('risk_%02d.mat',j)),'p','cases');
    end
    % 将策略和分布网格均加密一倍，核查基准结果的数值稳定性。
    pf=p;pf.na=2*p.na;pf.nd=2*p.nd;
    gridcheck=HA_equilibrium(pf,M,o,p.sigma_eta,baseline);
    runtime=toc(clockStart);version_info=struct('MATLAB',version,'Dynare',dynare_version);
    save(fullfile(out,'HA_results.mat'),'p','baseline','cases','gridcheck','runtime','version_info');
end
% 使用同一统计口径核验所有已存情景，重绘时也重新计算分布统计。
baseline=HA_statistics(baseline,p);
for j=1:numel(cases),cases{j}=HA_statistics(cases{j},p);end
pf=p;pf.na=numel(gridcheck.a);pf.nd=numel(gridcheck.ad);
gridcheck=HA_statistics(gridcheck,pf);
save(fullfile(out,'HA_results.mat'),'baseline','cases','gridcheck','-append');
HA_export(p,baseline,cases,gridcheck,out);
HA_figures(p,baseline,cases,out);
fprintf('结果已保存：%s\n',out);
end
