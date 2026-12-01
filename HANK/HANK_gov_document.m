function HANK_gov_document(mode)
% Reproduce the three experiments in hank_lecture_note.pdf.
% Default: use the saved HANK solutions. 'solve': recompute fixed preferences
% on both baseline and fine grids, then regenerate all results and TeX inputs.
if nargin<1, mode='saved'; end
here=fileparts(mfilename('fullpath')); addpath(here);
out=fullfile(here,'results');
if strcmpi(mode,'solve')
    HANK_gov_main('check');
else
    assert(any(strcmpi(mode,{'saved','figures'})),'Use figures, saved or solve.');
end
if ~strcmpi(mode,'figures')
    HANK_gov_RANK_comparison;
    HANK_gov_household_IRFs;
    HANK_gov_wealth_gini;
    HANK_gov_consumption_gini;
end

s=load(fullfile(out,'fixed_solution.mat'));
rank=load(fullfile(out,'government_hank_vs_rank.mat'));
cohort=load(fullfile(out,'household_consumption_irfs.mat'));
wealth=load(fullfile(out,'wealth_gini_irf.mat'));
consumption=load(fullfile(out,'consumption_gini_irf.mat'));
p=s.p; a=s.ss.agg;

tables=fullfile(out,'tables');if ~isfolder(tables),mkdir(tables);end

% Numbers and table rows are generated from the same solutions as the figures.
fid=fopen(fullfile(tables,'gov_numbers.tex'),'w','n','UTF-8');
macro(fid,'BetaH',p.beta,6); macro(fid,'ChiH',p.chi,6);
macro(fid,'BetaR',rank.ra.p.beta,6); macro(fid,'ChiR',rank.ra.p.chi,6);
macro(fid,'OutputSteady',a.Y,5); macro(fid,'RealRate',100*a.r,3);
macro(fid,'ImpactH',100*s.irf.C(1)/a.C,3);
macro(fid,'ImpactR',100*rank.ra.irf.C(1)/a.C,3);
macro(fid,'Borrowers',100*s.stats.borrowers,2);
macro(fid,'Binding',100*s.stats.binding,2);
macro(fid,'AssetGini',wealth.baseline.steady_gini,5);
macro(fid,'ConsumptionGini',consumption.baseline.steady_gini,5);
[v,t]=min(wealth.baseline.gini_change);
macro(fid,'WealthGiniDrop',-100*v,3); macro(fid,'WealthGiniQuarter',t-1,0);
macro(fid,'WealthGiniLow',wealth.baseline.steady_gini+v,5);
[v,t]=min(consumption.baseline.gini_change);
macro(fid,'ConsumptionGiniDrop',-100*v,3); macro(fid,'ConsumptionGiniQuarter',t-1,0);
macro(fid,'ConsumptionGiniLow',consumption.baseline.steady_gini+v,5);
fclose(fid);

fid=fopen(fullfile(tables,'gov_steady_rows.tex'),'w','n','UTF-8');
fprintf(fid,'贴现因子$\\beta$ & %.6f & %.6f \\\\\n',p.beta,rank.ra.p.beta);
fprintf(fid,'劳动负效用权重$\\chi$ & %.6f & %.6f \\\\\n',p.chi,rank.ra.p.chi);
fprintf(fid,'产出、消费、有效劳动$Y=C=N$ & %.5f & %.5f \\\\\n',a.Y,a.Y);
fprintf(fid,'真实工资$w$ & %.5f & %.5f \\\\\n',a.w,a.w);
fprintf(fid,'企业分红$d$ & %.5f & %.5f \\\\\n',a.Div,a.Div);
fprintf(fid,'季度真实净利率$r$（\\%%） & %.3f & %.3f \\\\\n',100*a.r,100*a.r);
fprintf(fid,'每户净转移$\\tau$ & %.5f & %.5f \\\\\n',a.Tr,a.Tr);
fprintf(fid,'政府债券真实净供给$B$ & %.3f & %.3f \\\\\n',p.B,p.B);
fprintf(fid,'正净资产加总 & %.5f & %.5f \\\\\n',s.stats.gross_assets,p.B);
fprintf(fid,'家庭债务加总（绝对值） & %.5f & 0 \\\\\n',s.stats.gross_debt);
fprintf(fid,'净负债家庭占比（\\%%） & %.2f & 0 \\\\\n',100*s.stats.borrowers);
fprintf(fid,'借款约束绑定家庭占比（\\%%） & %.2f & 0 \\\\\n',100*s.stats.binding);
fprintf(fid,'净资产基尼系数 & %.5f & 0 \\\\\n',wealth.baseline.steady_gini);
fprintf(fid,'消费基尼系数 & %.5f & 0 \\\\\n',consumption.baseline.steady_gini);
fclose(fid);

fid=fopen(fullfile(tables,'gov_household_rows.tex'),'w','n','UTF-8');
names={'净负债家庭','低资产家庭','高资产家庭'};
for j=1:3
    fprintf(fid,'%s & %.2f & %.3f & %.3f & %.3f \\\\\n',names{j},...
        100*cohort.groups.mass(j),cohort.groups.mean_assets(j),...
        cohort.groups.initial_consumption(j),cohort.irf(1,j));
end
fclose(fid);

fid=fopen(fullfile(tables,'gov_checks_rows.tex'),'w','n','UTF-8');
errorrow(fid,'HANK产品市场出清误差',s.checks.resource);
errorrow(fid,'政府预算约束误差',s.checks.government);
errorrow(fid,'分组消费加总误差',cohort.checks.irf_aggregation);
errorrow(fid,'消费基尼计算中的总消费加总误差',consumption.baseline.checks.consumption_aggregation);
errorrow(fid,'状态分布总质量变化误差',consumption.baseline.checks.mass);
errorrow(fid,'平均净资产变化误差',wealth.baseline.checks.mean_assets);
errorrow(fid,'加密网格：净资产基尼IRF最大差异',wealth.grid_check.max_response_difference);
errorrow(fid,'加密网格：消费基尼IRF最大差异',consumption.grid_check.max_response_difference);
fclose(fid);
fprintf('\nAll three experiments and lecture inputs updated. \n');
end

function macro(fid,name,value,digits)
fprintf(fid,'\\newcommand{\\%s}{%.*f}\n',name,digits,value);
end

function errorrow(fid,name,value)
if value==0
    fprintf(fid,'%s & $0$ \\\\\n',name);
else
    exponent=floor(log10(abs(value)));
    fprintf(fid,'%s & $%.2f\\times10^{%d}$ \\\\\n',name,value/10^exponent,exponent);
end
end
