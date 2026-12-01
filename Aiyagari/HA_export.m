function HA_export(p,b,cases,g,out)
% 保存可直接核对的CSV，以及模型文档使用的LaTeX表格和数值。
tab=fullfile(out,'tables');if ~isfolder(tab),mkdir(tab);end
names={'r','w','K','Y','C','I','L','mean_mpc','borrowing_share','zero_asset_share',...
    'gini_a','gini_c','top10_share','market_error','resource_error',...
    'transition_error','budget_error','euler_error','euler_weighted_error','constraint_error','top_grid_mass'};
values=cellfun(@(x)b.(x),names)';
writetable(table(names',values,'VariableNames',{'Statistic','Value'}),fullfile(out,'baseline.csv'));
n=numel(cases);v=zeros(n,10);
for k=1:n
    s=cases{k};v(k,:)=[s.sigma_eta,s.sigma_z,s.r,s.K,s.C,s.gini_a,s.gini_c,...
        s.zero_asset_share,s.top10_share,s.mean_mpc];
end
writetable(array2table(v,'VariableNames',{'sigma_eta','sigma_z','r','K','C',...
    'gini_a','gini_c','zero_asset_share','top10_share','mean_mpc'}),fullfile(out,'risk_comparison.csv'));
writematrix([b.a,b.c',b.ap'],fullfile(out,'decision_rules.csv'));
writematrix([b.a_mid,b.mpc'],fullfile(out,'mpc.csv'));
writematrix([b.ad,sum(b.mu,1)'],fullfile(out,'wealth_distribution.csv'));
writematrix([b.c_distribution(:),b.mu(:)],fullfile(out,'consumption_distribution.csv'));

f=fopen(fullfile(tab,'aggregates.tex'),'w','n','UTF-8');
fprintf(f,'净真实利率 $r$ & %.3f\\%% & 真实工资 $w$ & %.3f \\\\\n',100*b.r,b.w);
fprintf(f,'资本（财富） $K$ & %.3f & 总产出 $Y$ & %.3f \\\\\n',b.K,b.Y);
fprintf(f,'总消费 $C$ & %.3f & 总投资 $I$ & %.3f \\\\\n',b.C,b.I);
fprintf(f,'有效劳动 $L$ & %.3f & 资本产出比 $K/Y$ & %.3f \\\\\n',b.L,b.K/b.Y);
fprintf(f,'财富基尼系数 & %.3f & 消费基尼系数 & %.3f \\\\\n',b.gini_a,b.gini_c);
fprintf(f,'零资产家庭占比 & %.2f\\%% & 财富最高10\\%%家庭的财富占比 & %.2f\\%% \\\\\n',100*b.zero_asset_share,100*b.top10_share);
fprintf(f,'受约束家庭占比 & %.2f\\%% & 平均一年期MPC & %.3f \\\\\n',100*b.borrowing_share,b.mean_mpc);
fclose(f);

f=fopen(fullfile(tab,'risk.tex'),'w','n','UTF-8');
for k=1:n
    s=cases{k};fprintf(f,'%.2f & %.3f & %.3f & %.3f & %.3f & %.2f & %.3f \\\\\n',...
        s.sigma_eta,100*s.r,s.K,s.C,s.gini_a,100*s.zero_asset_share,s.mean_mpc);
end
fclose(f);

f=fopen(fullfile(tab,'checks.tex'),'w','n','UTF-8');
checknames={'资本市场相对残差','总资源约束相对残差','分布不动点残差（总绝对误差）',...
    '家庭预算最大绝对残差','细分布网格上的Euler相对残差最大值','分布加权Euler相对残差绝对值',...
    '资产网格上界概率质量','加密网格后利率变化（百分点）','加密网格后资本相对变化'};
checkvalues=[b.market_error,b.resource_error,b.transition_error,b.budget_error,b.euler_error,...
    b.euler_weighted_error,b.top_grid_mass,100*(g.r-b.r),(g.K-b.K)/b.K];
for j=1:numel(checknames)
    fprintf(f,'%s & $%s$ \\\\\n',checknames{j},texnum(checkvalues(j)));
end
fclose(f);

f=fopen(fullfile(tab,'numbers.tex'),'w','n','UTF-8');
fprintf(f,'\\newcommand{\\EqRate}{%.3f}\\newcommand{\\RaRate}{%.3f}\n',100*b.r,100*(1/p.beta-1));
fprintf(f,'\\newcommand{\\EqCapital}{%.3f}\\newcommand{\\EqMPC}{%.3f}\n',b.K,b.mean_mpc);
fprintf(f,'\\newcommand{\\LowRate}{%.3f}\\newcommand{\\HighRate}{%.3f}\n',100*cases{1}.r,100*cases{end}.r);
fprintf(f,'\\newcommand{\\LowCapital}{%.3f}\\newcommand{\\HighCapital}{%.3f}\n',cases{1}.K,cases{end}.K);
fprintf(f,'\\newcommand{\\LowGini}{%.3f}\\newcommand{\\HighGini}{%.3f}\n',cases{1}.gini_a,cases{end}.gini_a);
fclose(f);
end

function t=texnum(x)
if x==0,t='0';return;end
exponent=floor(log10(abs(x)));
t=sprintf('%.2f\\times10^{%d}',x/10^exponent,exponent);
end
