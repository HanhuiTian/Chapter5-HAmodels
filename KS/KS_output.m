function KS_output(p,b,irf,ra,t,checks,out)
% 导出两项实验的数值；预测检验区分一步预测与样本外递归预测。
vars={'Y','C','I','K','w','r'}; gaps=zeros(6,1);
data=table((0:p.H-1)','VariableNames',{'Year'});
for j=1:6
    v=vars{j}; ks=irf.(v)(1:p.H); rb=ra.irf.(v)(1:p.H);
    if strcmp(v,'K'),ks=[0;ks(1:end-1)];rb=[0;rb(1:end-1)];end
    if strcmp(v,'r')
        ks=100*ks;rb=100*rb;
    else
        if strcmp(v,'I'),ss=p.delta*b.K;else,ss=b.(v);end
        ks=100*ks/ss;rb=100*rb/ra.ss.(v);
    end
    data.(['KS_' v])=ks;data.(['RBC_' v])=rb;
    gaps(j)=max(abs(ks-rb));
end
writetable(data,fullfile(out,'tfp_irfs.csv'));
writetable(table(string(vars'),gaps,'VariableNames',{'Variable','MaxGap'}),...
    fullfile(out,'irf_comparison.csv'));
data=table((1:numel(t.actual))',t.actual(:),t.recursive(:),...
    'VariableNames',{'Year','K_actual','K_recursive'});
writetable(data,fullfile(out,'capital_prediction.csv'));
names={'r','w','K','Y','C','I'};
ks=[b.r,b.w,b.K,b.Y,b.C,p.delta*b.K]';
rb=cellfun(@(v)ra.ss.(v),names)';
writetable(table(string(names'),ks,rb,'VariableNames',{'Variable','KS','RBC'}),...
    fullfile(out,'steady_states.csv'));
names={'Constant','LogK','LogA','OneStepR2','RecursiveRMSE_pct',...
    'RelativeRMSE_pct','CapitalStd_pct','SteadyError','HorizonError','ResourceError'};
values=[t.coef(:);t.r2;t.rmse_recursive;100*t.relative_rmse;t.std_capital;...
    checks.steady;checks.horizon;checks.resource];
writetable(table(string(names'),values,'VariableNames',{'Statistic','Value'}),...
    fullfile(out,'prediction_statistics.csv'));
disp(table(string(names'),values));
end
