function KS_slide_figures
% 使用已保存的KS与RBC结果，重绘第五章课件中的对比图。
here=fileparts(mfilename('fullpath'));
s=load(fullfile(here,'results','KS_results.mat'));
out=fullfile(here,'figures');if ~isfolder(out),mkdir(out);end
blue=[.08 .30 .65]; red=[.78 .25 .15];
set(groot,'defaultAxesFontName','Microsoft YaHei', ...
    'defaultTextFontName','Microsoft YaHei');

% 样本外递归预测：给定相同的TFP实现路径，只在起点使用实际资本。
f=figure('Color','w','Position',[80 80 1400 740],'Visible','off');
tl=tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
n=250; years=(1:n)';
ax=nexttile(tl,[2 1]);
plot(years,100*(s.test.actual(1:n)/s.b.K-1),'-','Color',blue,'LineWidth',2.5);
hold on
plot(years,100*(s.test.recursive(1:n)/s.b.K-1),'--','Color',red,'LineWidth',2.3);
ylabel('资本偏离稳态（%）');
legend('KS模型','简单预测式','Location','northwest','Box','off','Orientation','horizontal');
format_axes(ax); xlim([1 n]); ax.XTickLabel=[];
ax=nexttile(tl);
plot(years,100*(s.test.recursive(1:n)-s.test.actual(1:n))/s.b.K,'Color',red,'LineWidth',2);
yline(0,':','Color',[.5 .5 .5]);
ylabel('预测误差（%）'); xlabel('样本外年份');
format_axes(ax); xlim([1 n]);
exportgraphics(f,fullfile(out,'ks_capital_prediction.png'),'Resolution',300);
savefig(f,fullfile(out,'ks_capital_prediction.fig')); close(f);

% 两模型各自稳态附近的响应；资本统一为期初资本，利率使用百分点。
f=figure('Color','w','Position',[80 80 1450 900],'Visible','off');
tl=tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
vars={'Y','C','I','K','w','r'};
names={'总产出','消费','投资','期初资本','真实工资','净真实利率'};
years=(0:s.p.H-1)';
for j=1:numel(vars)
    v=vars{j}; ks=s.irf.(v)(1:s.p.H); rb=s.ra.irf.(v)(1:s.p.H);
    if strcmp(v,'K')
        ks=[0;ks(1:end-1)]; rb=[0;rb(1:end-1)];
    end
    if strcmp(v,'r')
        ks=100*ks; rb=100*rb; unit='偏离稳态（百分点）';
    else
        if strcmp(v,'I'), steady=s.p.delta*s.b.K; else, steady=s.b.(v); end
        ks=100*ks/steady; rb=100*rb/s.ra.ss.(v); unit='偏离稳态（%）';
    end
    ax=nexttile(tl);
    hk=plot(years,ks,'-','Color',blue,'LineWidth',2.5); hold on
    hr=plot(years,rb,'--','Color',red,'LineWidth',2.3);
    yline(0,':','Color',[.5 .5 .5]);
    title(names{j},'FontWeight','normal'); ylabel(unit); xlabel('年');
    format_axes(ax); xlim([0 s.p.H-1]); xticks(0:20:60);
end
lg=legend([hk hr],{'KS模型','RBC模型'},'Orientation','horizontal','Box','off','FontSize',21);
lg.Layout.Tile='south';
exportgraphics(f,fullfile(out,'ks_tfp_irfs.png'),'Resolution',300);
savefig(f,fullfile(out,'ks_tfp_irfs.fig')); close(f);
fprintf('课件图像已保存至：%s\n',out);
fprintf('一步预测R2=%.9f；递归预测RMSE=%.6f%%；相对资本标准差=%.6f%%。\n', ...
    s.test.r2,s.test.rmse_recursive,100*s.test.relative_rmse);
end

function format_axes(ax)
set(ax,'FontSize',19,'LineWidth',.8,'Box','off','TickDir','out');
grid(ax,'off');
end
