function HANK_gov_slides
% Recreate the HANK slides from the government-bond, fixed-parameter solution.
% Run HANK_gov_document first if the saved experiment files are absent.
here=fileparts(mfilename('fullpath')); addpath(here);
out=fullfile(here,'results');
figs=fullfile(here,'figures');if ~isfolder(figs),mkdir(figs);end
s=load(fullfile(out,'government_hank_vs_rank.mat'));
hh=load(fullfile(out,'household_consumption_irfs.mat'));
ch=load(fullfile(out,'household_consumption_channels.mat'));
wealth=load(fullfile(out,'wealth_gini_irf.mat'));
cons=load(fullfile(out,'consumption_gini_irf.mat'));
set(groot,'defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei',...
    'defaultAxesFontSize',13,'defaultTextFontSize',13);
blue=[.10 .30 .65]; red=[.75 .20 .18]; green=[.12 .48 .30];
t=(0:19)';

f=figure('Visible','off','Color','w','Position',[80 80 1200 720]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
vars={'Y','C','N','Pi','R','re'};
titles={'总产出','总消费','总有效劳动','通胀率','名义利率','事前真实利率'};
for j=1:6
    nexttile; v=vars{j};
    if j<=3
        scale=100/s.s.ss.agg.(v); lab='偏离稳态（%）';
    elseif j==4
        scale=400; lab='变化（年化百分点）';
    else
        scale=400/(1+s.s.p.rss); lab='变化（年化百分点）';
    end
    plot(t,scale*s.s.irf.(v)(1:20),'Color',blue,'LineWidth',2); hold on;
    plot(t,scale*s.ra.irf.(v)(1:20),'--','Color',red,'LineWidth',2);
    yline(0,':','Color',[.5 .5 .5],'HandleVisibility','off'); grid on; box off;
    title(titles{j},'FontWeight','normal'); xlabel('季度'); ylabel(lab);
    xlim([0 19]); xticks(0:5:19);
    if j==1
        lg=legend('HANK','RANK','Orientation','horizontal'); lg.Layout.Tile='south';
    end
end
saveplot(f,figs,'hank_aggregate_irfs');

f=figure('Visible','off','Color','w','Position',[80 80 1100 600]);
colors=[blue;red;green]; styles={'-','--','-.'};
for j=1:3
    plot(t,hh.irf(1:20,j),styles{j},'Color',colors(j,:),'LineWidth',2); hold on;
end
yline(0,':','Color',[.5 .5 .5],'HandleVisibility','off'); grid on; box off;
xlim([0 19]); xticks(0:5:19); xlabel('季度'); ylabel('消费相对无冲击路径的变化（%）');
legend('净负债家庭（b<0）','低资产家庭（0≤b≤1）','高资产家庭（b>1）',...
    'Location','northeast','Interpreter','none');
saveplot(f,figs,'hank_household_irfs');

f=figure('Visible','off','Color','w','Position',[80 80 1100 440]);
impact=squeeze(ch.irf(1,:,:));
parts=[impact(:,1),sum(impact(:,2:4),2)];
bars=bar(1:3,parts,'stacked','BarWidth',.5); hold on;
bars(1).FaceColor=blue; bars(2).FaceColor=[.90 .55 .20];
totals=plot(1:3,sum(parts,2),'kd','MarkerFaceColor','k','MarkerSize',7,'LineStyle','none');
yline(0,':','HandleVisibility','off'); box off; grid on;
xticks(1:3); xticklabels({'净负债家庭','低资产家庭','高资产家庭'});
ylabel('当期消费响应贡献（%）'); ylim([0 .72]);
legend([bars totals],{'真实利率渠道','工资、分红及净转移渠道','总响应'},...
    'Location','northoutside','Orientation','horizontal');
saveplot(f,figs,'hank_household_channels');
writetable(array2table([parts,sum(parts,2)],'VariableNames',...
    {'RealReturnChannel_pct','IncomeChannel_pct','Total_pct'}),fullfile(out,'slides_cohort_impact_channels.csv'));

f=figure('Visible','off','Color','w','Position',[80 80 1120 540]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
series={wealth.baseline,cons.baseline}; titles={'净资产基尼系数','消费基尼系数'};
for j=1:2
    nexttile; v=series{j}; use=v.quarter<40;
    plot(v.quarter(use),100*v.gini_change(use),'Color',blue,'LineWidth',2);
    hold on; yline(0,':','Color',[.5 .5 .5]); grid on; box off;
    xlim([0 39]); xticks(0:10:39); xlabel('季度'); ylabel('偏离稳态（基尼点）');
    title(titles{j},'FontWeight','normal');
end
saveplot(f,figs,'hank_gini_irfs');
end

function saveplot(f,folder,name)
for ax=findall(f,'Type','Axes')'
    ax.Toolbar.Visible='off';
end
drawnow;
exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',240);
savefig(f,fullfile(folder,[name '.fig'])); close(f);
end
