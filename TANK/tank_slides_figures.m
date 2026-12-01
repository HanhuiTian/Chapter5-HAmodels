function tank_slides_figures(resultDir,figureDir)
% 根据既有IRF数据重绘第5章课件图像，无须重新求解模型。
% 输入 results，输出本模型 figures。
here=fileparts(mfilename('fullpath'));
if nargin<1,resultDir=fullfile(here,'results');end
if nargin<2,figureDir=fullfile(here,'figures');end
if ~isfolder(figureDir),mkdir(figureDir);end
shocks={'eT','ei'};
for j=1:numel(shocks)
    shock=shocks{j};tab=readtable(fullfile(resultDir,['irf_' shock '.csv']));
    tab=tab(tab.quarter<=30,:);compare=~strcmp(shock,'eT');
    draw_panel(tab,{'Y','N','w','Pi','R','realR'},...
        {'总产出与总消费','总劳动','真实工资','总通胀率','名义总利率','事前真实总利率'},...
        {'Y','N','w','Pi','R','realR'},2,3,compare,...
        fullfile(figureDir,['tank_' shock '_macro.png']));
    draw_panel(tab,{'CR','CH','NR','NH'},...
        {'R类家庭消费','HTM家庭消费','R类家庭劳动','HTM家庭劳动'},...
        {'C','C','N','N'},2,2,compare,...
        fullfile(figureDir,['tank_' shock '_households.png']));
end
fprintf('课件图像已更新：%s\n',figureDir);
end

function draw_panel(tab,fields,labels,rankFields,nrow,ncol,compare,filename)
fig=figure('Visible','off','Color','w','Position',[80 80 1260 700]);
tl=tiledlayout(fig,nrow,ncol,'TileSpacing','compact','Padding','compact');
blue=[.08 .38 .68];orange=[.85 .35 .12];
for k=1:numel(fields)
    ax=nexttile(tl);hold(ax,'on');
    y=tab.(['TANK_' fields{k}]);
    h1=plot(ax,tab.quarter,y,'Color',blue,'LineWidth',2.8);
    limits=[0;y];
    if compare
        yr=tab.(['RANK_' rankFields{k}]);
        h2=plot(ax,tab.quarter,yr,'--','Color',orange,'LineWidth',2.5);
        limits=[limits;yr];
    end
    yline(ax,0,':','Color',[.35 .35 .35],'LineWidth',.9,'HandleVisibility','off');
    xlim(ax,[0 30]);xticks(ax,0:10:30);
    span=max(limits)-min(limits);
    if span<1e-9,ylim(ax,[-.05 .05]);else,pad=.10*span;ylim(ax,[min(limits)-pad,max(limits)+pad]);end
    title(ax,labels{k},'FontName','Microsoft YaHei','FontWeight','normal','FontSize',18);
    xlabel(ax,'季度','FontName','Microsoft YaHei','FontSize',15);
    ylabel(ax,'偏离稳态（%）','FontName','Microsoft YaHei','FontSize',15);
    set(ax,'FontName','Microsoft YaHei','FontSize',14,'LineWidth',.8,...
        'Box','off','GridAlpha',.12,'TickDir','out');
    grid(ax,'on');
end
if compare
    lg=legend(ax,[h1 h2],{'TANK','RANK'},'Orientation','horizontal',...
        'FontName','Microsoft YaHei','FontSize',17,'Box','off');
    lg.Layout.Tile='south';
end
exportgraphics(fig,filename,'Resolution',300);
close(fig);
end
