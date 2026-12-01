function HA_figures(p,b,cases,out)
% 财富和消费的一维平稳分布。其余教学图由 plot_aiyagari_slide_results 绘制。
figdir=fullfile(fileparts(out),'figures');if ~isfolder(figdir),mkdir(figdir);end
set(groot,'defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei',...
    'defaultAxesFontSize',14,'defaultLineLineWidth',1.8);
f=figure('Visible','off','Color','w','Position',[80 80 1000 410]);
tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
nexttile;edges=linspace(0,1.15*b.asset_quantiles(4),51);
h=histmass(b.ad,sum(b.mu,1)',edges);
bar((edges(1:end-1)+edges(2:end))/2,100*h,1,'FaceColor',[.10 .32 .66],'EdgeColor','none');
xlabel('期初资产 a');ylabel('家庭比例（%）');title('财富平稳分布');grid on;box off;
nexttile;edges=linspace(0,1.15*b.consumption_quantiles(4),51);
h=histmass(b.c_distribution(:),b.mu(:),edges);
bar((edges(1:end-1)+edges(2:end))/2,100*h,1,'FaceColor',[.14 .53 .42],'EdgeColor','none');
xlabel('当期消费 c');ylabel('家庭比例（%）');title('消费平稳分布');grid on;box off;
exportgraphics(f,fullfile(figdir,'aiyagari_stationary_distributions.png'),'Resolution',300);
savefig(f,fullfile(figdir,'aiyagari_stationary_distributions.fig'));close(f);
end

function h=histmass(x,w,edges)
% 柱高为无条件概率质量；展示范围外的右尾仍完整保存在 CSV 中。
ix=discretize(x,edges);ok=~isnan(ix);
h=accumarray(ix(ok),w(ok),[numel(edges)-1,1]);
end
