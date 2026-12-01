function plot_aiyagari_slide_results
% 用已有平稳均衡结果绘制教学图，不改动模型及求解结果。
here=fileparts(mfilename('fullpath'));
s=load(fullfile(here,'results','HA_results.mat'));
here=fullfile(here,'figures');if ~isfolder(here),mkdir(here);end
b=s.baseline;p=s.p;cases=s.cases;
set(groot,'defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei',...
    'defaultAxesFontSize',17,'defaultLineLineWidth',2.2);
colors=[.10 .32 .66;.85 .36 .12;.14 .53 .42];

% 对原1600点分布加总分箱，末箱收纳全部右尾，总质量保持为1。
wealth_edges=[0:1.5:36 Inf];consumption_edges=[0:.15:3.3 Inf];
wealth_mass=zeros(p.ne,numel(wealth_edges)-1);
consumption_mass=zeros(p.ne,numel(consumption_edges)-1);
for j=1:p.ne
    wealth_mass(j,:)=histmass(b.ad,b.mu(j,:)',wealth_edges);
    consumption_mass(j,:)=histmass(b.c_distribution(j,:)',b.mu(j,:)',consumption_edges);
end
assert(abs(sum(wealth_mass,'all')-1)<1e-10 && abs(sum(consumption_mass,'all')-1)<1e-10);
draw_distribution(wealth_mass,b.e,wealth_edges,'期初资产 a（区间）',colors(1,:),here,'aiyagari_wealth_3d');
draw_distribution(consumption_mass,b.e,consumption_edges,'消费 c（区间）',colors(3,:),here,'aiyagari_consumption_3d');
fprintf('Right-tail mass: wealth %.5f%%; consumption %.5f%%\n',...
    100*sum(wealth_mass(:,end)),100*sum(consumption_mass(:,end)));

sel=[2 4 6];lab=compose('劳动效率 e = %.2f',b.e(sel));
f=canvas;axes('Position',[.12 .16 .82 .78]);hold on;
for k=1:3,plot(b.a,b.c(sel(k),:),'Color',colors(k,:));end
xlim([0 30]);xlabel('期初资产 a');ylabel('消费 c(a,e)');grid on;box off;
legend(lab,'Location','northwest','Box','off','FontSize',16);finish(f,here,'aiyagari_consumption_policy');

f=canvas;axes('Position',[.12 .16 .82 .78]);hold on;
for k=1:3,stairs(b.a,[b.mpc(sel(k),:) b.mpc(sel(k),end)],'Color',colors(k,:),'LineWidth',2.2);end
xlim([0 15]);ylim([0 1.03]);xlabel('期初资产 a');ylabel('一年期边际消费倾向');grid on;box off;
legend(lab,'Location','northeast','Box','off','FontSize',16);finish(f,here,'aiyagari_mpc');

f=canvas;tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;plot(p.risk_grid,cellfun(@(x)100*x.r,cases),'o-','Color',colors(1,:),'MarkerFaceColor',colors(1,:));hold on;
yline(100*(1/p.beta-1),'--','Color',[.5 .5 .5]);
xlabel('创新标准差 \sigma_\eta');ylabel('年净真实利率（%）');ylim([.8 4.5]);grid on;box off;
legend('Aiyagari模型','无个体风险基准','Location','southwest','FontSize',13,'Box','off');
nexttile;plot(p.risk_grid,cellfun(@(x)x.K,cases),'o-','Color',colors(2,:),'MarkerFaceColor',colors(2,:));
xlabel('创新标准差 \sigma_\eta');ylabel('资本 K（人均财富）');grid on;box off;
finish(f,here,'aiyagari_risk_aggregates');

end

function f=canvas
f=figure('Visible','off','Color','w','Position',[80 80 1200 620]);
end
function finish(f,here,name)
exportgraphics(f,fullfile(here,[name '.png']),'Resolution',250);
savefig(f,fullfile(here,[name '.fig']));close(f);
end
function mass=histmass(x,w,edges)
ix=discretize(x,edges);assert(all(~isnan(ix)),'存在未计入的观测。');
mass=accumarray(ix,w,[numel(edges)-1 1])';
end
function draw_distribution(mass,e,edges,xname,color,here,name)
f=canvas;ax=axes(f,'Position',[.08 .22 .83 .70]);hold(ax,'on');
[ne,nb]=size(mass);V=zeros(8*ne*nb,3);F=zeros(6*ne*nb,4);C=zeros(6*ne*nb,3);
faces=[1 2 3 4;1 2 6 5;2 3 7 6;3 4 8 7;4 1 5 8;5 6 7 8];
for m=1:nb
    for j=1:ne
        k=(m-1)*ne+j;z=100*mass(j,m);x0=m-.39;x1=m+.39;y0=j-.32;y1=j+.32;
        V((k-1)*8+(1:8),:)=[x0 y0 0;x1 y0 0;x1 y1 0;x0 y1 0;x0 y0 z;x1 y0 z;x1 y1 z;x0 y1 z];
        F((k-1)*6+(1:6),:)=faces+(k-1)*8;C((k-1)*6+(1:6),:)=[.7;.85;.7;.85;.7;1]*color;
    end
end
patch(ax,'Vertices',V,'Faces',F,'FaceVertexCData',C,'FaceColor','flat',...
    'EdgeColor',.65+.35*color,'LineWidth',.25);
ticks=unique(round(linspace(1,nb,4)));labels=cell(size(ticks));
for k=1:numel(ticks)
    m=ticks(k);
    if m==nb,labels{k}=sprintf('≥%g',edges(m));else,labels{k}=sprintf('%g–%g',edges(m),edges(m+1));end
end
set(ax,'XLim',[.5 nb+.5],'YLim',[.5 ne+.5],'XTick',ticks,'XTickLabel',labels,...
    'YTick',1:ne,'YTickLabel',compose('%.2f',e),'GridAlpha',.12,'FontSize',16,'XTickLabelRotation',0);
xlabel(ax,xname,'FontSize',18);ylabel(ax,'劳动效率 e','FontSize',18);zlabel(ax,'家庭比例（%）','FontSize',18);
view(ax,[-48 25]);grid(ax,'on');box(ax,'off');finish(f,here,name);
end
